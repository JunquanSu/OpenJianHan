"""C++ lateral repair regression; all outputs stay under output/lateral_repair.

Run with Python/NumPy from the repository root. Every mode/normalization choice
has a separate timeout. Existing imaginary-frequency evidence is never edited.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bindings/python"))


def worker(args):
    from jianghan import Library

    record = dict(epsilon=args.epsilon, sigma=args.sigma, lambda_mode=args.lambda_mode)
    try:
        library = Library("cpp")
        record["backend_version"] = library.version
        options = {"lambda_": 4} if args.lambda_mode == "fixed" else {}
        start = time.perf_counter()
        solution = library.solve(
            -2, 2, 2, 0.7, complex(args.epsilon, args.sigma), **options
        )
        record.update(
            status="ok",
            initialization_seconds=time.perf_counter() - start,
            lambda_=[solution.lambda_.real, solution.lambda_.imag],
            diagnostics=solution.diagnostics(),
            queries=[],
        )
        for name, operation in (
            ("connections", solution.connections),
            ("amplitudes", solution.amplitudes),
        ):
            try:
                record[name] = {key: [z.real, z.imag] for key, z in operation().items()}
            except Exception as error:
                record[name + "_error"] = str(error)
        record["connection_condition"] = solution.connection_condition()
        for radius in (3.0, 5.0, 10.0):
            try:
                values = solution.evaluate(radius)
                kappa = math.sqrt((1 - 0.7) * (1 + 0.7))
                delta = (radius - 1 - kappa) * (radius - 1 + kappa)
                omega = complex(args.epsilon, args.sigma)
                momentum = (radius * radius + 0.49) * omega - 1.4
                potential = (
                    solution.lambda_
                    + 8j * omega * radius
                    - (momentum * momentum + 4j * (radius - 1) * momentum) / delta
                )
                residuals = []
                for value, first, second in (values[:3], values[3:]):
                    terms = (delta * second, -2 * (radius - 1) * first, -potential * value)
                    residuals.append(
                        abs(sum(terms)) / max(*(abs(z) for z in terms), 1e-300)
                    )
                record["queries"].append(
                    dict(
                        radius=radius,
                        status="ok",
                        states=[[z.real, z.imag] for z in values],
                        finite=all(
                            math.isfinite(z.real) and math.isfinite(z.imag) for z in values
                        ),
                        ode_residuals=residuals,
                    )
                )
            except Exception as error:
                record["queries"].append(
                    dict(radius=radius, status="error", error=str(error))
                )
        solution.close()
    except Exception as error:
        record.update(status="error", error=str(error))
    print(json.dumps(record), flush=True)


def main(args):
    output = ROOT / "output/lateral_repair"
    output.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    for name in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
        environment[name] = "1"
    rows = []
    with (output / "cpp_sweep.jsonl").open("w") as stream:
        for magnitude in args.magnitudes:
            for sigma in (magnitude, -magnitude):
                for epsilon_size in (1e-3, 1e-6, 1e-8):
                    for epsilon in (epsilon_size, -epsilon_size):
                        for lambda_mode in ("fixed", "angular"):
                            command = [
                                sys.executable,
                                str(Path(__file__).resolve()),
                                "--worker",
                                f"--epsilon={epsilon}",
                                f"--sigma={sigma}",
                                f"--lambda-mode={lambda_mode}",
                            ]
                            try:
                                result = subprocess.run(
                                    command,
                                    text=True,
                                    capture_output=True,
                                    env=environment,
                                    timeout=args.timeout,
                                )
                                row = json.loads(result.stdout)
                                if result.stderr:
                                    row["stderr"] = result.stderr
                            except Exception as error:
                                row = dict(
                                    epsilon=epsilon,
                                    sigma=sigma,
                                    lambda_mode=lambda_mode,
                                    status="process_error",
                                    error=str(error),
                                )
                            rows.append(row)
                            stream.write(json.dumps(row) + "\n")
                            stream.flush()
                            print(
                                epsilon,
                                sigma,
                                lambda_mode,
                                row["status"],
                                row.get("error", ""),
                                flush=True,
                            )
    hashes = {}
    for path in [
        ROOT / "native/build/libjianghan_cpp.dylib",
        ROOT / "bindings/python/jianghan.py",
        Path(__file__).resolve(),
        *sorted((ROOT / "native/cpp/detail").glob("*.hpp")),
    ]:
        hashes[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    (output / "cpp_sweep_metadata.json").write_text(
        json.dumps(
            dict(
                python=sys.version,
                magnitudes=args.magnitudes,
                timeout=args.timeout,
                epsilon_magnitudes=[1e-3, 1e-6, 1e-8],
                radii=[3, 5, 10],
                s=-2,
                l=2,
                m=2,
                a=0.7,
                tolerance=1e-13,
                order=40,
                sha256=hashes,
                timing_note="Diagnostic times include validation and may share CPU with other jobs; these are not isolated performance measurements.",
            ),
            indent=2,
        )
        + "\n"
    )
    compare_horizon(rows, output)


def compare_horizon(rows, output):
    references = {}
    for row in csv.DictReader((output / "horizon_reference.csv").open()):
        if row["bits"] != "512":
            continue
        key = (
            float(row["epsilon"]),
            -float(row["sigma"]),
            float(row["r"]),
            int(row["component"]) - 1,
        )
        references[key] = complex(float(row["re"]), float(row["im"]))
    comparisons = []
    for row in rows:
        if row["lambda_mode"] != "fixed" or row["status"] != "ok":
            continue
        for query in row["queries"]:
            if query["status"] != "ok":
                continue
            for component, pair in enumerate(query["states"][:3]):
                key = (row["epsilon"], row["sigma"], query["radius"], component)
                if key in references:
                    actual, reference = complex(*pair), references[key]
                    comparisons.append(
                        dict(
                            epsilon=key[0],
                            omega_im=key[1],
                            radius=key[2],
                            component=key[3],
                            relative_error=abs(actual - reference)
                            / max(abs(reference), 1e-300),
                        )
                    )
    with (output / "cpp_horizon_reference_comparison.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, ["epsilon", "omega_im", "radius", "component", "relative_error"]
        )
        writer.writeheader()
        writer.writerows(comparisons)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", action="store_true")
    parser.add_argument("--epsilon", type=float, default=1e-6)
    parser.add_argument("--sigma", type=float, default=-0.1)
    parser.add_argument("--lambda-mode", choices=("fixed", "angular"), default="fixed")
    parser.add_argument("--timeout", type=float, default=25)
    parser.add_argument(
        "--magnitudes", nargs="+", type=float, default=[1e-4, 1e-3, 0.01, 0.1, 1, 5, 10, 30]
    )
    args = parser.parse_args()
    worker(args) if args.worker else main(args)
