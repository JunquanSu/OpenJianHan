"""Check complete Python/native APIs against independent guarded Julia results.

Libraries are copied under their content hashes before loading. This tests
normalization, both derivative APIs, scalar/batch identity, coefficients,
Wronskians, and wide-range native Green evaluation through the additive ABI.
"""
from __future__ import annotations
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "output/lateral_repair"
sys.path.insert(0, str(ROOT / "bindings/python"))
from jianghan import Library


def snapshot_library(backend):
    extension = ".dylib" if sys.platform == "darwin" else ".so"
    source = ROOT / f"native/build/libjianghan_{backend}{extension}"
    payload = source.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    target = ROOT / f"tmp/lateral_validation_libraries/{backend}_{digest}{extension}"
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        target.write_bytes(payload)
    return Library(backend, path=target), digest


def main():
    references = list(csv.DictReader((DIRECTORY / "interface_reference.csv").open()))
    references += list(csv.DictReader((DIRECTORY / "interface_supplement.csv").open()))
    fields = (
        "backend",
        "omega_re",
        "omega_im",
        "kind",
        "r",
        "rprime",
        "branch",
        "component",
        "re",
        "im",
        "relative_error",
        "status",
    )
    hashes, failures, worst = {}, [], 0.0
    with (DIRECTORY / "python_interface_checks.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for backend in ("cpp", "rust"):
            library, hashes[backend] = snapshot_library(backend)
            if not hasattr(library.dll, "jh_green_function"):
                raise RuntimeError(f"rebuild {backend}: jh_green_function is required")
            modes = sorted(
                {(float(x["omega_re"]), float(x["omega_im"])) for x in references}
            )
            for re, im in modes:
                rows = [
                    x
                    for x in references
                    if float(x["omega_re"]) == re and float(x["omega_im"]) == im
                ]
                with library.solve(-2, 2, 2, 0.7, complex(re, im), lambda_=4) as sol:
                    cache = {}
                    batch = sol.evaluate_batch(np.array([3.0, 5.0]))
                    for i, radius in enumerate((3.0, 5.0)):
                        scalar = np.asarray(sol.evaluate(radius))
                        if not np.array_equal(scalar, batch[i]):
                            raise AssertionError("batch/scalar mismatch")
                        cache["state", radius, 0.0, "in"] = scalar[:3]
                        cache["state", radius, 0.0, "up"] = scalar[3:]
                    for row in rows:
                        kind, r, rp, branch = (
                            row["kind"],
                            float(row["r"]),
                            float(row["rprime"]),
                            row["branch"],
                        )
                        key = kind, r, rp, branch
                        if key not in cache:
                            if kind == "derivative":
                                value = sol.derivatives(branch, r, 4)
                            elif kind in ("unit_in", "unit_up"):
                                raw = sol.evaluate(r, normalization="unit")
                                value = raw[:3] if branch == "in" else raw[3:]
                            elif kind == "amplitude":
                                value = list(sol.amplitudes().values())
                            elif kind == "connection":
                                value = list(sol.connections().values())
                            elif kind == "determinant":
                                value = (sol.boundary_determinant(),)
                            elif kind == "wronskian":
                                value = (sol.wronskian(r),)
                            elif kind == "green":
                                value = (sol.green_function(r, rp),)
                            else:
                                raise ValueError(kind)
                            cache[key] = value
                        actual = complex(cache[key][int(row["component"]) - 1])
                        expected = complex(float(row["re"]), float(row["im"]))
                        error = abs(actual - expected) / max(
                            abs(expected), np.finfo(float).tiny
                        )
                        passed = (
                            np.isfinite(actual) and np.isfinite(error) and error <= 1e-10
                        )
                        worst = max(worst, error)
                        result = {k: row[k] for k in fields if k in row}
                        result.update(
                            backend=backend,
                            re=actual.real,
                            im=actual.imag,
                            relative_error=error,
                            status="ok" if passed else "failure",
                        )
                        writer.writerow(result)
                        if not passed:
                            failures.append(result)
                    stream.flush()
    summary = dict(
        library_sha256=hashes,
        checks=2 * len(references),
        worst_relative_error=worst,
        failures=failures,
    )
    (DIRECTORY / "python_interface_checks.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    if failures:
        raise AssertionError(f"{len(failures)} interface comparisons failed")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
