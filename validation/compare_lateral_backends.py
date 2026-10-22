"""Compare native scalar/batch/full-mode calls against guarded Julia bank states.

Run after rebuilding both libraries and producing validation/lateral_repair.jl
outputs. Every input lambda is retained; full native angular calls are checked
separately from calls supplied with the common Julia lambda.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bindings/python"))
from jianghan import Library


def relative_error(actual, expected):
    return abs(actual - expected) / max(abs(expected), np.finfo(float).tiny)


def snapshot_library(backend):
    suffix = "dylib" if sys.platform == "darwin" else "so"
    payload = (ROOT / f"native/build/libjianghan_{backend}.{suffix}").read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    snapshot = ROOT / f"tmp/lateral_validation_libraries/{backend}_{digest}.{suffix}"
    snapshot.parent.mkdir(parents=True, exist_ok=True)
    if not snapshot.exists():
        snapshot.write_bytes(payload)
    return Library(backend, path=snapshot), digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", type=Path, default=ROOT / "output/lateral_repair/julia_sweep.csv"
    )
    parser.add_argument(
        "--output", type=Path, default=ROOT / "output/lateral_repair/native_comparison.csv"
    )
    parser.add_argument("--backend", choices=("cpp", "rust", "both"), default="both")
    args = parser.parse_args()
    groups = {}
    with args.input.open() as stream:
        for row in csv.DictReader(stream):
            key = (float(row["omega_re"]), float(row["omega_im"]), row["lambda_source"])
            if row["status"] != "ok":
                continue
            group = groups.setdefault(
                key,
                {
                    "lambda": complex(float(row["lambda_re"]), float(row["lambda_im"])),
                    "states": {},
                },
            )
            index = int(row["component"]) - 1 + (3 if row["branch"] == "up" else 0)
            group["states"].setdefault(float(row["r"]), np.zeros(6, dtype=complex))[
                index
            ] = complex(float(row["re"]), float(row["im"]))
    fields = (
        "backend",
        "omega_re",
        "omega_im",
        "lambda_source",
        "call",
        "r",
        "component",
        "re",
        "im",
        "relative_error",
        "lambda_error",
        "construction_seconds",
        "query_seconds",
        "cr_ratio",
        "batch_error",
        "status",
        "error",
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    hashes = {}
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for backend in ("cpp", "rust") if args.backend == "both" else (args.backend,):
            library, hashes[backend] = snapshot_library(backend)
            for (re, im, source), group in groups.items():
                for call in ("supplied", "full") if source == "angular" else ("supplied",):
                    base = dict(
                        backend=backend,
                        omega_re=re,
                        omega_im=im,
                        lambda_source=source,
                        call=call,
                    )
                    try:
                        start = time.perf_counter()
                        options = {"lambda_": group["lambda"]} if call == "supplied" else {}
                        with library.solve(
                            -2, 2, 2, 0.7, complex(re, im), **options
                        ) as solution:
                            construction = time.perf_counter() - start
                            diagnostics = solution.diagnostics()
                            lam_error = relative_error(solution.lambda_, group["lambda"])
                            radii = np.array(sorted(group["states"]), dtype=float)
                            batch = solution.evaluate_batch(radii)
                            for column, radius in enumerate(radii):
                                start = time.perf_counter()
                                actual = np.array(solution.evaluate(float(radius)))
                                query = time.perf_counter() - start
                                expected = group["states"][radius]
                                batch_error = max(
                                    relative_error(a, b)
                                    for a, b in zip(batch[column], actual)
                                )
                                for j in range(6):
                                    error = relative_error(actual[j], expected[j])
                                    status = (
                                        "ok"
                                        if np.isfinite(actual[j])
                                        and error <= 1e-10
                                        and batch_error <= 1e-14
                                        and diagnostics["cr_max_acceptance_ratio"] <= 1
                                        else "accuracy_failure"
                                    )
                                    writer.writerow(
                                        dict(
                                            base,
                                            r=radius,
                                            component=j + 1,
                                            re=actual[j].real,
                                            im=actual[j].imag,
                                            relative_error=error,
                                            lambda_error=lam_error,
                                            construction_seconds=construction,
                                            query_seconds=query,
                                            cr_ratio=diagnostics["cr_max_acceptance_ratio"],
                                            batch_error=batch_error,
                                            status=status,
                                        )
                                    )
                                stream.flush()
                    except Exception as exception:
                        writer.writerow(dict(base, status="error", error=str(exception)))
                        stream.flush()
    manifest = {
        "reference": str(args.input.relative_to(ROOT)),
        "reference_sha256": hashlib.sha256(args.input.read_bytes()).hexdigest(),
        "libraries": hashes,
        "library_capture": "immutable content-hashed snapshot before loading",
        "component_relative_tolerance": 1e-10,
        "batch_relative_tolerance": 1e-14,
        "note": "Accuracy sweep, not an isolated performance benchmark; construction/query times include validation and may share CPU with other jobs.",
    }
    args.output.with_suffix(".json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
