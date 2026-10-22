"""Serial warm benchmarks of the protected native path, not the real fast path.

Run only after accuracy jobs have finished. Each query consumes both physical
solutions and two derivatives at r=3 and r=5, with a common supplied lambda=4.
"""
from __future__ import annotations

import csv
import ctypes as ct
import statistics
import sys
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation"))
from check_lateral_interfaces import snapshot_library

DIRECTORY = ROOT / "output/lateral_repair"
FIELDS = "backend caller omega_re omega_im operation n samples median_seconds min_seconds max_seconds checksum".split()


def measure(function, samples, cleanup=None):
    value = function()
    if cleanup:
        cleanup(value)
    timings, checksum = [], 0.0
    for _ in range(samples):
        start = perf_counter()
        value = function()
        timings.append(perf_counter() - start)
        if cleanup:
            cleanup(value)
        else:
            checksum += value
    return statistics.median(timings), min(timings), max(timings), checksum


def main():
    samples = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    if samples < 3:
        raise ValueError("at least three measured samples are required")
    with (DIRECTORY / "benchmark_python.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(FIELDS)
        for backend in ("cpp", "rust"):
            library, _ = snapshot_library(backend)
            for omega in (1e-6 - 0.001j, 1e-6 + 10j):

                def create():
                    return library.solve(-2, 2, 2, 0.7, omega, lambda_=4)

                with create() as sol:
                    radii = np.array([3.0, 5.0])
                    out = np.empty((2, 6), dtype=np.complex128)
                    raw = (ct.c_double * 12)()

                    def scalar():
                        return sum(
                            z.real + z.imag for r in radii for z in sol.evaluate(float(r))
                        )

                    def raw_scalar():
                        total = 0.0
                        for radius in radii:
                            library.check(
                                library.dll.jh_eval(sol._alive(), float(radius), 0, raw)
                            )
                            total += sum(raw)
                        return total

                    def batch():
                        sol.evaluate_batch(radii, out=out)
                        return float(out.real.sum() + out.imag.sum())

                    expected = batch()
                    for routine in (scalar, raw_scalar):
                        if not np.isclose(routine(), expected, rtol=1e-12, atol=0):
                            raise AssertionError("query checksums disagree")
                    for operation, routine, cleanup in (
                        ("init", create, lambda value: value.close()),
                        ("scalar_2", scalar, None),
                        ("raw_scalar_2", raw_scalar, None),
                        ("batch_2", batch, None),
                    ):
                        timing = measure(routine, samples, cleanup)
                        writer.writerow(
                            [
                                backend,
                                "python_ctypes",
                                omega.real,
                                omega.imag,
                                operation,
                                0 if operation == "init" else 2,
                                samples,
                                *timing,
                            ]
                        )
                        stream.flush()


if __name__ == "__main__":
    main()
