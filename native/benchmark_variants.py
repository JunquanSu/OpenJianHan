"""Alternate frozen/current native kernels to investigate timing variability.

Both libraries use the current Python wrapper, identical precomputed lambda,
and all six outputs. This supplemental experiment does not replace the common
native-process / Python / Julia comparison.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import statistics
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bindings/python"))
from jianghan import Library


def time_call(function, cleanup=None):
    start = perf_counter()
    result = function()
    elapsed = perf_counter() - start
    if cleanup is not None:
        cleanup(result)
    elif not np.isfinite(result):
        raise AssertionError("nonfinite benchmark checksum")
    return elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--before", type=Path, required=True, help="directory of frozen libraries"
    )
    parser.add_argument("--after", type=Path, default=ROOT / "native/build")
    parser.add_argument("--samples", type=int, default=25)
    arguments = parser.parse_args()
    if arguments.samples < 2:
        parser.error("--samples must be at least 2")
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    modes = list(csv.DictReader((ROOT / "native/testdata/modes.csv").open()))
    writer = csv.writer(sys.stdout)
    writer.writerow(
        (
            "backend",
            "mode_id",
            "a",
            "omega_re",
            "omega_im",
            "operation",
            "samples",
            "before_seconds",
            "after_seconds",
            "speedup",
            "median_paired_speedup",
            "before_min_seconds",
            "before_max_seconds",
            "after_min_seconds",
            "after_max_seconds",
        )
    )
    for backend in ("cpp", "rust"):
        libraries = [
            Library(backend, path=folder / f"libjianghan_{backend}{suffix}")
            for folder in (arguments.before, arguments.after)
        ]
        for mode in modes:
            indices = tuple(int(mode[key]) for key in ("s", "l", "m"))
            a = float(mode["a"])
            omega = complex(float(mode["omega_re"]), float(mode["omega_im"]))
            separation = complex(float(mode["lambda_re"]), float(mode["lambda_im"]))
            creators = [
                lambda library=library: library.solve(
                    *indices, a, omega, lambda_=separation
                )
                for library in libraries
            ]
            solutions = [create() for create in creators]
            try:
                horizon = 1 + np.sqrt((1 - a) * (1 + a))
                radii = np.linspace(2 * horizon, 20 * horizon, 1000)
                buffers = [solution.evaluate_batch(radii) for solution in solutions]
                if not np.array_equal(
                    buffers[0].view(np.uint64), buffers[1].view(np.uint64)
                ):
                    raise AssertionError(
                        f"kernel state changed: {backend}, mode {mode['id']}"
                    )

                def query(index):
                    solutions[index].evaluate_batch(radii, out=buffers[index])
                    return float(np.sum(buffers[index].real) + np.sum(buffers[index].imag))

                for operation, functions, cleanup in (
                    ("init", creators, lambda solution: solution.close()),
                    ("batch_1000", [lambda: query(0), lambda: query(1)], None),
                ):
                    for function in functions:
                        time_call(function, cleanup)
                    timings = [[], []]
                    for sample in range(arguments.samples):
                        order = (0, 1) if sample % 2 == 0 else (1, 0)
                        for index in order:
                            timings[index].append(time_call(functions[index], cleanup))
                    before, after = map(statistics.median, timings)
                    paired = statistics.median(x / y for x, y in zip(*timings))
                    writer.writerow(
                        (
                            backend,
                            mode["id"],
                            a,
                            omega.real,
                            omega.imag,
                            operation,
                            arguments.samples,
                            before,
                            after,
                            before / after,
                            paired,
                            min(timings[0]),
                            max(timings[0]),
                            min(timings[1]),
                            max(timings[1]),
                        )
                    )
                    sys.stdout.flush()
            finally:
                for solution in solutions:
                    solution.close()


if __name__ == "__main__":
    main()
