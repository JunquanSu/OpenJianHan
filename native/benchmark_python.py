"""Same modes and outputs as the common native and Julia benchmark."""
import csv
from pathlib import Path
import statistics
import sys
from time import perf_counter
import ctypes as ct

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bindings" / "python"))
from jianghan import Library

FIELDS = "backend caller operation mode_id a omega_re omega_im n samples median_seconds min_seconds max_seconds checksum cr_checks cr_ratio".split()


def main():
    samples = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    if samples < 2:
        raise ValueError("samples must be >= 2")
    with (ROOT / "native" / "testdata" / "modes.csv").open() as f:
        modes = list(csv.DictReader(f))[:20]
    writer = csv.writer(sys.stdout)
    writer.writerow(FIELDS)
    for backend in ("cpp", "rust"):
        lib = Library(backend)
        for mode in modes:
            s, l, m = (int(mode[k]) for k in ("s", "l", "m"))
            a = float(mode["a"])
            omega = complex(float(mode["omega_re"]), float(mode["omega_im"]))
            lam = complex(float(mode["lambda_re"]), float(mode["lambda_im"]))

            def create():
                return lib.solve(s, l, m, a, omega, lambda_=lam)

            def create_full():
                return lib.solve(s, l, m, a, omega)

            with create() as sol:
                rp = 1 + np.sqrt((1 - a) * (1 + a))
                rs = np.linspace(2 * rp, 20 * rp, 1000)
                out = np.empty((1000, 6), dtype=np.complex128)
                raw = (ct.c_double * 12)()
                # Precomputed Python floats, so raw-scalar isolates ctypes more closely.
                radii = rs.tolist()

                def scalar():
                    total = 0.0
                    for r in radii:
                        total += sum(z.real + z.imag for z in sol.evaluate(r))
                    return total

                def raw_scalar():
                    total = 0.0
                    for r in radii:
                        lib.check(lib.dll.jh_eval(sol._alive(), r, 0, raw))
                        total += sum(raw)
                    return total

                def batch():
                    sol.evaluate_batch(rs, out=out)
                    return float(np.sum(out.real) + np.sum(out.imag))

                expected = batch()
                for function in (scalar, raw_scalar):
                    actual = function()
                    if not np.isfinite(actual) or abs(actual - expected) > 1e-12 * max(
                        1, abs(expected)
                    ):
                        raise AssertionError("benchmark results differ")
                diag = sol.diagnostics()
                create_full().close()
                for operation, function in (
                    ("init", create),
                    ("init_full", create_full),
                    ("scalar_1000", scalar),
                    ("raw_scalar_1000", raw_scalar),
                    ("batch_1000", batch),
                ):
                    timings = []
                    checksum = 0.0
                    for _ in range(samples):
                        start = perf_counter()
                        result = function()
                        elapsed = perf_counter() - start
                        timings.append(elapsed)
                        if operation.startswith("init"):
                            result.close()
                        else:
                            checksum += result
                    writer.writerow(
                        [
                            backend,
                            "python_ctypes",
                            operation,
                            mode["id"],
                            a,
                            omega.real,
                            omega.imag,
                            0 if operation.startswith("init") else 1000,
                            samples,
                            statistics.median(timings),
                            min(timings),
                            max(timings),
                            checksum,
                            diag["cr_checks"],
                            diag["cr_max_acceptance_ratio"],
                        ]
                    )
                    sys.stdout.flush()


if __name__ == "__main__":
    main()
