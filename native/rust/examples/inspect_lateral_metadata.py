"""Inspect the Rust C ABI at large lateral frequencies, without other solvers.

Run from the repository root after a release build. The default library is the
crate's candidate build, so validation does not replace the shared native library.
"""

import argparse
import csv
import ctypes as ct
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path)
    parser.add_argument("--sigma", type=float, default=100.0)
    parser.add_argument("--epsilon", type=float, default=1e-8)
    parser.add_argument("--real-sign", type=int, choices=(-1, 1))
    parser.add_argument("--imag-sign", type=int, choices=(-1, 1))
    parser.add_argument("--green-only", action="store_true")
    parser.add_argument(
        "--lambda-source", choices=("fixed", "angular", "both"), default="fixed"
    )
    args = parser.parse_args()
    suffix = "dylib" if sys.platform == "darwin" else "so"
    library = args.library or (
        Path(__file__).resolve().parents[1]
        / "target"
        / "release"
        / f"libjianghan_rust.{suffix}"
    )
    native = ct.CDLL(str(library))
    pointer = ct.POINTER(ct.c_double)
    native.jh_create.argtypes = [ct.c_int] * 3 + [ct.c_double] * 6 + [ct.c_int]
    native.jh_create.restype = ct.c_void_p
    native.jh_destroy.argtypes = [ct.c_void_p]
    native.jh_destroy.restype = None
    native.jh_last_error.restype = ct.c_char_p
    native.jh_connections.argtypes = [ct.c_void_p, pointer]
    native.jh_amplitudes.argtypes = [ct.c_void_p, ct.c_int, pointer]
    native.jh_boundary_determinant.argtypes = (
        [ct.c_void_p] + [ct.c_double] * 4 + [pointer]
    )
    native.jh_eval.argtypes = [ct.c_void_p, ct.c_double, ct.c_int, pointer]
    if args.green_only:
        native.jh_green_function.argtypes = [ct.c_void_p, ct.c_double, ct.c_double, pointer]
    native.jh_separation_constant.argtypes = [ct.c_int] * 3 + [ct.c_double] * 3 + [pointer]
    writer = csv.writer(sys.stdout)
    writer.writerow([
        "omega_re", "omega_im", "lambda_source", "lambda_re", "lambda_im",
        "quantity", "r", "component", "re", "im", "status", "error",
    ])
    sources = (
        ("fixed", "angular") if args.lambda_source == "both" else (args.lambda_source,)
    )
    for real_sign in ((args.real_sign,) if args.real_sign else (-1, 1)):
        for imag_sign in ((args.imag_sign,) if args.imag_sign else (-1, 1)):
            omega = complex(real_sign * args.epsilon, imag_sign * args.sigma)
            for source in sources:
                separation = (ct.c_double * 2)(4.0, 0.0)
                if source == "angular":
                    status = native.jh_separation_constant(
                        -2, 2, 2, 0.7 * omega.real, 0.7 * omega.imag, 2e-14, separation
                    )
                    if status:
                        raise RuntimeError(native.jh_last_error().decode())
                prefix = [omega.real, omega.imag, source, *separation]
                handle = native.jh_create(
                    -2, 2, 2, 0.7, omega.real, omega.imag, *separation, 1e-13, 40
                )
                if not handle:
                    writer.writerow([
                        *prefix, "construction", "", "", "", "", "error",
                        native.jh_last_error().decode(),
                    ])
                    sys.stdout.flush()
                    continue
                try:
                    calls = [
                        ("connections", "", 4, lambda out: native.jh_connections(handle, out)),
                        ("amplitudes", "", 6, lambda out: native.jh_amplitudes(handle, 0, out)),
                        ("determinant", "", 1, lambda out: native.jh_boundary_determinant(
                            handle, 0.0, 0.0, 0.0, 0.0, out
                        )),
                    ]
                    calls += [
                        ("state", radius, 6, lambda out, r=radius: native.jh_eval(handle, r, 0, out))
                        for radius in (3.0, 5.0, 10.0)
                    ]
                    if args.green_only:
                        calls = [
                            ("green", radius, 1, lambda out, r=radius:
                             native.jh_green_function(handle, r, r, out))
                            for radius in (3.0, 5.0, 10.0)
                        ]
                    for quantity, radius, size, call in calls:
                        output = (ct.c_double * (2 * size))()
                        status = call(output)
                        if status:
                            writer.writerow([
                                *prefix, quantity, radius, "", "", "", "error",
                                native.jh_last_error().decode(),
                            ])
                        else:
                            for j in range(size):
                                writer.writerow([
                                    *prefix, quantity, radius, j + 1,
                                    output[2 * j], output[2 * j + 1], "ok", "",
                                ])
                        sys.stdout.flush()
                finally:
                    native.jh_destroy(handle)


if __name__ == "__main__":
    main()
