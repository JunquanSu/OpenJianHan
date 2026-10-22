"""Stage-separated pure-imaginary-frequency diagnostics for both native kernels.

Each angular or radial case runs in a fresh subprocess with a wall-clock limit.
The script does not build or modify either kernel. Run from the project root:

    python validation/native_imaginary_frequencies.py --timeout 25

Detailed JSONL events preserve successful stages preceding an error or timeout.
The default sweep fixes s=-2, l=m=2, a=0.7 and tests both imaginary-frequency
signs at eight magnitudes. A supplied --real-offset permits one-sided follow-ups.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
MAGNITUDES = (1e-4, 1e-3, 0.01, 0.1, 1.0, 5.0, 10.0, 30.0)
RADII = (3.0, 5.0, 10.0)
S, L, M, A = -2, 2, 2, 0.7


def complex_pair(value):
    return [float(value.real), float(value.imag)]


def clean_json(value):
    """Preserve nonfinite diagnostics explicitly without nonstandard JSON NaNs."""
    if isinstance(value, float) and not math.isfinite(value):
        return repr(value)
    if isinstance(value, dict):
        return {key: clean_json(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean_json(item) for item in value]
    return value


def emit(stage, status, **fields):
    print(json.dumps(clean_json(dict(stage=stage, status=status, **fields))), flush=True)


def residuals(omega, lam, radius, values):
    kappa = math.sqrt((1 - A) * (1 + A))
    delta = (radius - 1 - kappa) * (radius - 1 + kappa)
    momentum = (radius * radius + A * A) * omega - M * A
    potential = (
        lam
        - 4j * S * omega * radius
        - (momentum * momentum - 2j * S * (radius - 1) * momentum) / delta
    )
    answer = []
    for value, first, second in (values[:3], values[3:]):
        terms = (delta * second, 2 * (S + 1) * (radius - 1) * first, -potential * value)
        answer.append(abs(sum(terms)) / max(*(abs(term) for term in terms), 1e-300))
    return answer


def worker(args):
    # Import NumPy only inside workers, after thread controls have been applied.
    import numpy as np

    sys.path.insert(0, str(ROOT / "bindings/python"))
    from jianghan import Library, angular_mode

    omega = complex(args.real_offset, args.imaginary)
    stage = args.worker
    started = time.perf_counter()
    emit(stage, "started", omega=complex_pair(omega), backend=args.backend)
    try:
        if stage == "numpy_angular":
            result = angular_mode(S, L, M, A * omega)
            emit(
                stage,
                "ok",
                seconds=time.perf_counter() - started,
                separation_constant=complex_pair(result["lambda"]),
                angular_A=complex_pair(result["A"]),
                error=float(result["error"]),
                degree=int(result["lmin"] + len(result["coefficients"]) - 1),
                finite=bool(np.isfinite(result["coefficients"]).all()),
            )
            return 0

        library = Library(args.backend)
        emit("library", "ok", path=library.path, version=library.version)
        if stage == "native_angular":
            lam = library.separation_constant(S, L, M, A * omega)
            emit(
                stage,
                "ok",
                seconds=time.perf_counter() - started,
                separation_constant=complex_pair(lam),
                finite=bool(np.isfinite(lam)),
            )
            return 0

        options = (
            {}
            if stage == "full_solve"
            else {"lambda_": complex(args.lambda_re, args.lambda_im)}
        )
        start_init = time.perf_counter()
        solution = library.solve(S, L, M, A, omega, **options)
        try:
            diagnostics = solution.diagnostics()
            emit(
                stage,
                "ok",
                seconds=time.perf_counter() - start_init,
                separation_constant=complex_pair(solution.lambda_),
                diagnostics=diagnostics,
                cr_pass=bool(diagnostics["cr_max_acceptance_ratio"] <= 1),
            )
            failures = 0
            for radius in RADII:
                query_stage = f"query_r{radius:g}"
                query_start = time.perf_counter()
                emit(query_stage, "started", radius=radius)
                try:
                    values = solution.evaluate(radius)
                    ode = residuals(omega, solution.lambda_, radius, values)
                    emit(
                        query_stage,
                        "ok",
                        seconds=time.perf_counter() - query_start,
                        radius=radius,
                        states=[complex_pair(z) for z in values],
                        finite=bool(np.isfinite(values).all()),
                        ode_residual=ode,
                        ode_pass=bool(max(ode) <= 1e-8),
                    )
                except Exception as error:
                    failures += 1
                    emit(
                        query_stage,
                        "error",
                        seconds=time.perf_counter() - query_start,
                        radius=radius,
                        exception=type(error).__name__,
                        message=str(error),
                    )
            emit(
                "worker_complete",
                "ok" if failures == 0 else "partial",
                query_failures=failures,
            )
        finally:
            solution.close()
        return 0
    except Exception as error:
        emit(
            stage,
            "error",
            seconds=time.perf_counter() - started,
            exception=type(error).__name__,
            message=str(error),
        )
        return 1


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_case(args, stream, rows, backend, stage, imaginary, lam=None, lambda_source=None):
    command = [
        sys.executable,
        str(Path(__file__).resolve()),
        "--worker",
        stage,
        "--backend",
        backend,
        f"--real-offset={args.real_offset!r}",
        f"--imaginary={imaginary!r}",
    ]
    if lam is not None:
        command += [f"--lambda-re={lam[0]!r}", f"--lambda-im={lam[1]!r}"]
    started = time.perf_counter()
    process = subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=os.environ.copy(),
    )
    timed_out = False
    try:
        output, errors = process.communicate(timeout=args.timeout)
    except subprocess.TimeoutExpired:
        timed_out = True
        process.kill()
        output, errors = process.communicate()
    events = []
    for line in output.splitlines():
        try:
            events.append(json.loads(line))
        except json.JSONDecodeError:
            events.append(dict(stage="unparsed_stdout", status="error", message=line))
    terminal = next(
        (
            event
            for event in reversed(events)
            if event["stage"] == stage and event["status"] != "started"
        ),
        None,
    )
    record = dict(
        backend=backend,
        operation=stage,
        omega_re=args.real_offset,
        omega_im=imaginary,
        lambda_source=lambda_source,
        supplied_lambda=lam,
        timeout_seconds=args.timeout,
        wall_seconds=time.perf_counter() - started,
        exit_code=process.returncode,
        timeout=timed_out,
        events=events,
        stderr=errors,
    )
    stream.write(json.dumps(clean_json(record)) + "\n")
    stream.flush()
    last_started = next(
        (event["stage"] for event in reversed(events) if event["status"] == "started"),
        stage,
    )
    row = dict(
        backend=backend,
        operation=stage,
        omega_re=args.real_offset,
        omega_im=imaginary,
        status="timeout"
        if timed_out
        else (terminal["status"] if terminal else "process_error"),
        stage_at_timeout=last_started if timed_out else "",
        seconds=record["wall_seconds"],
        lambda_source=lambda_source or "",
        message=(terminal or {}).get("message", errors),
    )
    for key in ("separation_constant", "diagnostics", "cr_pass"):
        if terminal and key in terminal:
            row[key] = terminal[key]
    queries = [
        event
        for event in events
        if event["stage"].startswith("query_r") and event["status"] != "started"
    ]
    row["query_errors"] = sum(event["status"] != "ok" for event in queries)
    row["query_count"] = len(queries)
    row["max_ode_residual"] = max(
        (max(event["ode_residual"]) for event in queries if event["status"] == "ok"),
        default=None,
    )
    rows.append(row)
    print(
        f"{backend:5s} {imaginary:+g}i {stage:15s} {row['status']:7s} "
        f"{record['wall_seconds']:.3f}s {row['message']}",
        flush=True,
    )
    return terminal


def main(args):
    for name in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"
    if args.worker:
        return worker(args)
    destination = Path(args.output)
    destination.mkdir(parents=True, exist_ok=True)
    prefix = destination / args.prefix
    sources = [ROOT / "bindings/python/jianghan.py", Path(__file__).resolve()]
    libraries = [
        ROOT / f"native/build/libjianghan_{backend}.dylib" for backend in ("cpp", "rust")
    ]
    metadata = dict(
        utc=datetime.now(timezone.utc).isoformat(),
        python=sys.version,
        executable=sys.executable,
        platform=platform.platform(),
        parameters=dict(
            s=S,
            l=L,
            m=M,
            a=A,
            real_offset=args.real_offset,
            magnitudes=args.magnitudes,
            radii=RADII,
        ),
        timeout_seconds=args.timeout,
        sha256={
            str(path.relative_to(ROOT)): file_hash(path) for path in sources + libraries
        },
        note="Smoke diagnostics only; a small ODE residual does not certify a branch choice or global accuracy.",
    )
    prefix.with_suffix(".metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    rows = []
    with prefix.with_suffix(".jsonl").open("w") as stream:
        for magnitude in args.magnitudes:
            for sign in (1, -1):
                imaginary = sign * magnitude
                reference = run_case(
                    args, stream, rows, "numpy", "numpy_angular", imaginary
                )
                for backend in ("cpp", "rust"):
                    angular = run_case(
                        args, stream, rows, backend, "native_angular", imaginary
                    )
                    available = next(
                        (
                            (event["separation_constant"], source)
                            for event, source in ((reference, "numpy"), (angular, backend))
                            if event and event["status"] == "ok"
                        ),
                        None,
                    )
                    if available:
                        lam, source = available
                        run_case(
                            args,
                            stream,
                            rows,
                            backend,
                            "radial_explicit",
                            imaginary,
                            lam,
                            source,
                        )
                    run_case(args, stream, rows, backend, "full_solve", imaginary)
    prefix.with_suffix(".summary.json").write_text(
        json.dumps(clean_json(rows), indent=2) + "\n"
    )
    fields = (
        "backend",
        "operation",
        "omega_re",
        "omega_im",
        "status",
        "stage_at_timeout",
        "seconds",
        "lambda_source",
        "query_count",
        "query_errors",
        "max_ode_residual",
        "message",
    )
    with prefix.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timeout", type=float, default=25.0)
    parser.add_argument("--magnitudes", nargs="+", type=float, default=list(MAGNITUDES))
    parser.add_argument("--real-offset", type=float, default=0.0)
    parser.add_argument("--output", default="output/imaginary_frequency")
    parser.add_argument("--prefix", default="native_pure_imaginary")
    parser.add_argument(
        "--worker",
        choices=("numpy_angular", "native_angular", "radial_explicit", "full_solve"),
    )
    parser.add_argument("--backend", default="cpp", choices=("cpp", "rust", "numpy"))
    parser.add_argument("--imaginary", type=float, default=0.0)
    parser.add_argument("--lambda-re", type=float, default=0.0)
    parser.add_argument("--lambda-im", type=float, default=0.0)
    raise SystemExit(main(parser.parse_args()))
