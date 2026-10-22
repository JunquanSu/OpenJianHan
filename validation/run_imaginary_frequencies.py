"""Run isolated imaginary-frequency Julia cases without hiding failed cases.

Use --suite smoke for signed imaginary frequencies, --suite sides for limits
from either side of the imaginary axis, or --suite precision for cross-method
and high-precision diagnostics. Every case retains its flushed stage record.
Wall times include startup and JIT and are not warm performance benchmarks.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]


def cases(suite):
    if suite == "smoke":
        for magnitude in (1e-6, 1e-4, 1e-3, 0.01, 0.1, 1.0, 5.0, 10.0, 30.0, 100.0):
            for sign in (1, -1):
                yield 0.0, sign * magnitude, "auto", 0, 40, "angular"
    elif suite == "sides":
        for imaginary in (-0.001, -0.1, -1.0, 0.1):
            for separation in ("angular", "fixed"):
                for epsilon in (1e-3, 1e-4, 1e-5, 1e-6):
                    for sign in (1, -1):
                        yield sign * epsilon, imaginary, "auto", 0, 40, separation
    elif suite == "lateral_precision":
        for separation in ("angular", "fixed"):
            for epsilon in (1e-4, 1e-6):
                for sign in (1, -1):
                    yield sign * epsilon, -0.1, "asymptotic", 192, 64, separation
    elif suite == "large_precision":
        for imaginary in (30.0, -30.0, 100.0, -100.0):
            yield 0.0, imaginary, "asymptotic", 192, 64, "angular"
    else:
        for imaginary in (0.001, -0.001, 0.1, -0.1, 1.0, -1.0, 10.0, -10.0):
            for method, bits, order in (("asymptotic", 0, 40), ("asymptotic", 192, 64)):
                yield 0.0, imaginary, method, bits, order, "angular"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--suite",
        choices=("smoke", "sides", "precision", "lateral_precision", "large_precision"),
        default="smoke",
    )
    parser.add_argument("--timeout", type=float, default=45)
    parser.add_argument("--julia", default=os.environ.get("JH_JULIA_BIN", "julia"))
    parser.add_argument("--output", type=Path, default=ROOT / "output/imaginary_frequency")
    arguments = parser.parse_args()
    arguments.output.mkdir(parents=True, exist_ok=True)
    records = []
    environment = dict(
        os.environ,
        JULIA_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    for index, case in enumerate(cases(arguments.suite), start=1):
        re, imaginary, method, bits, order, separation = case
        name = f"julia_{arguments.suite}_{index:03}"
        output = arguments.output / f"{name}.csv"
        command = [
            arguments.julia,
            "--startup-file=no",
            f"--project={ROOT}",
            str(ROOT / "validation/imaginary_frequencies.jl"),
            *map(str, case),
            str(output),
        ]
        start = time.perf_counter()
        timed_out = False
        with (arguments.output / f"{name}.log").open("w") as log:
            try:
                process = subprocess.run(
                    command,
                    cwd=ROOT,
                    env=environment,
                    stdout=log,
                    stderr=log,
                    timeout=arguments.timeout,
                    check=False,
                )
                returncode = process.returncode
            except subprocess.TimeoutExpired:
                timed_out = True
                returncode = None
        record = {}
        if output.exists():
            with output.open() as source:
                record = {row["key"]: row["value"] for row in csv.DictReader(source)}
        record.update(
            case_id=name, wall_seconds=time.perf_counter() - start, returncode=returncode
        )
        if timed_out:
            record["status"] = "timeout"
        elif "status" not in record:
            record["status"] = "process_error"
        records.append(record)
        (arguments.output / f"julia_{arguments.suite}.json").write_text(
            json.dumps(records, indent=2) + "\n"
        )
        print(
            f"{name}: omega={re:+g}{imaginary:+g}i {method}, bits={bits or 53}: {record['status']} at {record.get('failed_stage', record.get('stage'))}",
            flush=True,
        )


if __name__ == "__main__":
    main()
