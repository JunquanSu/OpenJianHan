"""Validate and merge measured timings, optionally comparing a frozen baseline."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUT_FILES = (
    "comparison_native_cpp.csv",
    "comparison_native_rust.csv",
    "comparison_python.csv",
    "comparison_julia.csv",
)


def row_key(row):
    """Normalize Julia/native integer formatting without changing measured values."""
    return (
        row["backend"],
        row["caller"],
        row["operation"],
        int(float(row["mode_id"])),
    )


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def validate_rows(rows):
    seen = set()
    for row in rows:
        key = row_key(row)
        if key in seen:
            raise ValueError(f"duplicate measurement: {key}")
        seen.add(key)
        for field in (
            "median_seconds",
            "min_seconds",
            "max_seconds",
            "checksum",
            "cr_ratio",
        ):
            if not math.isfinite(float(row[field])):
                raise ValueError(f"nonfinite {field}: {key}")
        minimum, median, maximum = (
            float(row[field]) for field in ("min_seconds", "median_seconds", "max_seconds")
        )
        if not 0 < minimum <= median <= maximum:
            raise ValueError(f"invalid timing order: {key}")
        if int(row["samples"]) < 2 or float(row["cr_checks"]) <= 4:
            raise ValueError(f"insufficient samples or CR checks: {key}")
        if not 0 <= float(row["cr_ratio"]) <= 1:
            raise ValueError(f"CR acceptance failed: {key}")


def write_rows(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_table(path, rows):
    with path.open("w") as stream:
        stream.write(
            "# Same-machine measurements: a=0.7, six complex outputs, CR enabled\n\n"
        )
        stream.write(
            "All times are in ms; init uses a precomputed separation constant, "
            "init_full includes the angular solve; queries cover 1000 points.\n\n"
        )
        stream.write(
            "| Backend | Caller | Operation | ω=1e-4 | ω=.01 | ω=1 | ω=10 | ω=100 |\n"
        )
        stream.write("|---|---|---|---:|---:|---:|---:|---:|\n")
        groups = list(dict.fromkeys(row_key(row)[:3] for row in rows))
        for group in groups:
            selected = [
                row for row in rows if row_key(row)[:3] == group and float(row["a"]) == 0.7
            ]
            selected.sort(key=lambda row: float(row["omega_re"]))
            if len(selected) != 5:
                raise ValueError(f"incomplete benchmark group {group}")
            times = " | ".join(
                f"{float(row['median_seconds']) * 1000:.4f}" for row in selected
            )
            stream.write("| " + " | ".join(group) + " | " + times + " |\n")


def compare_baseline(path, current):
    previous = read_rows(path)
    validate_rows(previous)
    by_key = {row_key(row): row for row in previous}
    changes = []
    for row in current:
        key = row_key(row)
        if key not in by_key:
            raise ValueError(f"baseline is missing {key}")
        before = by_key[key]
        for field in ("a", "omega_re", "omega_im", "n", "samples"):
            if float(before[field]) != float(row[field]):
                raise ValueError(f"incompatible {field}: {key}")
        old_time = float(before["median_seconds"])
        new_time = float(row["median_seconds"])
        changes.append(
            {
                **{
                    field: row[field]
                    for field in (
                        "backend",
                        "caller",
                        "operation",
                        "mode_id",
                        "a",
                        "omega_re",
                        "omega_im",
                    )
                },
                "before_seconds": old_time,
                "after_seconds": new_time,
                "speedup": old_time / new_time,
                "before_min_seconds": before["min_seconds"],
                "before_max_seconds": before["max_seconds"],
                "after_min_seconds": row["min_seconds"],
                "after_max_seconds": row["max_seconds"],
            }
        )
    if len(by_key) != len(current):
        raise ValueError("baseline and current measurement sets differ")
    return changes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=ROOT / "output")
    parser.add_argument("--baseline", type=Path, help="previous language_comparison.csv")
    arguments = parser.parse_args()
    rows = [
        row for filename in INPUT_FILES for row in read_rows(arguments.input_dir / filename)
    ]
    validate_rows(rows)
    write_rows(arguments.input_dir / "language_comparison.csv", rows)
    write_table(arguments.input_dir / "language_comparison_tables.md", rows)
    if arguments.baseline is not None:
        write_rows(
            arguments.input_dir / "optimization_speedups.csv",
            compare_baseline(arguments.baseline, rows),
        )
    print(f"Merged {len(rows)} timing rows in {arguments.input_dir}")


if __name__ == "__main__":
    main()
