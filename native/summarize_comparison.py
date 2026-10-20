"""Merge retained raw timings; emit concise, reproducible tables, no hidden fit."""
import csv
from pathlib import Path
import platform
import sys

ROOT = Path(__file__).resolve().parents[1]
files = [
    "comparison_native_cpp.csv",
    "comparison_native_rust.csv",
    "comparison_python.csv",
    "comparison_julia.csv",
]
rows = []
for name in files:
    with (ROOT / "output" / name).open() as stream:
        rows.extend(csv.DictReader(stream))
with (ROOT / "output" / "language_comparison.csv").open("w") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
with (ROOT / "output" / "language_comparison_tables.md").open("w") as stream:
    stream.write("# Same-machine measurements: a=0.7, six complex outputs, CR enabled\n\n")
    stream.write(
        "All times are in ms; init uses a precomputed separation constant, "
        "init_full includes the angular solve; queries cover 1000 points.\n\n"
    )
    stream.write("| Backend | Caller | Operation | ω=1e-4 | ω=.01 | ω=1 | ω=10 | ω=100 |\n")
    stream.write("|---|---|---|---:|---:|---:|---:|---:|\n")
    groups = list(dict.fromkeys((r["backend"], r["caller"], r["operation"]) for r in rows))
    for group in groups:
        selected = [
            r
            for r in rows
            if (r["backend"], r["caller"], r["operation"]) == group and float(r["a"]) == 0.7
        ]
        selected.sort(key=lambda r: float(r["omega_re"]))
        if len(selected) != 5:
            raise ValueError(f"incomplete benchmark group {group}")
        stream.write(
            "| "
            + " | ".join(group)
            + " | "
            + " | ".join(f"{float(r['median_seconds'])*1000:.4f}" for r in selected)
            + " |\n"
        )
print(f"Merged {len(rows)} timing rows; tables: output/language_comparison_tables.md")
