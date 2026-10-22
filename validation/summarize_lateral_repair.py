"""Summarize retained lateral-frequency comparisons without running solvers.

Run from any directory:
    python3 validation/summarize_lateral_repair.py [--input-dir DATA_DIRECTORY]

The comparison files store scalar components, not one complete state per row.
Exact zero differences mean identical rounded reference/output values; they
are not certificates of zero error relative to the mathematical solution.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from datetime import datetime, timezone
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DIRECTORY = ROOT / "output" / "lateral_repair"


def read_table(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"Empty comparison table: {path}")
    return rows


def number(row: dict[str, str], column: str) -> float:
    value = float(row[column])
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite {column}: {row}")
    return value


def maximum(rows: list[dict[str, str]], column: str) -> float | None:
    return max((number(row, column) for row in rows), default=None)


def count_cases(rows: list[dict[str, str]], columns: tuple[str, ...]) -> int:
    return len({tuple(row[column] for column in columns) for row in rows})


def native_summary(rows: list[dict[str, str]]) -> dict:
    by_backend = {}
    for backend in sorted({row["backend"] for row in rows}):
        selected = [row for row in rows if row["backend"] == backend]
        successful = [row for row in selected if row["status"] == "ok"]
        by_backend[backend] = {
            "component_records": len(selected),
            "construction_cases": count_cases(
                selected, ("omega_re", "omega_im", "lambda_source", "call")
            ),
            "status_counts": dict(Counter(row["status"] for row in selected)),
            "max_relative_difference": maximum(successful, "relative_error"),
            "max_lambda_relative_difference": maximum(successful, "lambda_error"),
            "max_scalar_batch_difference": maximum(successful, "batch_error"),
            "max_cr_acceptance_ratio": maximum(successful, "cr_ratio"),
        }
    return {
        "component_records": len(rows),
        "status_counts": dict(Counter(row["status"] for row in rows)),
        "by_backend": by_backend,
        "note": "Full calls include native angular lambda; supplied calls use the given lambda.",
    }


def build_summary(directory: Path) -> tuple[dict, list[dict]]:
    paths = {
        "before_after": directory / "before_after.csv",
        "native_comparison": directory / "native_comparison.csv",
        "angular": directory / "angular_lateral_repair.csv",
    }
    tables = {name: read_table(path) for name, path in paths.items()}
    before_after = tables["before_after"]
    angular = tables["angular"]
    plot_rows = []
    radial = {}
    backends = sorted({row["backend"] for row in before_after})

    for backend in backends:
        selected = [row for row in before_after if row["backend"] == backend]
        radial[backend] = {
            "component_records": len(selected),
            "max_original_relative_error": maximum(selected, "before_relative_error"),
            "max_repaired_relative_error": maximum(selected, "after_relative_error"),
            "identical_rounded_repaired_values": sum(
                number(row, "after_relative_error") == 0 for row in selected
            ),
        }

    for panel, sign, radius, components in (
        ("upper_rup", 1, 5.0, (4, 5, 6)),
        ("lower_rin", -1, 3.0, (1, 2, 3)),
    ):
        selected_panel = [
            row
            for row in before_after
            if number(row, "omega_im") * sign > 0
            and number(row, "r") == radius
            and int(row["component"]) in components
        ]
        magnitudes = sorted({abs(number(row, "omega_im")) for row in selected_panel})
        for backend in backends:
            for magnitude in magnitudes:
                selected = [
                    row
                    for row in selected_panel
                    if row["backend"] == backend
                    and abs(number(row, "omega_im")) == magnitude
                ]
                if not selected:
                    raise ValueError(f"Missing panel data: {panel}, {backend}, {magnitude}")
                plot_rows.append(
                    {
                        "panel": panel,
                        "backend": backend,
                        "sigma": magnitude,
                        "x": "",
                        "component_records": len(selected),
                        "before_max_relative_error": maximum(
                            selected, "before_relative_error"
                        ),
                        "after_max_relative_error": maximum(
                            selected, "after_relative_error"
                        ),
                        "after_zero_records": sum(
                            number(row, "after_relative_error") == 0 for row in selected
                        ),
                    }
                )

    for row in angular:
        reference = Decimal(row["reference_abs_value"])
        if reference <= 0:
            raise ValueError("Relative angular comparison requires a nonzero reference")
        row["original_relative_error"] = str(Decimal(row["native_abs_error"]) / reference)

    for point in sorted({number(row, "x") for row in angular}):
        selected = [row for row in angular if number(row, "x") == point]
        plot_rows.append(
            {
                "panel": "angular_tail",
                "backend": "julia",
                "sigma": "",
                "x": point,
                "component_records": len(selected),
                "before_max_relative_error": maximum(selected, "original_relative_error"),
                "after_max_relative_error": maximum(selected, "repaired_relative_error"),
                "after_zero_records": sum(
                    number(row, "repaired_relative_error") == 0 for row in selected
                ),
            }
        )

    sources = {
        name: {
            "file": path.name,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "component_records": len(tables[name]),
        }
        for name, path in paths.items()
    }
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "sources": sources,
        "radial_before_after": {
            "component_records": len(before_after),
            "by_backend": radial,
            "reference": "Same supplied lambda for original and repaired evaluations; retained Julia reference.",
            "imaginary_magnitudes": sorted(
                {abs(number(row, "omega_im")) for row in before_after}
            ),
            "real_frequencies": sorted({number(row, "omega_re") for row in before_after}),
        },
        "native_reference_comparison": native_summary(tables["native_comparison"]),
        "angular_tail": {
            "component_records": len(angular),
            "max_original_relative_error": maximum(angular, "original_relative_error"),
            "max_repaired_relative_error": maximum(angular, "repaired_relative_error"),
            "max_reference_degree_relative_difference": maximum(
                angular, "reference_degree_relative_difference"
            ),
            "guard_precisions": sorted({int(row["guard_bits"]) for row in angular}),
            "guard_degrees": sorted({int(row["guard_degree"]) for row in angular}),
            "reference": "320-bit independently recomputed eigenpair, L160/L192 and analytic Jacobi derivatives.",
        },
        "plot_aggregation": {
            "radial": "Maximum over both real-frequency signs and three components (value and two r derivatives).",
            "angular": "Maximum over four lateral c values and S, S_x, S_xx at each x.",
            "zero_display_floor": 1e-17,
        },
        "limits": [
            "Zero recorded differences mean identical rounded outputs, not zero mathematical error.",
            "Cross-language agreement is a numerical comparison, not an interval certificate.",
            "Radial before/after panels stop at |Im(omega)|=10; the native sweep stops at 30.",
            "Angular |Im(c)|=100 is a different parameter from radial |Im(omega)|=100.",
            "No solver timings are interpreted as isolated performance measurements.",
        ],
    }
    return summary, plot_rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_DIRECTORY)
    args = parser.parse_args()
    directory = args.input_dir.resolve()
    summary, plot_rows = build_summary(directory)
    (directory / "accuracy_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    with (directory / "accuracy_plot_data.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(plot_rows[0]))
        writer.writeheader()
        writer.writerows(plot_rows)

    lines = ["Lateral-frequency accuracy summary", ""]
    for backend, values in summary["radial_before_after"]["by_backend"].items():
        lines.append(
            f"{backend}: {values['component_records']} original/repaired component comparisons; "
            f"maximum relative error {values['max_original_relative_error']:.6e} -> "
            f"{values['max_repaired_relative_error']:.6e}."
        )
    native = summary["native_reference_comparison"]
    lines.append(
        f"Native sweep: {native['component_records']} component records; statuses {native['status_counts']}."
    )
    for backend, values in native["by_backend"].items():
        lines.append(
            f"  {backend}: maximum reference difference {values['max_relative_difference']:.6e}; "
            f"scalar/batch difference {values['max_scalar_batch_difference']:.6e}."
        )
    angular = summary["angular_tail"]
    lines.append(
        f"Angular tails: {angular['component_records']} components; maximum relative error "
        f"{angular['max_original_relative_error']:.6e} -> {angular['max_repaired_relative_error']:.6e}."
    )
    lines.extend(["", *summary["limits"]])
    text = "\n".join(lines) + "\n"
    (directory / "accuracy_summary.txt").write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
