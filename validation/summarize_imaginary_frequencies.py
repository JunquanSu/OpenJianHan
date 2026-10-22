"""Derive compact diagnostic tables without discarding failed or noisy cases.

The reported precision differences are differences between computations, not
certified errors against an exact solution. A returned local ODE/CR check does
not establish the global ingoing/outgoing boundary condition.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def load_cases(directory, suite):
    return json.loads((directory / f"julia_{suite}.json").read_text())


def state(row, radius, components):
    return [
        complex(float(row[f"state_{radius}_{j}_re"]), float(row[f"state_{radius}_{j}_im"]))
        for j in components
    ]


def shape_distance(first, second):
    """Chordal distance of [R:R']; invariant under independent rescaling."""
    scale_first, scale_second = max(map(abs, first)), max(map(abs, second))
    first = [value / scale_first for value in first]
    second = [value / scale_second for value in second]
    return abs(first[0] * second[1] - first[1] * second[0]) / (
        math.hypot(*map(abs, first)) * math.hypot(*map(abs, second))
    )


def write_rows(path, rows):
    if not rows:
        raise ValueError(f"empty summary: {path}")
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def precision_comparison(cases):
    rows = []
    for index in range(0, len(cases), 2):
        low, high = cases[index : index + 2]
        for branch, components in (("in", (1, 2, 3)), ("up", (4, 5, 6))):
            difference = math.nan
            if low["status"] == high["status"] == "returned_checks_pass":
                first = [
                    value
                    for radius in (3, 5, 10)
                    for value in state(low, radius, components)
                ]
                second = [
                    value
                    for radius in (3, 5, 10)
                    for value in state(high, radius, components)
                ]
                difference = max(abs(x - y) for x, y in zip(first, second)) / max(
                    map(abs, second)
                )
            rows.append(
                dict(
                    omega_im=low["omega_im"],
                    branch=branch,
                    lower_bits=low["bits"],
                    higher_bits=high["bits"],
                    low_status=low["status"],
                    high_status=high["status"],
                    relative_difference_to_higher_norm=difference,
                )
            )
    return rows


def cut_limits(cases):
    rows = []
    for index in range(0, len(cases), 2):
        right, left = cases[index : index + 2]
        assert float(right["omega_re"]) == -float(left["omega_re"]) > 0
        assert right["omega_im"] == left["omega_im"]
        for radius in (3, 5, 10):
            for branch, components in (("in", (1, 2)), ("up", (4, 5))):
                distance = math.nan
                if right["status"] == left["status"] == "returned_checks_pass":
                    distance = shape_distance(
                        state(right, radius, components), state(left, radius, components)
                    )
                rows.append(
                    dict(
                        omega_im=right["omega_im"],
                        epsilon=right["omega_re"],
                        bits=right["bits"],
                        lambda_mode=right["lambda_mode"],
                        branch=branch,
                        radius=radius,
                        shape_distance=distance,
                        right_status=right["status"],
                        left_status=left["status"],
                    )
                )
    return rows


def summarize_native(directory):
    """Regenerate the plot's native comparison directly from the raw JSONL."""
    groups = {}
    counts = {}
    for prefix in (
        "native_pure_imaginary",
        "native_negative_zero",
        "native_right_limit",
        "native_left_limit",
    ):
        records = [
            json.loads(line)
            for line in (directory / f"{prefix}.jsonl").read_text().splitlines()
            if line
        ]
        groups[prefix] = records
        queries = [event for row in records for event in row["events"] if "states" in event]
        ratios = [
            event["diagnostics"]["cr_max_acceptance_ratio"]
            for row in records
            for event in row["events"]
            if "diagnostics" in event
        ]
        counts[prefix] = {
            "stages": len(records),
            "queries": len(queries),
            "timeouts": sum(row["timeout"] for row in records),
            "max_ode_residual": max(
                value for event in queries for value in event["ode_residual"]
            ),
            "max_cr_acceptance_ratio": max(ratios),
        }
    axis = {
        (row["omega_im"], row["backend"]): row
        for row in groups["native_pure_imaginary"]
        if row["operation"] == "radial_explicit"
    }
    comparisons = []
    components = ("Rin", "Rin_prime", "Rin_second", "Rup", "Rup_prime", "Rup_second")
    for imaginary in sorted({key[0] for key in axis}):
        first, second = (axis[imaginary, backend] for backend in ("cpp", "rust"))
        assert first["supplied_lambda"] == second["supplied_lambda"]
        for radius in (3, 5, 10):
            events = [
                next(
                    event
                    for event in row["events"]
                    if event.get("radius") == radius and "states" in event
                )
                for row in (first, second)
            ]
            for component, pair_first, pair_second in zip(
                components, events[0]["states"], events[1]["states"]
            ):
                x, y = complex(*pair_first), complex(*pair_second)
                comparisons.append(
                    dict(
                        omega_im=imaginary,
                        radius=float(radius),
                        component=component,
                        cpp_abs=abs(x),
                        rust_abs=abs(y),
                        symmetric_relative_difference=abs(x - y)
                        / max(abs(x), abs(y), 1e-300),
                    )
                )
    write_rows(directory / "native_detailed_comparisons.csv", comparisons)
    return counts


def summarize_seed_sensitivity(directory):
    """Regenerate the stable-reference seed-position comparison."""

    def load(name):
        with (directory / name).open() as source:
            return {
                (row["omega_im"], row["WKB"], row["r"]): row
                for row in csv.DictReader(source)
            }

    first = load("radial_audit_query_route.csv")
    second = load("radial_audit_query_route_seed1.05.csv")
    assert first.keys() == second.keys()
    rows = []
    for key, row in first.items():
        other = second[key]
        x = [
            complex(float(row[f"inward_{label}_re"]), float(row[f"inward_{label}_im"]))
            for label in ("R", "dR")
        ]
        y = [
            complex(float(other[f"inward_{label}_re"]), float(other[f"inward_{label}_im"]))
            for label in ("R", "dR")
        ]
        scale = max(map(abs, x))
        assert scale > 0
        difference = math.hypot(*(abs((a - b) / scale) for a, b in zip(x, y))) / math.hypot(
            *(abs(a / scale) for a in x)
        )
        rows.append(
            dict(
                omega_im=key[0],
                WKB=key[1],
                r=key[2],
                reference_R_dR_relative_difference=difference,
            )
        )
    write_rows(directory / "radial_audit_query_seed_sensitivity.csv", rows)


def verify_feature_data(directory, limits):
    """Verify the physical sheet/cut evidence, independently of return counts."""
    checks = {}
    for filename in ("angular_monodromy.csv", "angular_spin_monodromy.csv"):
        with (directory / filename).open() as source:
            rows = list(csv.DictReader(source))
        expected = {
            (degree, steps, turns)
            for degree in (24, 32, 40)
            for steps in (96, 192)
            for turns in (1, 2)
        }
        observed = {
            (int(row["degree"]), int(row["steps_per_turn"]), int(row["turns"]))
            for row in rows
        }
        checks[f"{filename}: complete refinement grid"] = observed == expected
        checks[f"{filename}: one-turn exchange"] = all(
            float(row["swapped_sheet_error"]) < 1e-8 for row in rows if row["turns"] == "1"
        )
        checks[f"{filename}: two-turn restoration"] = all(
            float(row["same_sheet_error"]) < 1e-8 for row in rows if row["turns"] == "2"
        )
        checks[f"{filename}: independent CR"] = all(
            row["cr_all_passed"].lower() == "true" for row in rows
        )

    def limit(mode, branch, bits):
        return next(
            float(row["shape_distance"])
            for row in limits
            if float(row["omega_im"]) == -0.1
            and float(row["epsilon"]) == 1e-6
            and row["lambda_mode"] == mode
            and row["branch"] == branch
            and row["bits"] == str(bits)
            and row["radius"] == 5
        )

    checks["Rin lateral difference tends to zero"] = limit("angular", "in", 53) < 1e-5
    for mode in ("angular", "fixed_4"):
        checks[f"Rup nonzero lateral limit: {mode}"] = limit(mode, "up", 53) > 1e-3
        checks[f"192-bit lateral confirmation: {mode}"] = (
            abs(limit(mode, "up", 53) - limit(mode, "up", 192)) < 1e-8
        )
    with (directory / "radial_audit_query_seed_sensitivity.csv").open() as source:
        sensitivity = list(csv.DictReader(source))
    metric = next(key for key in sensitivity[0] if key not in ("omega_im", "WKB", "r"))
    checks["Stable inward reference insensitive to seed position"] = (
        max(float(row[metric]) for row in sensitivity) < 1e-10
    )
    if not all(checks.values()):
        raise AssertionError(f"Feature evidence failed: {checks}")
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--directory", type=Path, default=ROOT / "output/imaginary_frequency"
    )
    arguments = parser.parse_args()
    directory = arguments.directory
    suites = {
        name: load_cases(directory, name)
        for name in ("smoke", "sides", "precision", "lateral_precision", "large_precision")
    }
    smoke = suites["smoke"]
    fields = (
        "case_id",
        "omega_im",
        "bits",
        "status",
        "failed_stage",
        "infinity_method",
        "max_ode_residual",
        "cr_max_acceptance_ratio",
        "error",
    )
    write_rows(
        directory / "julia_smoke_summary.csv",
        [{field: row.get(field, "") for field in fields} for row in smoke],
    )
    comparisons = precision_comparison(suites["precision"])
    write_rows(directory / "julia_precision_comparison.csv", comparisons)
    limits = cut_limits(suites["sides"]) + cut_limits(suites["lateral_precision"])
    write_rows(directory / "radial_cut_limits.csv", limits)
    native_counts = summarize_native(directory)
    summarize_seed_sensitivity(directory)
    git_head = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip()
    source_hashes = {
        str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
        for folder in ("src", "native/cpp", "native/include", "native/rust/src", "bindings")
        for path in sorted((ROOT / folder).rglob("*"))
        if path.is_file()
        and path.suffix in (".jl", ".rs", ".cpp", ".hpp", ".h", ".py")
        and not any(part in ("tmp", "__pycache__") for part in path.relative_to(ROOT).parts)
    }
    summary = {
        "date": "2026-10-22",
        "base_commit": git_head,
        "platform": platform.platform(),
        "numerical_sources_modified": bool(
            subprocess.check_output(
                [
                    "git",
                    "status",
                    "--porcelain",
                    "--",
                    "src",
                    "native/cpp",
                    "native/include",
                    "native/rust/src",
                    "bindings",
                ],
                cwd=ROOT,
                text=True,
            ).strip()
        ),
        "scope": {
            "radial": "s=-2,l=m=2,a=0.7,r=3,5,10",
            "imaginary_frequency_magnitudes": [
                1e-6,
                1e-4,
                1e-3,
                0.01,
                0.1,
                1,
                5,
                10,
                30,
                100,
            ],
            "julia_float64_local_tolerance": 1e-13,
            "julia_bigfloat_bits": 192,
            "julia_bigfloat_local_tolerance": 1e-28,
            "high_precision_angular_tolerance": 1e-38,
            "cr": "original independent stencils, unchanged thresholds",
            "timings": "startup/JIT and concurrent diagnostics included; not performance benchmarks",
        },
        "julia_suite_status_counts": {
            name: dict(Counter(row["status"] for row in rows))
            for name, rows in suites.items()
        },
        "julia_smoke_failures": [
            {key: row.get(key) for key in ("omega_im", "status", "error")}
            for row in smoke
            if row["status"] != "returned_checks_pass"
        ],
        "precision_comparisons": comparisons,
        "radial_cut_r5_sigma_0.1": [
            row for row in limits if float(row["omega_im"]) == -0.1 and row["radius"] == 5
        ],
        "source_sha256": source_hashes,
        "native_stage_and_query_counts": native_counts,
        "physical_feature_checks": verify_feature_data(directory, limits),
        "interpretation_limits": [
            "returned_checks_pass means finite values and local ODE checks only, not a global boundary certificate",
            "exact negative-imaginary frequencies need an explicit lateral convention",
            "192-bit computations are cross-checks, not universally certified references",
            "small absolute angular-function values may lose relative accuracy in Float64",
            "a fixed-lambda test isolates radial branching but is not an angular eigenmode at every frequency",
        ],
    }
    (directory / "diagnostic_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Wrote smoke, precision and two-sided cut tables plus source hashes.")


if __name__ == "__main__":
    main()
