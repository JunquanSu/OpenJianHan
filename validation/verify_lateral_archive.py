"""Verify the frozen repair bundle without rerunning expensive solvers.

Checks integrity against the final source/image manifest, accepted comparisons,
the explicitly expected Float64 range failures, and complete caller identities.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "docs/benchmarks/2026-10-22-lateral-repair"


def rows(name):
    with (DIRECTORY / name).open() as stream:
        return list(csv.DictReader(stream))


def require(condition, description):
    if not condition:
        raise ValueError(description)


def main():
    manifest = json.loads((DIRECTORY / "manifest.json").read_text())
    for group, base in (("artifact_sha256", DIRECTORY), ("source_sha256", ROOT)):
        for name, expected in manifest[group].items():
            actual = hashlib.sha256((base / name).read_bytes()).hexdigest()
            require(actual == expected, f"hash mismatch: {name}")

    expected_counts = {
        "julia_sweep.csv": (3024, 0),
        "julia_sweep_metadata.csv": (1680, 0),
        "julia_large.csv": (96, 16),
        "julia_large_metadata.csv": (80, 0),
        "native_comparison.csv": (9072, 0),
    }
    for name, (accepted, rejected) in expected_counts.items():
        table = rows(name)
        require(sum(row["status"] == "ok" for row in table) == accepted, name)
        require(len(table) == accepted + rejected, name)
    for row in rows("native_comparison.csv"):
        require(float(row["relative_error"]) <= 1e-10, "native/reference threshold")
        require(float(row["batch_error"]) == 0, "native scalar/batch identity")

    interfaces = rows("julia_interface_checks.csv")
    require(len(interfaces) == 644, "incomplete Julia interface results")
    for row in interfaces:
        require(float(row["relative_error"]) <= 1e-10, "Julia/reference threshold")
        if row["kind"] == "wronskian":
            require(
                float(row["python_relative_difference"]) <= 8 * math.ulp(1.0),
                "host W rounding",
            )
        else:
            require(row["python_bitwise_equal"] == "true", "direct ABI caller identity")
    python = json.loads((DIRECTORY / "python_interface_checks.json").read_text())
    require(python["checks"] == 644 and not python["failures"], "Python interface results")
    require(
        python["library_sha256"] == manifest["final_library_sha256"], "interface images"
    )
    timing = json.loads((DIRECTORY / "benchmark_manifest.json").read_text())
    require(
        timing["library_sha256"] == manifest["final_library_sha256"], "benchmark images"
    )
    for row in rows("benchmark_python.csv") + rows("benchmark_julia.csv"):
        require(int(row["samples"]) >= 3, "insufficient benchmark samples")
        low, mid, high = (
            float(row[key]) for key in ("min_seconds", "median_seconds", "max_seconds")
        )
        require(0 < low <= mid <= high < math.inf, "invalid benchmark interval")
        require(math.isfinite(float(row["checksum"])), "nonfinite benchmark checksum")
    print(
        f"Verified {len(manifest['source_sha256'])} source hashes and {len(manifest['artifact_sha256'])} artifacts."
    )
    print(
        "9072 native comparisons, 644 complete API comparisons per caller, and expected range boundaries verified."
    )


if __name__ == "__main__":
    main()
