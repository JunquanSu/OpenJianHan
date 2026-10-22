"""Summarize only the dedicated serial protected-path benchmark."""
from __future__ import annotations

import csv
import hashlib
import json
import platform
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "output/lateral_repair"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    files = ("benchmark_python.csv", "benchmark_julia.csv")
    rows = [row for name in files for row in csv.DictReader((DIRECTORY / name).open())]
    if len(rows) != 34:
        raise ValueError(f"expected 34 complete benchmark rows, found {len(rows)}")
    if any(int(row["samples"]) < 3 for row in rows):
        raise ValueError("benchmark needs at least three measured samples")
    sample_counts = {int(row["samples"]) for row in rows}
    if len(sample_counts) != 1:
        raise ValueError("all benchmark paths must use the same sample count")
    lines = [
        "| Backend | Caller | Im(omega) | Init (ms) | Scalar, 2 radii (ms) | Batch, 2 radii (ms) |",
        "|---|---|---:|---:|---:|---:|",
    ]
    groups = sorted({(row["backend"], row["caller"], row["omega_im"]) for row in rows})
    for backend, caller, imaginary in groups:
        selected = {
            row["operation"]: 1e3 * float(row["median_seconds"])
            for row in rows
            if (row["backend"], row["caller"], row["omega_im"])
            == (backend, caller, imaginary)
        }
        lines.append(
            f"| {backend} | {caller} | {imaginary} | {selected['init']:.3f} | "
            f"{selected['scalar_2']:.3f} | {selected['batch_2']:.3f} |"
        )
    (DIRECTORY / "benchmark_summary.md").write_text("\n".join(lines) + "\n")
    manifest = {
        "platform": platform.platform(),
        "cpu": "Apple M4 Pro",
        "python": sys.version,
        "julia": "1.11.9",
        "cpp_compiler": "Apple clang 17.0.0; -O3 -DNDEBUG; no fast math",
        "boost": "1.82 headers",
        "rust_compiler": "rustc 1.90.0 (1159e78c4 2025-09-14), release thin LTO",
        "mpfr": "4.2.1 with TLS",
        "gmp": "6.3.0; host allocation hooks recorded separately",
        "threads": 1,
        "measured_samples": sample_counts.pop(),
        "warmup": "each operation once before measurement; Julia compilation excluded",
        "execution": "Python then Julia, serially after accuracy jobs completed",
        "parameters": {
            "s": -2,
            "l": 2,
            "m": 2,
            "a": 0.7,
            "lambda": 4,
            "omega_re": 1e-6,
            "omega_im": [-0.001, 10],
            "query_radii": [3, 5],
        },
        "outputs": "six complex components per radius: two states and their first/second derivatives",
        "init": "radial construction with supplied lambda, including guard validation; angular solve excluded",
        "precision": "public Float64; all default CR and independent guard checks enabled",
        "source_sha256": {
            str(path.relative_to(ROOT)): sha256(path)
            for path in (
                ROOT / "validation/benchmark_lateral.py",
                ROOT / "validation/benchmark_lateral.jl",
            )
        },
        "library_sha256": {
            backend: sha256(
                ROOT
                / f"native/build/libjianghan_{backend}.{'dylib' if sys.platform == 'darwin' else 'so'}"
            )
            for backend in ("cpp", "rust")
        },
        "artifacts_sha256": {name: sha256(DIRECTORY / name) for name in files},
        "limitations": [
            "Three samples document observed variation; small differences are not statistically significant.",
            "These guarded complex-frequency costs cannot be extrapolated from the real-frequency microsecond/millisecond benchmarks.",
            "Python raw_scalar_2 isolates tuple construction approximately; it still uses ctypes, not a direct C++ or Rust executable.",
        ],
    }
    (DIRECTORY / "benchmark_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    print("\n".join(lines))


if __name__ == "__main__":
    main()
