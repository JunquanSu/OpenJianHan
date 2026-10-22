"""Freeze selected repair evidence and hash the final reviewable source tree.

This copies scientific records, never libraries, toolchains or scratch traces.
Run after all checks and plots complete; output remains ignored until copied
here into the dated, version-controlled documentation archive.
"""
from __future__ import annotations

import csv
import hashlib
import json
import platform
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "output/lateral_repair"
TARGET = ROOT / "docs/benchmarks/2026-10-22-lateral-repair"

ARTIFACTS = """
julia_sweep.csv julia_sweep_metadata.csv julia_large.csv julia_large_metadata.csv
julia_tests.log thread_safety.log horizon_reference.csv horizon_germ_probe.csv
before_after.csv before_after_binaries.json before_after_inputs.csv before_after_reference.csv
native_comparison.csv native_comparison.json
interface_reference.csv interface_supplement.csv
python_interface_checks.csv python_interface_checks.json python_interface_checks.log
julia_interface_checks.csv julia_interface_checks.log
native_python_tests.log native_julia_tests.log
native_python_pre_fix_failure.log rust_legacy_final_comparison.csv
angular_lateral_repair.csv angular_lateral_repair.log angular_final_smoke.log
angular_monodromy.csv angular_spin_monodromy.csv angular_rayleigh_review.csv
inherited_angular_cut.csv inherited_angular_cut_summary.txt
angular_repair_summary.txt angular_scalar_recheck.log angular_spin_recheck.log
complex_matching_negative.csv complex_matching_negative_order512.csv
complex_matching_positive.csv complex_matching_positive_order512.csv
complex_matching_positive_strict_germ_limit.csv
cpp_sweep.jsonl cpp_sweep_metadata.json cpp_sweep_summary.json
cpp_julia_sweep_comparison.csv cpp_horizon_reference_comparison.csv
cpp_real_path_regression.json cpp_output_rounding_certificate.json
cpp_green_large_fixture.json cpp_green_fixture.log cpp_final_manifest.json cpp_atomic_build_check.json
cpp_pre_rounding_large_final.jsonl cpp_pre_rounding_large_final_metadata.json
cpp_large_summary.json cpp_large_connection_reference.csv cpp_green_initial_failure.json
cpp_legacy_validation.csv cpp_regression.log
rust_validation_summary.json rust_final_fixed_comparison.csv rust_large_final.csv
rust_green_precise_100.csv rust_green_reference_comparison.csv
rust_crosscheck_cpp_positive_green.csv rust_unit.log rust_large_matching_unit.log
accuracy_summary.json accuracy_summary.txt accuracy_plot_data.csv
lateral_repair_accuracy.png lateral_repair_accuracy.svg
benchmark_python.csv benchmark_julia.csv benchmark_manifest.json benchmark_summary.md
python_gmp_allocator.json julia_gmp_allocator.txt
lateral_repair_performance.png lateral_repair_performance.svg
""".split()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def count_status(name):
    counts = {}
    with (SOURCE / name).open() as stream:
        for row in csv.DictReader(stream):
            status = row["status"]
            counts[status] = counts.get(status, 0) + 1
    return counts


def main():
    missing = [name for name in ARTIFACTS if not (SOURCE / name).is_file()]
    if missing:
        raise FileNotFoundError(f"incomplete evidence: {missing}")
    interface = json.loads((SOURCE / "python_interface_checks.json").read_text())
    if interface["failures"]:
        raise ValueError("interface checks must pass before archiving")
    final_libraries = {
        backend: digest(
            ROOT
            / f"native/build/libjianghan_{backend}.{'dylib' if sys.platform == 'darwin' else 'so'}"
        )
        for backend in ("cpp", "rust")
    }
    if final_libraries != interface["library_sha256"]:
        raise ValueError("shared libraries changed after final interface validation")
    TARGET.mkdir(parents=True, exist_ok=True)
    for name in ARTIFACTS:
        shutil.copy2(SOURCE / name, TARGET / name)

    patterns = (
        "src/*.jl",
        "bindings/python/*.py",
        "bindings/julia/*.jl",
        "native/cpp/*.cpp",
        "native/cpp/detail/*.hpp",
        "native/cpp/build.sh",
        "native/include/*.h",
        "native/rust/src/*.rs",
        "native/rust/build.*",
        "native/rust/Cargo.*",
        "validation/*.jl",
        "validation/*.py",
        "validation/*.cpp",
        "test/runtests.jl",
        "examples/plotting/plot_lateral*.jl",
        "examples/plotting/Project.toml",
        "examples/plotting/Manifest.toml",
        ".github/workflows/*.yml",
        "Project.toml",
        "Manifest.toml",
    )
    sources = sorted(
        {path for pattern in patterns for path in ROOT.glob(pattern) if path.is_file()}
    )
    manifest = {
        "date": "2026-10-22",
        "baseline_commit": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip(),
        "environment": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "python": sys.version,
            "julia": "1.11.9",
            "rust": "1.90.0",
            "mpfr": "4.2.1, TLS enabled",
            "gmp": "6.3.0",
            "boost": "1.82 headers",
            "cpp_compiler": "Apple clang 17.0.0 (clang-1700.0.13.5)",
            "cpu": "Apple M4 Pro",
        },
        "final_library_sha256": final_libraries,
        "interface_checks": interface,
        "status_counts": {
            name: count_status(name)
            for name in (
                "julia_sweep.csv",
                "julia_sweep_metadata.csv",
                "julia_large.csv",
                "julia_large_metadata.csv",
                "native_comparison.csv",
            )
        },
        "source_sha256": {str(path.relative_to(ROOT)): digest(path) for path in sources},
        "artifact_sha256": {name: digest(TARGET / name) for name in ARTIFACTS},
        "provenance_notes": [
            "The 9072-row cross-language run predates the additive Green ABI and extreme-only endpoint refinements. Its numerical paths for abs(Im omega)<=30 were preserved. Its native_comparison.json hashes were read at completion, not from immutable pre-load snapshots; do not identify the loaded image from those end hashes alone.",
            "Final Python/Julia interface checks load immutable content-hashed snapshots and test their exact hashes. Before/after data also identify the loaded snapshots.",
            "The C++ 192-mode sweep uses an identified pre-Green image with the final output-rounding gate; cpp_final_manifest.json records its relation to the final library and the final Green/debug/legacy tests.",
            "Rust large_final state data predate the extreme-only MP endpoint-coordinate refinement; final Green checks and complete interface checks cover the final image. Detailed intermediate scope is retained in rust_validation_summary.json.",
            "Numerical convergence is not a rigorous interval error bound. Exact imaginary-axis values and arbitrary untested parameters are outside the guarantee.",
        ],
    }
    (TARGET / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Archived {len(ARTIFACTS)} artifacts at {TARGET}")


if __name__ == "__main__":
    main()
