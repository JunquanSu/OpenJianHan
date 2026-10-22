# Two-bank repair evidence — 2026-10-22

This archive accompanies [the repair report](../../lateral_repair.md),
[angular reliability](../../angular_lateral_repair.md), and
[complex matching investigation](../../complex_matching_lateral_repair.md).
The original failing experiments remain in
[the preceding archive](../2026-10-22-imaginary/README.md).

Public inputs and outputs are Float64. The repaired Julia, C++, and Rust paths
use independent working precision/truncation comparisons near the imaginary
frequency axis, with the original mandatory Cauchy–Riemann checks. Exact-axis
points are outside this lateral guarantee. Nonzero bank offsets are retained
throughout; the two sides are never averaged.

## Results and artifact map

| Evidence | Files | Interpretation |
|---|---|---|
| Julia regular grid | `julia_sweep*.csv` | 168 modes; 3024 physical components and 1680 coefficient/amplitude components pass. |
| Julia extreme grid | `julia_large*.csv` | Eight ±1e-8±100i modes; 96 finite physical components and 80 coefficient/amplitude components pass. Sixteen branch queries at r=10 explicitly reject Float64 range/rounding limits. |
| Independent horizon | `horizon_reference.csv`, `horizon_germ_probe.csv` | Changes precision, order and germ location; reference disagreement below 5.51e-54. |
| Exact-input before/after | `before_after*.csv`, `before_after_binaries.json` | 576 component comparisons; archived lambda is supplied unchanged to both new kernels. |
| Full cross-language grid | `native_comparison.csv` | 9072 successful components; fixed/supplied-angular/native-angular calls and scalar/batch identity. |
| Final complete interfaces | `interface_*.csv`, `python_interface_checks.*`, `julia_interface_checks.*` | Frozen-library scalar/batch, derivatives through order 4, unit normalization, amplitudes, connections, determinant, Wronskian and wide Green evaluation. Both signs of each frequency coordinate are covered at magnitude 100. |
| Ordinary API regressions | `native_*tests.log`, `rust_legacy_final_comparison.csv` | Existing Python/Julia API checks and frozen old-mode references, including the restored near-extremal complex case. The retained `native_python_pre_fix_failure.log` records the failure that led to that restoration. |
| Angular pointwise guard | `angular_lateral_repair.csv`, `angular_*log` | 24 tail components, 112 large-parameter assertions and 62 ordinary/edge assertions; same sheet and phase retained. |
| Angular monodromy | `angular_monodromy.csv`, `angular_spin_monodromy.csv` | Original scalar and gravitational one-turn sheet exchange / two-turn restoration remain unchanged. |
| Angular cut inherited by radial modes | `inherited_angular_cut.csv`, `inherited_angular_cut_summary.txt` | Same frequency, different continued lambda: single-turn exchange and two-turn restoration remain after repair, with independent CR/ODE checks. |
| Complex matching | `complex_matching_*.csv` | Retains unsuccessful 180-term experiments as well as successful 512/768-term and independent-anchor comparisons. |
| C++ provenance | `cpp_final_manifest.json`, `cpp_sweep_metadata.json` | Exact tested image hashes, relation of bulk and final Green evidence, debug/release and atomic-build checks. |
| C++ original real path | `cpp_real_path_regression.json` | 144000 complex state components remain bitwise identical to the old implementation. |
| Rust provenance | `rust_validation_summary.json` | Independent MPFR implementation, completed grid/large tests, rejected experiments, final ordinary-mode regression and image hashes. |
| Accuracy figure | `lateral_repair_accuracy.png/.svg`, `accuracy_*` | Maximum component errors; identical rounded outputs appear at an explicitly labelled display floor. |
| Dedicated performance | `benchmark_*.csv`, `benchmark_manifest.json`, `benchmark_summary.md`, `lateral_repair_performance.png/.svg` | Warm, one-thread, serial three-sample measurements of the protected path with all guard checks enabled. |
| GMP host inspection | `python_gmp_allocator.json`, `julia_gmp_allocator.txt` | Read-only confirmation of different active allocation hooks in the same GMP image; a plausible contributor to Rust/MPFR host timing differences, not an isolated causal test. |

`manifest.json` hashes the selected artifacts and the final numerical source
tree. Libraries/toolchains are not distributed as scientific records.

The 9072-component run predates the additive native Green symbol and the
extreme-only endpoint refinement. Its `abs(Im omega)<=30` arithmetic was
preserved. Its manifest captured library hashes at completion rather than
before loading; those end hashes alone do not identify its loaded images.
Final interface tests instead load immutable, content-hashed copies and record
their exact hashes. The C++ and Rust backend manifests further distinguish
intermediate images from final-image tests. Do not combine their timestamps or
source hashes into a fictitious single run.

## Reproduce

From the repository root, install the pinned Julia environments and native
dependencies described in [native interfaces](../../native_interfaces.md).
Python requires NumPy; plotting uses CairoMakie.

```sh
sh native/build_all.sh
julia --project=. test/runtests.jl
julia --project=. validation/lateral_horizon_reference.jl
julia --project=. validation/lateral_repair.jl
julia --project=. validation/lateral_repair.jl --large
julia --project=. validation/angular_lateral_repair.jl
julia --project=. validation/inherited_angular_cut.jl --input-dir output/lateral_repair --output-dir output/lateral_repair
python3 validation/compare_lateral_before_after.py --prepare
julia --project=. validation/lateral_before_after_reference.jl
python3 validation/compare_lateral_before_after.py
python3 validation/compare_lateral_backends.py
julia --project=. validation/lateral_interface_reference.jl
julia --project=. validation/lateral_green_supplement.jl
python3 validation/check_lateral_interfaces.py
julia --project=. validation/check_lateral_interfaces.jl
python3 native/test_python.py
julia --project=. native/test_julia.jl
JULIA_NUM_THREADS=2 julia --project=. validation/lateral_thread_safety.jl
python3 validation/summarize_lateral_repair.py
julia --project=examples/plotting examples/plotting/plot_lateral_repair.jl
```

Run performance only after all accuracy work has stopped, with Julia, OpenBLAS
and Accelerate configured for one thread. Run the two commands consecutively,
not concurrently:

```sh
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 validation/benchmark_lateral.py 3
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 julia --project=. validation/benchmark_lateral.jl 3
python3 validation/summarize_lateral_performance.py
julia --project=examples/plotting examples/plotting/plot_lateral_performance.jl
julia --project=. validation/inspect_gmp_allocator.jl
JH_GMP_LIBRARY=$(julia --project=. -e 'using Libdl; print(Libdl.dlpath(Libdl.dlopen(Base.GMP.libgmp)))')
python3 validation/inspect_gmp_allocator.py "$JH_GMP_LIBRARY"
python3 validation/archive_lateral_repair.py
python3 validation/verify_lateral_archive.py
```

The host inspection is independent of numerical timing. It compares the same
GMP image in separate processes and never changes its allocation functions.
The archiver expects the complete selected bundle, including backend-specific
records listed in their manifests; the central commands above reproduce the
main scientific grids, caller comparisons, figures and timing experiment.

To redraw accuracy figures using the frozen tables without numerical solves:

```sh
python3 validation/summarize_lateral_repair.py --input-dir docs/benchmarks/2026-10-22-lateral-repair
julia --project=examples/plotting examples/plotting/plot_lateral_repair.jl docs/benchmarks/2026-10-22-lateral-repair
```

These are numerical convergence tests, not interval enclosures. The radial
reference solves the equation with the **supplied lambda**; it does not also
certify that lambda's angular eigenvalue. Actual Float64 overflow cannot be
repaired by increasing internal precision. A finite Green value can still be
formed before narrowing when its individual factors exceed that range.
