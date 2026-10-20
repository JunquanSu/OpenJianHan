# Third-round benchmark and validation snapshot

Recorded on 2026-10-20, Apple M4 Pro, macOS arm64. Common measurements use
one thread, Float64, 15 warmed repetitions, all six complex radial outputs,
and the original mandatory CR checks. Timings include medians and observed
minima/maxima; they do not provide statistical confidence intervals.
See the [performance report](../../cross_language_performance.md) for the
mathematics, changes, accuracy limits and interpretation.

## Retained evidence

| File or directory | Contents |
|---|---|
| [language_comparison.csv](language_comparison.csv) | Final 600-row common comparison, including scalar and batch Julia |
| [language_comparison_tables.md](language_comparison_tables.md) | All calling paths at spin 0.7, in milliseconds |
| [comparison_native_cpp.csv](comparison_native_cpp.csv), [comparison_native_rust.csv](comparison_native_rust.csv) | Common native-process C ABI measurements |
| [comparison_python.csv](comparison_python.csv), [comparison_julia.csv](comparison_julia.csv) | Public/raw Python calls, direct Julia and Julia ccall |
| [comparison_rust_direct.csv](comparison_rust_direct.csv) | Separate direct Rust API run, fixed 10 repetitions |
| [optimization_speedups.csv](optimization_speedups.csv) | All matched before/after ratios, including slowdowns and timing ranges |
| [before/](before/) | Fresh pre-optimization measurements and their source/input hashes |
| [before_source.tar.gz](before_source.tar.gz) | Exact frozen numerical sources, bindings, build drivers and inputs needed to remeasure the baseline |
| [paired_native_variants.csv](paired_native_variants.csv) | 25 alternating old/new pairs over all 27 modes; both kernels use the current Python wrapper |
| [julia_variants_check.csv](julia_variants_check.csv) | 25 alternating pairs for seven targeted Julia modes and four operations |
| [initial_final_run/](initial_final_run/) | Earlier complete run and initial Julia paired checks that prompted investigation of scalar-query overhead |
| [benchmark_environment.json](benchmark_environment.json) | Hardware, compiler/interpreter versions, protocol and final source/input SHA-256 hashes |
| [validation_grid.csv](validation_grid.csv) | 1120-point Julia residual, conditioning and CR sweep |
| [precision_comparison.csv](precision_comparison.csv) | 27 comparisons against 192-bit Taylor-only references |
| [native_validation.csv](native_validation.csv) | Per-mode native state/amplitude errors, independent residuals, CR ratios and conditioning |
| [validation_summary.json](validation_summary.json) | Test counts and numerical maxima, with retained test logs |
| [julia_numerical_identity.csv](julia_numerical_identity.csv) | Final 27-mode exact comparison of states, connections, patch counts and CR statistics |
| [cpp_angular_validation.json](cpp_angular_validation.json), [rust_angular_validation.json](rust_angular_validation.json) | Angular comparison aggregates and provenance; C++ per-case temporary output was not retained |

The final [comparison figure](language_comparison.png) and
[speedup figure](optimization_speedups.png) also have vector
[comparison](language_comparison.svg) and
[speedup](optimization_speedups.svg) versions.
The previous published round is preserved in the
[older snapshot](../2026-10-20/README.md), including its original figures.

The baseline originally contains 580 common rows. The extra 20 Julia batch
rows emulate the new operation with two frozen scalar calls and six matrix
writes per radius. They were measured with the current driver's fallback
immediately before the first final run. `before/comparison_julia_original.csv`
retains the original Julia rows, and `before/comparison_julia_batch_driver.csv`
retains the complete supplemental driver run; only its batch rows enter the
600-row baseline. Its other measurements do not replace the earlier ones.

The paired checks have a separate protocol. Native old/new libraries run in
one Python process using an identical wrapper. The Julia checker loads two
modules in one process and collects garbage outside each timed region. Their
paired ratios are diagnostic evidence, not substitutes for the common-driver
timings. Source changes following the first final run are described in the
performance report; the earlier results are retained without selecting their
fastest values. Final source hashes were refreshed after an AST-checked
formatting-only change to `native/benchmark_julia_variants.jl`; numerical
sources did not change after the final common sweep.

## Reproduce figures from retained data

From the repository root, after installing the plotting dependencies:

```sh
julia --project=examples/plotting -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/plotting examples/plotting/plot_languages.jl \
    docs/benchmarks/2026-10-20-round3
```

This writes PNG/SVG files into the supplied archive directory. It does not
rerun numerical timings. Copy those figures to `docs/assets/` when deliberately
updating the homepage.

## Remeasure current and frozen code

Build/test current code as described in the
[interface guide](../../native_interfaces.md) and
[developer guide](../../development.md), then run:

```sh
JH_SAMPLES=15 sh native/run_comparison.sh
python3 native/summarize_comparison.py \
    --baseline docs/benchmarks/2026-10-20-round3/before/language_comparison.csv
julia --project=examples/plotting examples/plotting/plot_languages.jl
```

These new numbers compare a fresh run with the retained baseline. To remeasure
both variants instead, extract the benchmark-source snapshot into a scratch
directory. It contains source and input data, not binaries, a toolchain, or the
full historical documentation/test repository. Install Cargo on `PATH` before
building that standalone snapshot.

```sh
mkdir -p tmp/round3
tar -xzf docs/benchmarks/2026-10-20-round3/before_source.tar.gz -C tmp/round3
(cd tmp/round3/before_source && sh native/build_all.sh)

# Alternating native kernels; current wrapper and identical lambda/radii.
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    python3 native/benchmark_variants.py \
    --before tmp/round3/before_source/native/build --samples 25 \
    > output/paired_native_variants.csv

# Alternating Julia implementations; separate file, no common rows replaced.
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    julia --project=. native/benchmark_julia_variants.jl \
    --baseline-src tmp/round3/before_source/src --samples 25 \
    --output output/julia_variants_check.csv
```

The frozen `native/run_comparison.sh` reproduces its original 580-row workload
when run inside the extracted directory. To reproduce its missing Julia batch
operation, run the current `native/benchmark_julia.jl` with the extracted
project as `--project` and pass `15 --julia-only`. It automatically uses the
scalar materialization fallback when `radial!` is unavailable.

`JH_JULIA_BIN`, `JH_PYTHON_BIN` and `JULIA_DEPOT_PATH` select local runtimes
without embedding machine-specific paths in the source. Run timing jobs
serially; compilation, reference calculations and concurrent benchmarks can
distort measurements on this scale.
