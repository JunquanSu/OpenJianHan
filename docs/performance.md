# First optimization round: historical performance record

This page preserves the first-round baseline. Subsequent optimization rounds,
independent C++/Rust implementations and Python/Julia calling measurements are
recorded in the [latest cross-language report](cross_language_performance.md).
Statements about the "current" implementation below refer to the first round.

Recorded on 2026-10-20, using macOS arm64 and Julia 1.11.9. These optimizations
retain all CR checks, the original local accuracy thresholds and 192-bit guard
precision for the low-frequency branch.

## Before and after on the same machine

The comparison fixes $`s=-2,l=m=2,a=0.7`$, excludes JIT compilation and reports
the median of 10 measurements. Batch evaluation uses 1000 points in
$`[2r_+,20r_+]`$ and consumes all six outputs:
$`R^{in},R^{in}_r,R^{in}_{rr},R^{up},R^{up}_r,R^{up}_{rr}`$.
The same corrected timing script is used for both versions. Initialization
includes the angular eigenvalue, radial series, connection coefficients,
caches and CR acceptance checks.

| $`\omega`$ | Initialization: before → after | 1000-point evaluation: before → after | Evaluation speedup |
|---|---:|---:|---:|
| $`10^{-4}`$ | 1816.70 → 278.19 ms | 0.824 → 0.547 ms | 1.51× |
| 0.01 | 1.029 → 1.033 ms | 0.760 → 0.477 ms | 1.59× |
| 1 | 0.706 → 0.711 ms | 0.984 → 0.539 ms | 1.83× |
| 10 | 2.422 → 1.700 ms | 31.689 → 1.811 ms | 17.50× |
| 100 | 25.625 → 10.054 ms | 48.348 → 2.555 ms | 18.92× |

Low-frequency initialization is about **6.53×** faster. Initialization at
intermediate frequencies is essentially unchanged. In these cases, total
allocations for 1000-point evaluation fall from about 0.86–38.03 MB to a fixed
32 B return overhead. Low-frequency initialization allocations fall from about
690.6 MB to 156.3 MB.

The raw data are in `output/benchmark_before.csv` and `output/benchmark.csv`.
The former contains only the spin used above; the latter also includes
$`a=0,0.99,0.9999`$. The earlier `benchmark_original.csv` did not force all
derivatives to be consumed and is excluded from the speedup calculations in
this table. Wall-clock timings on the same machine still vary with system load
and clock frequency; small percentage differences do not establish a stable
speedup.

## Changes and validation requirements

1. Remove type instability and boxing caused by closure captures across
   branches, and give internal states concrete return types. Additional tests
   check public API inference and allocation budgets.
2. Evaluate large phases at fixed extended precision, retaining the high and
   low parts of the exponent to avoid creating MPFR objects at every point.
   Extreme ranges retain the MPFR fallback. Results are compared with direct
   192-bit evaluation and must pass the original CR checks.
3. Combine WKB correction polynomials during construction and reuse them for
   evaluation. Cached WKB solutions are evaluated directly through $`R=EX`$,
   avoiding two opposing changes of variables.
4. Build an interval index for the real-axis cache while preserving the rule
   that selects the earliest covering segment. Every interval endpoint and its
   neighboring floating-point values are compared with the original linear
   search. Complex paths retain the original search.
5. Share MST coefficients between the two low-frequency branches and precompute
   weights and normalization. The special-function sum is truncated only after
   three consecutive levels are negligible at the guard precision, with
   regression comparisons against the full sum. CR sampling evaluates the
   special functions directly; analytic derivatives are computed separately,
   without replacing imaginary-direction sampling with $`i f'`$.

Validation completed **445 tests, a 1120-point parameter sweep and a 27-point
comparison with a 192-bit reference**. The largest sweep residual is
$`7.57\times10^{-10}`$, and the largest difference between Float64 and the
high-precision reference is about $`1.26\times10^{-8}`$. The original acceptance
thresholds are unchanged; the maximum CR acceptance ratio is 0.9524.

## Comparison with the paper's performance

**Julia can implement these compact numerical kernels, but the current
implementation has not reproduced all of the paper's performance results.**
Implementing the same mathematical method does not automatically reproduce the
same initialization workload, cache layout or special-function costs. Julia's
principles for type stability, preallocation and compilation warmup are
summarized in the
[official performance guide](https://docs.julialang.org/en/v1/manual/performance-tips/).

[Section IV and Table I of the paper](https://arxiv.org/html/2507.15363v1#S4)
report JH initialization times of 32.8, 37.5 and 49.5 μs for three frequency
cases, with single-point times of 108, 107 and 136 ns, using one thread on an
Intel Xeon Gold 6342. Initialization on this machine remains substantially
slower, particularly for the low-frequency Arb special-function branch.
High-frequency batch evaluation has improved considerably but does not yet
reach the 0.2–1 ms range across all parameters reported in the paper's Figure 4.

At ordinary frequencies, current 1000-point batch timings of about 0.5–0.9 ms
are close to that range. A strict reproduction claim would require running the
authors' implementation on the same hardware, clarifying whether timings
include angular eigenvalues, both solution branches, derivative orders,
initialization and checks, and matching the numerical precision and sampling
points. Ratios of timings from different hardware are not used here to infer
a language-level speed difference between Julia and Rust.

Further work should focus on stable recurrences for low-frequency special
functions and on the initialization workload. This requires additional error
control and validation while retaining CR checks and numerical precision.

## Reproducing the measurements

```sh
julia --project=. examples/benchmark.jl
JH_BENCH_SPINS=0.7 JH_BENCH_OUTPUT=benchmark_a07.csv julia --project=. examples/benchmark.jl
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=. examples/validation_grid.jl
julia --project=. examples/precision_comparison.jl
```

The pre-optimization code retained in the original workspace is under
`tmp/performance_baseline/`. It can be measured with
`--project=tmp/performance_baseline` and the same timing script.
