# Validation record

Run date: 2026-10-20. Environment: macOS arm64, Julia 1.11.9. Dependency versions
are pinned in each environment's `Manifest.toml`. This record distinguishes
equation residuals, global comparison errors and computational cost; these
measure different properties.

The [2026-10-22 two-bank repair](lateral_repair.md) addresses the failures found
by the preceding [imaginary-frequency diagnosis](imaginary_frequencies_and_branch_cuts.md).
It covers lateral limits on both sides of the imaginary axis. Exact-axis
points remain outside that guarantee. Historical real-frequency timings below
are not timings of this more expensive guarded path.

## Automated tests

`julia --project=. test/runtests.jl`: **689 passed** on 2026-10-22, including
the original 661 tests and 28 new two-bank/extreme-frequency regressions.

| Test group | Passed |
|---|---:|
| Inputs and polynomial algebra | 7 |
| Phase guard precision, inference, allocation budgets and interval indexing | 32 |
| Mandatory CR checks, segment joins and complex-path independence | 20 |
| Angular spectral method, normalization and derivatives | 71 |
| Four local boundary solutions and the original radial ODE | 61 |
| Physical infinity phase and derivative-weighted query tail bounds | 96 |
| Regression against published GSN values | 4 |
| Global solutions, matching-point variation and higher derivatives | 159 |
| Low-frequency hypergeometric branch and high-precision comparisons | 136 |
| High-frequency WKB, scalar probe equivalence, Taylor comparisons and turning points | 33 |
| Preallocated paired queries, scalar identity, shape/aliasing and invalid inputs | 35 |
| BigFloat and boundary-amplitude normalization | 5 |
| Green-function derivative jump and QNM root finding | 2 |
| Two-bank boundary reliability, cut limits and output precision | 18 |
| Extreme lateral frequencies, coefficients, Wronskian and Green function | 10 |

The supplementary bank sweep passes 3024 physical components for 168 regular
modes and 96 components for eight `abs(imag(omega))=100` modes. Sixteen
extreme-radius branch queries correctly report Float64 range/precision errors.
Amplitude/connection sweeps pass 1680 regular and 80 extreme components. The
9072 native comparisons pass against the guarded Julia reference; scalar and
batch values agree bit for bit. See the [repair report](lateral_repair.md) for
the independent horizon reference, angular-tail tests and exact input grid.

CR counterexamples include `conj(z)`, `abs2(z)` and incorrect analytic
derivatives. Complex-path tests compare direct continuation to an endpoint
with paths through different complex intermediate points. Every accepted
continuation segment and boundary seed undergoes independent real- and
imaginary-direction finite differences. A failed CR check triggers a smaller
step, Taylor fallback, a new boundary starting point or an explicit exception.

## Parameter sweep

`examples/validation_grid.jl` evaluates $`s=-2,l=m=2`$,
$`a\in\{0,0.7,0.99,0.9999\}`$ and
$`\omega\in\{10^{-4},0.01,0.3,1,10,100,0.4-0.08i\}`$.
Each combination uses 40 logarithmically spaced radial points from
$`\max(2,1.01r_+)`$ to 200, producing **1120 rows** in
`output/validation_grid.csv`.

| Spin $`a`$ | Maximum relative radial residual | Maximum Wronskian deviation when the condition number is below $`10^4`$ |
|---|---:|---:|
| 0 | $`1.04\times10^{-13}`$ | $`4.40\times10^{-11}`$ |
| 0.7 | $`6.91\times10^{-14}`$ | $`7.07\times10^{-11}`$ |
| 0.99 | $`1.05\times10^{-13}`$ | $`3.70\times10^{-12}`$ |
| 0.9999 | $`7.57\times10^{-10}`$ | $`7.03\times10^{-9}`$ |

The largest radial residual occurs for `Rup` at
$`a=0.9999,\omega=0.4-0.08i,r\simeq3.60944`$. This error is retained in the sweep.
All raw Wronskian values and cancellation condition numbers are kept in the
CSV. The double-precision Wronskian deviation is required to remain below
$`2\times10^{-8}`$ only when the condition number is below $`10^4`$.
Larger condition numbers mean that the subtraction-based diagnostic may not be
resolvable in Float64, so its deviation cannot be interpreted directly as a
solution error.

The default Float64 CR base tolerance is about $`1.50\times10^{-10}`$, and the
largest measured CR residual is $`2.091\times10^{-10}`$. Acceptance also includes
an explicit finite-difference roundoff bound. The largest
`max_acceptance_ratio` is **0.9524**, and every value is at most 1. The same
acceptance rule is applied during construction and testing; the thresholds
were not relaxed after the measurements.

![Radial residuals and Wronskian deviations](assets/validation.png)

## Comparison with high-precision solutions

`examples/precision_comparison.jl` recomputes Float64 and 192-bit BigFloat modes
from identical binary input parameters. The BigFloat calculations use
`angular_tol=1e-38`, `tol=1e-30` and `order=72`, with 256-bit special-function
evaluation at low frequencies. The comparison measures solution values as well
as ODE residuals. The high-precision reference disables WKB and uses pure Taylor
continuation, providing an independent check of the hybrid solver's
high-frequency branch. Use `--low-only` to reproduce just the low-frequency
stability regression.

The full comparison covers 3 spins, 3 frequencies and 3 radial points, for
**27 rows**. The largest Float64 difference is $`1.26\times10^{-8}`$ for `Rin`
at $`a=0.9999,\omega=100,r=200`$. The largest `Rup` difference is
$`2.05\times10^{-9}`$. Scattering coefficients and linear combinations in the
high-frequency far region can amplify roundoff; use BigFloat directly when
higher global accuracy is required. The largest ODE residual of the
high-precision reference is about $`1.37\times10^{-31}`$, and its largest
Wronskian deviation is about $`2.83\times10^{-30}`$.

The final low-frequency comparison at $`\omega=10^{-4}`$ is shown below, with
each error maximized over $`r=2,10,200`$:

| Spin $`a`$ | `Rin` relative difference | `Rup` relative difference |
|---|---:|---:|
| 0.7 | $`2.04\times10^{-14}`$ | $`3.99\times10^{-12}`$ |
| 0.99 | $`9.46\times10^{-14}`$ | $`1.78\times10^{-12}`$ |
| 0.9999 | $`3.70\times10^{-12}`$ | $`2.26\times10^{-11}`$ |

During development, this comparison exposed instability when propagating the
low-frequency recessive branch outward. The final implementation initializes
the basis solutions at infinity in the wave zone and continues them inward.
The extreme low-frequency cases above are included in automated regression
tests.

For the complex frequency $`\omega=0.4-0.08i`$, the Float64 `Rup` solution in the
near region can differ from the high-precision result by as much as
$`2.05\times10^{-9}`$. The implementation therefore does not promise machine
precision throughout the parameter domain. The separate
`examples/high_precision.jl` example uses $`a=0.99,\omega=0.4-0.08i`$ and a
stricter `tol=1e-32`, printing residuals, Wronskian deviations and condition
numbers together. Its outgoing-solution residuals at $`r=2,20,200`$ are about
$`3.42\times10^{-49},1.91\times10^{-44},3.78\times10^{-58}`$, respectively.
At $`r=200`$, the Wronskian cancellation condition number reaches
$`3.16\times10^{22}`$, yet the 192-bit calculation still gives a Wronskian
deviation of about $`4.21\times10^{-36}`$.

## Independent external comparison

The optional `validation/` environment numerically integrates the linear
equations using `GeneralizedSasakiNakamura.jl` 0.9.0, providing an independent
comparison with this package's boundary series and analytic continuation.
The test modes are $`(a,\omega)=(0,0.3),(0.7,0.5),(0.99,1)`$, each evaluated at
$`r=3,5,10,30`$. Both solutions are converted to unit-transmission normalization.
GSN also has integration errors and errors associated with finite boundaries.

| Quantity | Maximum relative difference |
|---|---:|
| `Rin` | $`4.23\times10^{-10}`$ |
| `Rup` | $`2.04\times10^{-10}`$ |
| $`B^{inc}`$ | $`3.29\times10^{-10}`$ |
| $`B^{ref}`$ | $`4.29\times10^{-10}`$ |

Raw values from the initial external comparison are saved in
`output/gsn_comparison.csv`. Automated tests also use fixed eigenvalues,
amplitudes and function values from published GSN examples, without requiring
the larger optional environment. The comparison script asserts that all
function values and amplitudes are finite and that differences meet the
thresholds. It explicitly selects the linear-equation method to avoid Riccati
integration failures for some parameters and automatic-mode cache compatibility
issues encountered with the optional library on this machine. Its first JIT
compilation may take several minutes.

## Performance and applicability

`examples/benchmark.jl` excludes JIT warmup and reports the median of 10 runs by
default, recording initialization separately from evaluation of both solutions
and their first and second derivatives at 1000 points. It produces
`output/benchmark.csv` and the corresponding plots. Low-frequency Arb special
functions, mandatory CR checks and guard precision for high-frequency phases
all have real costs. These measurements describe this Julia implementation;
they do not replace the paper's Rust timings or verify every performance
advantage over other software reported in the paper.

Historical wall-clock times after the **first** optimization round on this machine at
$`a=0.7`$ are listed below. Timing was performed separately after numerical
validation, and is not a comparison with the paper's Rust implementation on
the same hardware.

| $`\omega`$ | Initialization | Both solutions and first/second derivatives at 1000 points |
|---|---:|---:|
| $`10^{-4}`$ | 0.278 s | 0.547 ms |
| 0.01 | 1.033 ms | 0.477 ms |
| 1 | 0.711 ms | 0.539 ms |
| 10 | 1.700 ms | 1.811 ms |
| 100 | 10.054 ms | 2.555 ms |

The timing script consumes all six return values to prevent the compiler from
eliminating unused derivative calculations. See [performance.md](performance.md)
for the comparison before and after optimization and the remaining performance
gap.

![Measured timings](assets/benchmark.png)

The supported domain is the exterior of a nonextremal Kerr black hole at
nonzero, nonsynchronous frequencies. Exact resonances and exceptional boundary
cases raise explicit errors. Test coverage spans a finite set of parameters.
Applications at higher frequencies, larger mode indices, higher derivative
orders, frequencies with larger imaginary parts or spins closer to extremality
should be checked with increased precision, different matching points and
independent algorithms. Passing local CR checks does not prove global
single-valuedness or correct boundary conditions.

The third optimization round and native implementations supersede the timing
table above; see [cross-language performance](cross_language_performance.md).
Numerical validation was rerun: 661 Julia tests, the 1120-point sweep, and all
27 high-precision comparisons pass. Native integration adds 920 Julia-interface
checks, 42 negative/complex-low-frequency checks and 58 cross-interface identity
checks, plus Python validation of
27 modes × 5 radii per backend, angular eigenvalues, higher derivatives,
Green jump, QNM and error paths. Python and Julia callers return bitwise-identical
arrays from each native binary for identical inputs. Ill-conditioned reflected
amplitudes are reported separately; reliable relative precision is not claimed.

The third round additionally compared frozen and optimized native kernels at
27,000 points per backend with bitwise-identical six-component states. Julia
matches its frozen source at 27 modes ×5 radii, including patch and CR counts.
The selected banded angular solves agree with the previous dense algorithms
to normalized differences of 1.64e-13 (C++) and 1.01e-13 (Rust) in the stress
cases. Native failures fall back to the original dense solve. C++ guarded
phases also pass independent 384-bit checks; complete-phase relative error is
at most 3.52e-15 in those cases. The new batch, index and phase tests retain
independent derivative and CR checks. See the
[retained round-three data](benchmarks/2026-10-20-round3/README.md).

The root README lists all run commands. Every numerical validation script can
be rerun independently.
