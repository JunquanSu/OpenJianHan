# OpenJianHan

Independent Julia, C++ and Rust implementations of the Jiang–Han method for
solving the homogeneous Teukolsky equation, with Python and Julia bindings for
the native libraries. Based on
[Jiang & Han, arXiv:2507.15363v1](https://arxiv.org/abs/2507.15363).
The solver uses $`G=c=M=1`$ and covers the Kerr exterior $`r>r_+`$.

## Measured performance

**All three implementations evaluate 1000 points in under 1 ms across the
20 measured real-frequency cases using their batch APIs.** Each point includes
both solutions and their first and second radial derivatives: six complex
outputs, all consumed. The third optimization round reduces repeated WKB work,
phase costs and angular eigensolver work while retaining mandatory independent
Cauchy–Riemann checks and the original accuracy thresholds.

Measured on **Apple M4 Pro, macOS arm64, 2026-10-20**, with one thread, Float64,
warmup followed by the median of 15 runs, and no fast-math. The sweep fixes
$`s=-2,\ell=m=2`$ and uses four spins and five real frequencies. Complex
frequencies have supplemental timing checks; negative frequencies are
covered separately by numerical tests.

![Initialization, evaluation and calling-interface comparison](docs/assets/language_comparison.png)

The first two timing columns below fix $`a=0.7,\omega M=1`$; all times are in
**ms**. Radial initialization receives a precomputed angular separation
constant. The upper-left plot includes the angular solve.

| Implementation | Radial initialization | Batch query at 1000 points | Query range across 20 modes |
|---|---:|---:|---:|
| Julia | 0.1551 | 0.1700 | 0.128–0.673 |
| C++ | 0.0939 | 0.1804 | 0.174–0.652 |
| Rust | 0.0777 | 0.1780 | 0.175–0.530 |

Julia uses its preallocated `radial!` API; C++ and Rust use batch C ABI calls
through the same native driver. Scalar APIs remain available and measured.
At $`a=0.7,\omega M=100`$, full initialization changes from **5.482 to 3.934 ms
in Julia, 9.484 to 3.155 ms in C++, and 2.962 to 2.009 ms in Rust**. Individual
cases vary; observed min–max bars and all before/after rows are retained.

Python scalar calls still pay interpreter and ctypes costs. At
$`a=0.7,\omega M=1`$, batching reduces 1000-point Python time from about
**1.18–1.20 ms to 0.177–0.182 ms**. Python and Julia wrappers return
bitwise-identical arrays from the same native library for all tested inputs.

Paper timings in gray use different hardware and are reference values.
Initialization still does not consistently reach the paper's reported tens
of microseconds. Complex-ray cache misses can require fresh validated
continuation and are substantially slower than the real-frequency plot.

The later [imaginary-axis bank repair](docs/lateral_repair.md) adds guarded
complex-frequency accuracy and cost figures. Its independent precision checks
have a different workload and cost from this real-frequency comparison.

[Full comparison, speedup figure and validation](docs/cross_language_performance.md) ·
[Raw data, frozen baseline and environment](docs/benchmarks/2026-10-20-round3/README.md) ·
[Vector figure](docs/assets/language_comparison.svg) ·
[Native build and API guide](docs/native_interfaces.md) ·
[Reading and debugging the code](docs/development.md)

## Quick start

Requires Julia 1.10 or later. The first installation downloads the mathematical
library dependencies.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. examples/basic.jl
```

```julia
using JiangHan

sol = solve_radial(-2, 2, 2, 0.7, 0.5)  # s,l,m,a,omega
R, dR, ddR = radial(sol, :in, 10.; normalization=:unit)
Rup = radial(sol, :up, 10.; normalization=:unit)
amp = amplitudes(sol; normalization=:unit)
derivs = radial_derivatives(sol, :in, 10., 8)
cr = analyticity_report(sol)

# Reuse storage when both solutions are needed at many radii.
radii = collect(range(3., 30.; length=1000))
states = Matrix{ComplexF64}(undef, 6, length(radii))
radial!(states, sol, radii; normalization=:unit)

angular = angular_mode(-2, 2, 2, 0.7*0.5) # The final argument is c=a*omega
S = angular(0.3)                         # The argument is x=cos(theta)
Sd = angular_derivatives(angular, 0.3, 4) # Derivatives with respect to x, not theta
```

`radial` returns the function value and its first and second **derivatives with
respect to r**. The second derivative is obtained by directly differentiating
the local expression, enabling an independent equation-residual check. Higher
derivatives use a seven-term recurrence derived from the polynomial form of the
equation. With `normalization=:paper` (the default), the leading coefficient of
the local $`P`$ series is 1. With `:unit`, `Rin` has `Btrans=1` and `Rup` has
`Ctrans=1`. All six amplitudes are available through `amplitudes`.

`radial!` fills rows `(Rin, Rin′, Rin″, Rup, Rup′, Rup″)` in a preallocated
`6 × length(radii)` matrix and returns that matrix. Radii can be unsorted.
Allocate the matrix independently of the radii and the solution's internal
coefficient arrays; an evaluation error can leave earlier columns written.
Both scalar and batch paths retain independent second
derivatives and the original continuation acceptance checks.

## Coverage of the paper

| Paper section | Implementation and interface |
|---|---|
| II A: near-horizon Frobenius expansion | `horizon_series`, with ingoing and outgoing branches |
| II B: asymptotic expansion at infinity | `infinity_series`, optimal truncation and remainder-residual checks |
| II C: analytic continuation at ordinary points | `ordinary_series`, adaptive step sizes and local caches |
| II D: global matching and asymptotic amplitudes | `solve_radial`, `connection_coefficients`, `amplitudes` |
| III: high-frequency expansion at ordinary points | `wkb_local`, arbitrary-order recurrence with Taylor fallback when acceptance checks fail |
| III: high-frequency horizon expansion | `wkb_horizon`, accepted after an independent comparison with Frobenius |
| IV: residuals, Wronskians and timings | `radial_residual`, `wronskian_deviation`, example scripts |
| A: angular spectral expansion | `angular_mode`, `spherical`, `spheroidal`, normalized Jacobi basis |
| B: low-frequency confluent hypergeometric expansion | `mst_coefficients`, `low_frequency_series`, minimal solutions in both directions and Tricomi U |
| C: higher derivatives | `radial_derivatives`, `angular_derivatives`, fixed-bandwidth recurrences |
| D: independent check of the expansion at infinity | Performed internally by `infinity_series` |
| E: Wronskian transformations | Tested Jacobian conversion between physical r derivatives and x derivatives |
| F: turning points | `turning_points`, roots of the quartic potential polynomial at the current frequency |
| Applications discussed in the conclusion | `green_function`, `boundary_determinant`, `find_mode` |
| Additional analyticity acceptance requirement | Mandatory `cauchy_riemann_check`, recorded in `analyticity_report` |

This package implements the paper's homogeneous-equation algorithms and their
application interfaces. Complete EMRI orbital evolution, source construction and
detector response are mentioned in the introduction but are outside the
algorithms presented in the paper. Full external MST/Sasaki–Nakamura
implementations serve as comparison methods; the MST recurrence required for
the low-frequency branch is implemented within this package.

## Cauchy–Riemann conditions

Every boundary seed and every accepted Taylor/WKB segment must pass the
following checks in a complex neighborhood:

```math
u_x-v_y=0,\qquad u_y+v_x=0,\qquad
\partial_{\bar z}f=\tfrac12(f_x+i f_y)=0.
```

The checks use independent five-point finite differences along the real and
imaginary directions, followed by Richardson extrapolation with two step sizes.
They also compare against the analytic derivative. Multiplying that derivative
by $`i`$ does not replace sampling in the imaginary direction. Checkpoints for
continuation segments include complex offsets away from the actual path.
Tests also check segment joins and compare continuation to the same endpoint
along two complex paths.

```julia
analyticity_report(sol)   # Check count, maximum CR residual and tolerance
cauchy_riemann_check(exp, -0.7+0.2im;
                    radius=0.2, derivative=exp(-0.7+0.2im))
cauchy_riemann_check(conj, -0.7+0.2im; radius=0.2) # passed=false
```

Local numerical CR checks are necessary acceptance conditions, but do not prove
analyticity throughout the complex plane. Step sizes must also respect
singularities, turning points and logarithmic branch cuts. The default CR
tolerance depends on the working floating-point precision and can be tightened
with `solve_radial(...; cr_tol=...)`. There is no option to disable these checks.

## Frequency, precision and error

`omega` may be real or complex; both positive and negative real frequencies are
tested. Real Float64 modes now use the validated asymptotic initializer by
default, including at low frequencies. BigFloat and complex modes select the
hypergeometric expansion when `abs(omega)<0.01`. Specify
`infinity=:hypergeometric` or `:asymptotic` to compare
the two approaches. The low-frequency minimal-solution root-finding interface
is restricted to `abs(omega)<=0.1`. Set `high_frequency=false` to check
high-frequency results independently using ordinary Taylor continuation.

The [imaginary-axis bank repair](docs/lateral_repair.md) protects
`omega=±epsilon+i*gamma` using independent precision/truncation comparisons and
stable continuation directions, retaining mandatory CR checks. The recorded
two-bank grid covers `abs(gamma)=1e-4` through `100`; both the angular sheet
exchange and radial negative-imaginary cut remain observable. Tiny angular
tails also receive guarded evaluation. Exact-axis points are outside this
guarantee. Results exceeding Float64 range or failing the componentwise
precision check raise an error; finite Green functions can still be returned
using wide internal arithmetic. This protected path costs substantially more
than the real-frequency timings above.

Both `Float64` and `BigFloat` are supported. `tol` controls local numerical
acceptance and does not guarantee a global relative error. In the recorded
192-bit comparison, the largest Float64 function-value difference was about
$`1.3\times10^{-8}`$, at $`a=0.9999,\omega=100,r=200`$; see the validation
record for the full parameters and results. In the far region or at complex
frequencies, the Wronskian may involve subtracting two very large numbers.
Inspect `wronskian_condition(sol,r)` as well: `eps(T)*condition` estimates the
roundoff scale of that subtraction.

```julia
setprecision(192) do
    p = TeukolskyMode(-2,2,2,big"0.99",big"0.4"-big"0.08"*im;
                     angular_tol=big"1e-38")
    q = solve_radial(p; tol=big"1e-32", order=72, low_frequency_bits=256)
    println(wronskian_deviation(q,big"200"))
end
```

For high-precision angular eigenvalues, construct the mode with high-precision
inputs and an appropriate `angular_tol`, as above. Converting a `lambda` that
has already been rounded to Float64 into BigFloat cannot recover lost digits.

The solver explicitly excludes cases outside the paper's assumptions:
`omega=0`, `abs(a)=1`, the synchronous frequency $`\omega=ma/(2r_+)`$, and exact
Frobenius resonances that introduce logarithmic terms. These cases raise
exceptions. Extreme parameters also raise `ConvergenceError` when truncation,
step-size or CR acceptance requirements cannot be met.

The low-frequency basis solutions at infinity are continued inward from the
wave zone to avoid amplifying roundoff contamination when propagating the
recessive branch outward. Every boundary seed must pass the CR checks; a
failure triggers a new starting point and another check.

## Validation, reproducibility and plotting

```sh
julia --project=. test/runtests.jl
julia --project=. examples/validation_grid.jl
julia --project=. examples/benchmark.jl
julia --project=. examples/high_precision.jl
julia --project=. examples/precision_comparison.jl

# Optional plotting environment; keeps plotting dependencies separate from the solver
julia --project=examples/plotting -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/plotting examples/plotting/plot_validation.jl

# Optional environment for an independent numerical comparison with GSN
julia --project=validation -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=validation validation/compare_gsn.jl
```

Results are written to `output/`. The parameter sweep covers 4 black-hole spins,
7 real/complex frequencies and 40 radial points. Timings distinguish
initialization from evaluation of both solutions and their first and second
derivatives at 1000 points. The separate `examples/benchmark.jl` script consumes
all six outputs, excludes JIT compilation, reports the median of 10 runs, and
records memory allocations. The current cross-language driver uses 15 runs
and writes `output/language_comparison.csv`.
The implementation includes mandatory CR checks, additional stability caches
and an optional high-precision special-function initializer. The paper's Rust
performance figures therefore do not directly describe this package; measured
results are recorded in `output/benchmark.csv`.

See [numerical conventions](docs/numerical_conventions.md) for conventions,
derivations and formula corrections, [validation](docs/validation.md) for the
recorded results, and [performance](docs/cross_language_performance.md) for timings before and
after optimization and the remaining gap relative to the paper.

## C++, Rust and Python/Julia interfaces

Independent native implementations with Float64 interfaces are available in `native/cpp` and
`native/rust`, with scalar and batch interfaces in `bindings/python` and
`bindings/julia`. Both libraries perform their own angular eigenvalue and radial
calculations and enforce CR checks. Julia retains arbitrary precision,
MST/Tricomi U and the full angular-function research APIs.

```sh
sh native/build_all.sh
python3 native/test_python.py
julia --project=. native/test_julia.jl
sh native/run_comparison.sh
```

See [native API and examples](docs/native_interfaces.md) and the
[measured cross-language comparison](docs/cross_language_performance.md).
The comparison separates radial initialization, full initialization including
angular work, scalar calls, and batch calls. Python and Julia calls to the same
native binary are additionally checked for bitwise output equality.

## Development and debugging

The [developer guide](docs/development.md) maps the source modules to numerical
stages, explains state/coordinate conventions, and lists debugging entry points
and validation commands. Start with `julia --project=. examples/debug_mode.jl`
to inspect one mode before running a sweep. Formatting setup and repeatable
checks are documented in [dev/README.md](dev/README.md).
