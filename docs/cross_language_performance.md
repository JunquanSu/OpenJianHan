# Second optimization round: C++, Rust and calling-interface comparison

Recorded on 2026-10-20 on an Apple M4 Pro running macOS arm64. **Complete
1000-point evaluations reach the timing range reported in the paper's Figure 4;
initialization has not consistently reached the tens of microseconds in Table I.**
All Cauchy–Riemann checks and the original acceptance thresholds remain enabled.
The native versions are independent Float64 numerical kernels. Both Python and
Julia interfaces have been compiled, executed and validated.

## Results and measurement protocol

The common parameters are $`s=-2,l=m=2`$,
$`a\in\{0,0.7,0.99,0.9999\}`$ and
$`\omega\in\{10^{-4},0.01,1,10,100\}`$.
Each solution is evaluated at 1000 equally spaced radii in $`[2r_+,20r_+]`$,
returning

```math
(R^{in},\partial_rR^{in},\partial_r^2R^{in},
  R^{up},\partial_rR^{up},\partial_r^2R^{up}).
```

All six complex outputs are consumed. Second derivatives are computed
independently rather than reconstructed from the ODE. After warmup, each case
is measured serially 10 times; the median, minimum and maximum are retained.
Every initialization constructs a fresh solution. Previously constructed modes
are not counted as new initializations, and CR checks stay enabled.

Radial initialization receives the same precomputed $`\lambda`$ and includes
four local bases, continuation, matching, caches and CR checks. Full
initialization also solves the angular eigenvalue problem. This separates
angular-algorithm workload from the radial implementation comparison.
The following results use $`a=0.7`$; all times are in **ms**.

| $`\omega`$ | Julia radial init | C++ radial init | Rust radial init | Julia 1000 points | C++ batch 1000 points | Rust batch 1000 points |
|---:|---:|---:|---:|---:|---:|---:|
| $`10^{-4}`$ | 0.396 | 0.238 | 0.291 | 0.258 | 0.185 | 0.237 |
| 0.01 | 0.266 | 0.164 | 0.196 | 0.256 | 0.182 | 0.242 |
| 1 | 0.158 | 0.103 | 0.113 | 0.239 | 0.210 | 0.210 |
| 10 | 1.386 | 1.119 | 0.701 | 0.606 | 0.618 | 0.471 |
| 100 | 4.522 | 3.837 | 1.690 | 0.579 | 0.887 | 0.553 |

Full initialization, including the angular solve:

| $`\omega`$ | Julia | C++ | Rust |
|---:|---:|---:|---:|
| $`10^{-4}`$ | 0.430 | 0.343 | 0.321 |
| 0.01 | 0.288 | 0.184 | 0.207 |
| 1 | 0.276 | 0.130 | 0.264 |
| 10 | 1.446 | 1.206 | 0.789 |
| 100 | 5.849 | 9.514 | 2.907 |

Angular work, error-driven step selection and system scheduling all affect
these short measurements. Full-initialization timings for the same backend
also vary between calling groups. Differences of a few percent do not establish
a consistent language advantage. Across all 20 parameter combinations,
1000-point evaluation ranges are **0.236–0.736 ms** for Julia,
**0.178–0.989 ms** for C++ batch calls and **0.210–0.632 ms** for Rust batch calls.
The native C++/Rust measurements use a common C++ driver calling each library's
C ABI, including function calls, output writes and checksum costs. Each language
also has its own standalone benchmark program.

![Initialization, complete evaluation and interface overhead](assets/language_comparison.png)

The upper panels fix $`a=0.7`$; the lower panel also fixes $`\omega=1`$.
Gray lines show reference timings from the paper on different hardware.
The left panel includes angular initialization; identical workload accounting
in the authors' implementation has not been confirmed.

## Julia improvements over the previous round

The same `examples/benchmark.jl` script was run on the same machine and
parameters, reporting medians of 10 runs. Full initialization includes angular
work. Historical results are retained in `output/benchmark.csv`; this round's
results are in `output/benchmark_v2.csv`. Both are archived in the
[benchmark snapshot](benchmarks/2026-10-20/README.md).

| $`\omega`$ | Full initialization: previous → current | 1000-point evaluation: previous → current | Evaluation speedup |
|---:|---:|---:|---:|
| $`10^{-4}`$ | 278.192 → 0.406 ms | 0.547 → 0.240 ms | 2.28× |
| 0.01 | 1.033 → 0.278 ms | 0.477 → 0.250 ms | 1.91× |
| 1 | 0.711 → 0.268 ms | 0.539 → 0.225 ms | 2.40× |
| 10 | 1.700 → 1.503 ms | 1.811 → 0.561 ms | 3.23× |
| 100 | 10.054 → 5.962 ms | 2.555 → 0.561 ms | 4.55× |

Low-frequency full initialization improves by about **686×**, with allocations
falling from about 156.3 MB to 306 KB. Queries still incur only the timing
script's fixed 32 B return allocation. This table was measured separately from
the common-driver comparison above, with a different checksum loop. Both sets
of results are retained separately; the fastest columns from different runs
are not combined into a single benchmark.

## Effect of the calling interface

For the same native library, binary inputs and normalization, **Python and Julia
return bitwise-identical arrays for all 135 tested points**. Scalar and batch
results within each wrapper also match exactly. Independently implemented
solvers use different complex arithmetic, guard-precision algorithms and
compilers, so they are compared numerically rather than required to match bit
for bit.

The following timings fix $`a=0.7,\omega=1`$, in ms per 1000 points:

| Calling interface | C++ backend | Rust backend |
|---|---:|---:|
| Native process, scalar C ABI | 0.207 | 0.203 |
| Rust direct public API, without C ABI | — | 0.203 |
| Native process, batch C ABI | 0.210 | 0.210 |
| Python, scalar public API | 1.781 | 1.610 |
| Python, scalar ctypes with reused raw buffers | 0.971 | 0.968 |
| Python, preallocated batch API | 0.269 | 0.210 |
| Julia, scalar `ccall` | 0.211 | 0.260 |
| Julia, preallocated batch `ccall` | 0.205 | 0.205 |

Python scalar calls include tuple construction, ctypes and interpreter-loop
costs. A batch API replaces 1000 language-boundary crossings with one and
substantially reduces that overhead. Julia scalar `ccall` already approaches
native performance; its batch API primarily standardizes output storage.
Calling-interface costs and compiled numerical-kernel costs are distinct.

A separate Rust direct-API run measured 0.233, 0.221, 0.203, 0.470 and 0.558 ms
at the five frequencies, close to the C ABI results. These measurements are
retained in `output/comparison_rust_direct.csv` and the archived snapshot,
separately from the main 580-row dataset.

The results do not establish that Rust is always faster than Julia or C++.
For example, Rust initialization is faster at high frequencies on this machine,
while Julia queries at $`\omega=100`$ are faster than the current C++ queries.
Work organization, guarded phase algorithms, angular linear algebra, compiler
optimization and allocation patterns all contribute to the differences.

## Mathematical and algorithmic requirements

The conventions are $`G=c=M=1`$, $`r_\pm=1\pm\kappa`$,
$`\kappa=\sqrt{(1-a)(1+a)}`$, $`x=(r_+-r)/(2\kappa)`$,
$`\epsilon=2\omega`$ and $`\tau=(\epsilon-ma)/\kappa`$.
The physical solutions satisfy

```math
\Delta R''+2(s+1)(r-1)R'-V R=0,\qquad
\Delta=(r-r_+)(r-r_-),
```

```math
K=(r^2+a^2)\omega-ma,\qquad
V=\lambda-4is\omega r-\frac{K^2-2is(r-1)K}{\Delta}.
```

All three implementations use the same normalization and validated formula
corrections; see [numerical conventions](numerical_conventions.md).

The transformation

```math
R=e^{i\epsilon\kappa x}
(-x)^{-s-i(\epsilon+\tau)/2}(1-x)^{i(\epsilon-\tau)/2}P
```

puts the radial equation in the form $`x(1-x)P''+B(x)P'+C(x)P=0`$, with
quadratic $`B`$ and linear $`C`$. Ordinary-point recurrences use these few
coefficients directly without constructing generic polynomial arrays at each
step. The horizon uses Frobenius expansions, while the far boundary uses
optimally truncated inverse-power series with residual checks. High-frequency
regions attempt WKB and fall back to Taylor when required. Four local bases
are matched in the intermediate region, and physical solutions are cached
separately to avoid loss of significant digits in ill-conditioned combinations.

```mermaid
flowchart LR
    A[Mode parameters] --> B[Angular spectral solve for lambda]
    B --> C[Four boundary series]
    C --> D[Independent CR and derivative checks]
    D --> E[Taylor / WKB continuation]
    E --> F[Truncation, ODE residual and CR acceptance]
    F --> G[Matching coefficients and physical-solution caches]
    G --> H[Native scalar or batch evaluation]
    H --> I[Python ctypes / Julia ccall]
```

CR checks evaluate independent real- and imaginary-direction samples.
For derivative estimates $`D_x,D_y`$, the combination $`D_x+iD_y`$ must be
close to zero and both estimates must agree with the analytic complex derivative:

```math
\max\{|D_x+iD_y|,\ |D_x-f'|,\ |D_y-if'|\}
\leq t_{\rm CR}\max(|D_x|,|D_y|,|f'|)
 +64\epsilon_{\rm mach}\max|f|/h .
```

The checks use five-point differences with $`h,h/2`$ Richardson extrapolation.
The Float64 base threshold is about $`1.50\times10^{-10}`$, and displacements
are quantized to coordinate spacings. Imaginary-direction sampling is never
replaced by $`if'`$. CR is a necessary local numerical check, not a proof of
global analyticity.

The second-round speedups come from the following changes:

1. Real Float64 low-frequency modes default to inverse-power seeds at the far
   boundary followed by inward continuation, avoiding extensive Arb calls during
   construction. Hypergeometric initialization remains explicitly selectable and
   remains the default for complex low-frequency and BigFloat modes.
2. Boxing is removed from CR step-size and Taylor-tail closures while preserving
   arithmetic, samples and thresholds. Regression tests check CR inference and
   allocations.
3. Angular matrices are formed directly in pentadiagonal form, and ordinary-point
   recurrences use specialized formulas.
4. Infinity queries combine the $`P\to R`$ phases algebraically before evaluation,
   avoiding two large-phase computations. Inverse-power polynomials are truncated
   according to radius with tail bounds for the value and first two derivatives.
   Boundary construction and CR checks retain the full series. Tail control is
   not a global relative-error guarantee.
5. Real-axis Horner evaluation, binary cache searches and shared WKB calculations
   reduce query work. Native kernels evaluate 12 independent CR polynomial
   samples together to enable vectorization. Large phases retain double-double
   guard precision, and Rust logarithms also use table reduction.

## Validation and limitations

| Check | Result |
|---|---|
| Julia `Pkg.test()` | 615 passed |
| Julia parameter sweep | 1120 points passed; maximum radial residual $`7.56\times10^{-10}`$ |
| Julia vs. 192-bit reference | 27 points passed; maximum Rin difference $`1.25\times10^{-8}`$; Rup difference $`2.05\times10^{-9}`$ |
| Native numerical comparison | 27 modes × 5 radii per backend; all states finite |
| C++ vs. six frozen Julia outputs | Maximum relative difference $`2.78\times10^{-8}`$ |
| Rust vs. six frozen Julia outputs | Maximum relative difference $`8.29\times10^{-9}`$ |
| C++ / Rust maximum ODE residual | $`5.47\times10^{-10}`$ / $`3.33\times10^{-10}`$ |
| C++ / Rust maximum resolved Wronskian deviation | $`1.01\times10^{-8}`$ / $`1.14\times10^{-8}`$ |
| C++ / Rust maximum CR acceptance ratio | 0.793 / 0.756; both below 1 |
| Julia wrapper / bitwise cross-interfaceCheck | 920 / 58 passed |
| Native negative and complex low frequencies | 42 passed, including $`a=0.9999,\omega=0.002-0.001i`$ |
| Python | Numerical, angular, Green jump, QNM, lifecycle, alignment and error tests passed |
| Native unit tests | C++ CR counterexamples and GSN fixtures passed; 7 Rust tests passed, including high-precision phase references |

The native validation thresholds are $`2\times10^{-7}`$ for relative differences
in the six outputs and $`10^{-8}`$ for independent ODE residuals. These are
acceptance thresholds for the complete test set, not typical errors at every
parameter. Local `tol=1e-13` is not a global accuracy claim. The largest
low-frequency Julia `Rup` difference against the high-precision reference is
about $`2.25\times10^{-11}`$.

Each native version has **22 reflected amplitudes** classified as ill-conditioned
using a matching-condition threshold of $`10^4`$. These pass an empirical
absolute-error compatibility check but have **no reliable relative-accuracy
guarantee**. `native/testdata/amplitudes_big.csv` contains 12 sets of 192-bit
references, including $`a=0.7,\omega=10,100`$; other modes use frozen Float64
references. Reference types and unresolved-reflection counts are recorded in
the CSV. A large relative error in a nearly zero reflected coefficient does
not imply an equally inaccurate radial solution, and a small ODE residual does
not establish accuracy of that coefficient.

The native C ABI does not currently expose BigFloat, explicit MST/Tricomi U,
intermediate expansion objects, angular eigenfunctions or user-defined complex
continuation paths. These remain available in the Julia package. The native
kernels implement the core boundary-value problem, real-radius queries and
complex-frequency solves, using equivalent alternative boundary algorithms.
Zero frequency, extremal Kerr, synchronous frequencies and exact Frobenius
resonances are explicitly rejected. The macOS CI workflow is included; Linux
build branches have not been validated on this machine.

## Comparison with the paper

[Section IV, Figure 4 and Table I](https://arxiv.org/html/2507.15363v1#S4) report
1000-point query times of about 0.2–1 ms on one thread of an Intel Xeon Gold 6342
at 2.80 GHz. The three tabulated cases have initialization times of 32.8, 37.5
and 49.5 μs and mean per-point times of 108, 107 and 136 ns.

All 20 real-frequency query cases on this machine take less than 1 ms, reaching
that timing range. At the lowest frequency, native radial initialization still
takes about 238–291 μs, versus 396 μs for Julia. At $`a=0.7,\omega=1`$, the
six-output mean cost is about 210–239 ns per point, above Table I's 136 ns.
Initialization remains the main performance gap.

The authors' implementation has not been run on this machine. The paper does
not establish identical derivative orders, angular initialization, CR checks
and cache work for this benchmark. These are comparisons of reported timing
scales, not a strict reproduction of the paper's speed or a language speedup
ratio across different hardware.

## Reproduction and retained files

Run commands from the repository root. The recorded environment is Julia
1.11.9, Apple Clang 17.0.0, Rust 1.90.0, Python 3.12.14 and NumPy 2.3.5.
C++ uses `-O3`; Rust uses release optimization, thin LTO and one codegen unit.
Neither uses fast-math. Julia dependencies are pinned in `Manifest.toml`, Rust
has no third-party crates, and native angular routines use system LAPACK/Accelerate.

```sh
sh native/build_all.sh
julia --project=. -e 'using Pkg; Pkg.test()'
python3 native/test_python.py
julia --project=. native/test_julia.jl
julia --project=. examples/validation_grid.jl
julia --project=. examples/precision_comparison.jl
sh native/run_comparison.sh
julia --project=examples/plotting examples/plotting/plot_languages.jl
```

If a launcher cannot be used, set `JH_JULIA_BIN` and `JH_PYTHON_BIN` to the
interpreter executables. `JULIA_DEPOT_PATH` can select a writable Julia depot.
These are optional local environment settings, not fixed paths required by
the source distribution.

`run_comparison.sh` configures single-threaded execution and runs four common
calling groups plus the direct Rust benchmark serially. It generates
`output/comparison_{native_cpp,native_rust,python,julia}.csv`.
The merged `output/language_comparison.csv` contains **580 rows**.
`output/language_comparison_tables.md` contains summary tables, and
`output/benchmark_environment.json` records the environment and source SHA-256
hashes. The figure source is `examples/plotting/plot_languages.jl`, which exports
PNG and SVG. The [published snapshot](benchmarks/2026-10-20/README.md) retains
the measured data, metadata and supporting validation results; the figure is
also available as [SVG](assets/language_comparison.svg).

Frozen references are generated by `native/generate_reference.jl` and
`native/generate_amplitude_reference.jl`. The recorded run used the previously
validated source snapshot at `tmp/optimization_v2_baseline`, ensuring that the
new native implementations were not each other's only reference. Complete
reference CSV files are included with the source, so routine interface tests
do not need to repeat high-precision reference generation.
See the [native interface guide](native_interfaces.md) for commands, memory
layout, lifecycle and concurrency requirements.
