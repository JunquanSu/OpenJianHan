# Third optimization round: numerical kernels and calling interfaces

Recorded on **2026-10-20, Apple M4 Pro, macOS arm64**. With all independent
Cauchy–Riemann (CR) checks enabled, the three batch APIs now evaluate the 20
real-frequency workloads in **0.128–0.673 ms for Julia, 0.174–0.652 ms for C++,
and 0.175–0.530 ms for Rust**, each returning and consuming six complex outputs
at 1000 radii. Initialization remains the larger gap to the paper's timing
scale. This report distinguishes measured gains, timing variability and
numerical accuracy rather than treating one language as universally fastest.

## Workload and comparison method

The common sweep is $`s=-2,l=m=2`$,
$`a\in\{0,0.7,0.99,0.9999\}`$ and
$`\omega\in\{10^{-4},0.01,1,10,100\}`$.
Each solve is evaluated at 1000 equally spaced radii in $`[2r_+,20r_+]`$.
The six outputs are $`(R^{in},R^{in}_r,R^{in}_{rr},R^{up},R^{up}_r,R^{up}_{rr})`$;
the second derivatives are independently differentiated local expansions.
The requested tolerance remains `1e-13` and the Taylor order is 40.
Continuation uses `max(tol/100, 10eps)`, about `2.22e-15` for these Float64 runs.

Every initialization constructs a new solution. Native handle destruction
occurs outside the timed interval; Julia allocation and any triggered garbage
collection remain part of its timing. `init` uses the same frozen separation
constant in every language; `init_full` also computes the angular eigenvalue. Query benchmarks
reuse an already constructed solution and consume every output. Batch timings
include output writes and checksums in preallocated storage. They exclude JIT,
process startup and library loading. There is no global mode-result cache.

The common driver runs serially, with one Julia/BLAS/Accelerate thread, warmup
and **15 repetitions** per row. Medians, minima and maxima are retained. There
are **600 rows** covering native C ABI, Python ctypes, Julia ccall and direct
Julia. The separate Rust public-API executable retains its historical fixed
10-repetition protocol and is not mixed into the common dataset.

Before editing, all kernels and the Python wrapper were frozen and the original
580-row workload was rerun with 15 repetitions. The new Julia batch API adds
20 rows; its baseline uses the frozen scalar implementation to fill the same
`6×1000` buffer and consume the same values. Those added baseline rows were
measured separately immediately before the initial common run. The complete
extra Julia driver run is retained, but its other 60 rows do not replace the
original baseline. The previous round's published results are separately
preserved in [the historical snapshot](benchmarks/2026-10-20/README.md).

## Timings and changes

All following timing tables fix $`a=0.7`$ and use **ms**. Radial initialization:

| Frequency | Julia | C++ | Rust |
|---:|---:|---:|---:|
| 0.0001 | 0.3691 | 0.2262 | 0.1978 |
| 0.01 | 0.2591 | 0.1539 | 0.1457 |
| 1 | 0.1551 | 0.0939 | 0.0777 |
| 10 | 0.9308 | 0.8829 | 0.5905 |
| 100 | 2.9611 | 2.6067 | 1.4742 |

Full initialization, including the angular solve:

| Frequency | Julia | C++ | Rust |
|---:|---:|---:|---:|
| 0.0001 | 0.3821 | 0.2415 | 0.2347 |
| 0.01 | 0.2729 | 0.1805 | 0.1467 |
| 1 | 0.2500 | 0.1103 | 0.1097 |
| 10 | 0.9732 | 0.9133 | 0.6284 |
| 100 | 3.9344 | 3.1545 | 2.0088 |

Complete batch evaluation at 1000 points:

| Frequency | Julia | C++ | Rust |
|---:|---:|---:|---:|
| 0.0001 | 0.1398 | 0.1817 | 0.1998 |
| 0.01 | 0.1277 | 0.1785 | 0.2123 |
| 1 | 0.1700 | 0.1804 | 0.1780 |
| 10 | 0.5567 | 0.3621 | 0.3288 |
| 100 | 0.5365 | 0.5430 | 0.4413 |

![Initialization, complete queries and interface overhead](assets/language_comparison.png)

The upper panels fix $`a=0.7`$; the lower panel also fixes $`\omega=1`$.
Error bars show the observed minimum and maximum, not confidence intervals.
Gray paper references use different hardware and potentially different work.

For all 20 modes, the geometric means of before/after median ratios are:

| Backend | Radial initialization | Full initialization | Batch evaluation |
|---|---:|---:|---:|
| Julia | 1.21× | 1.21× | 1.46× |
| C++ | 1.23× | 1.35× | 1.36× |
| Rust | 1.30× | 1.39× | 1.26× |

These aggregate ratios do not mean that every case improves. The full curves
below retain slowdowns and noisy points. In particular, the 3.68× Julia batch
point at $`a=0,\omega=0.01`$ has an unusually broad baseline range
(0.234–0.643 ms) and should not be treated as a reproducible gain of that size.

![Before and after for every real-frequency mode](assets/optimization_speedups.png)

A supplemental native experiment alternates old/new order for **25 paired
samples**, using the same current Python wrapper and frozen native libraries.
It covers all 27 fixture modes, including complex frequencies and several spin
weights, and checks all 27,000 six-component states per backend for bitwise
identity before timing.
The median paired speedup ranges are **1.02–1.39× for C++ initialization**,
**0.99–2.27× for C++ queries**, **1.06–1.45× for Rust initialization**, and
**1.05–1.49× for Rust queries**. C++ low-frequency query mode 6 is effectively
unchanged (0.998× paired), whereas the initial common run suggested a slowdown.
Rust mode 15 initialization improves 1.07× paired, although the initial common
run was unusually slow. All measurements remain in the archive.

The first Julia paired check exposed scalar-query overhead introduced when
extracting a shared batch helper. Explicitly inlining that small transformation
restored the original scalar hot-path instructions without changing arithmetic.
The entire common sweep was then rerun; the earlier complete run is archived
separately. The final 25-pair Julia check covers seven targeted modes: batch
speedups are **1.02–2.07×**, high-frequency initialization improves
**1.35–1.41×**, and scalar-query ratios range from **0.954 to 1.021×**.
The latter includes small slowdowns, so unchanged scalar performance is not
claimed for every case. Every old/new checksum agrees, and a separate
27-mode numerical comparison is exactly unchanged.

Complex-frequency mode 23 still takes about **9.32 ms (C++) and 8.48 ms (Rust)**
per 1000 points in that supplemental run. Its complex-ray cache does not cover
all real query radii, so queries can require temporary continuation with fresh
CR checks. The sub-millisecond headline applies to the 20 real-frequency
workloads, not to every supported complex mode.

## Calling-interface costs

At $`a=0.7,\omega=1`$, times in ms per 1000 points are:

| Calling path | C++ | Rust |
|---|---:|---:|
| Native process, scalar C ABI | 0.1795 | 0.1688 |
| Native process, batch C ABI | 0.1804 | 0.1780 |
| Python scalar public API | 1.2022 | 1.1798 |
| Python raw ctypes, reused buffers | 0.9243 | 0.8928 |
| Python preallocated batch | 0.1818 | 0.1768 |
| Julia scalar ccall | 0.1798 | 0.1713 |
| Julia preallocated batch ccall | 0.1678 | 0.1671 |

The scalar Python wrapper now unpacks its fixed six-value ABI explicitly,
reuses the ctypes buffer type, and avoids conversion work for already aligned,
contiguous Float64 vectors. Alignment, writable-output, alias, normalization
and handle-lifetime checks remain. A wrapper-only comparison against the same
frozen libraries found 540 six-component states bitwise unchanged across both
normalizations. Batching remains the larger benefit: it replaces 1000 ctypes
crossings and Python tuple constructions with one call.

Pure Julia now has `radial!(out, solution, radii)`, with the same `6×N` memory
layout as `JiangHanNative.evaluate!`. It shares the physical transformation
between compatible cached branches and hoists common validation/normalization.
Unsorted radii, views, empty batches and BigFloat are supported. At the tested
real frequencies 1, 10 and 100, the warmed 1000-point call allocates zero bytes.
Scalar evaluation remains available and measured; high-frequency cases do not
always gain much from batching. Callers must allocate output independently of
solution coefficient storage; that internal-storage aliasing is not checked.

## What changed in the numerical kernels

| Area | Implementation | Reliability retained |
|---|---|---|
| WKB setup | Julia constructs invariant polynomial/turning-point data once per solve; C++ avoids duplicate lower-order sums/copies | Same recurrence order, turning-point guards, accepted steps and error tests |
| CR probes | All three scalar WKB probe paths avoid computing unused derivatives | Every independent real/imaginary sample remains; analytic derivative comparison remains separate |
| Taylor construction | Remove redundant bounds checks, fixed-degree generic loops and repeated powers; reuse boundary magnitude buffers | Written floating-point association and all truncation budgets retained |
| Query indexing | Native complex discs get conservative real-axis intervals; C++ uses an O(N log N) heap sweep | Outward rounding, exact circle membership and original first-covering-disc fallback |
| Real angular solve | Native DSBEVX operates on five diagonals and returns the selected eigenpair; Julia builds a real symmetric matrix directly and uses eigen! | Full eigenvector tail/convergence tests; native residual/finite checks and original dense fallback; complex eigenvector tracking unchanged |
| Guarded phases | C++ fixed double-double reciprocals and 129 logarithm centers; Rust shares infinity logarithms and skips unused terms | Both high/low words retained; no fast-math or weaker precision threshold |

For the C++ logarithm, the exact binary center $`c_k=1+k/128`$ gives
$`t=(m-c_k)/(m+c_k)`$ with $`|t|<1/512`$. The seven-term odd series has
remainder at most $`2|t|^{15}/(15(1-|t|^2))<4\times10^{-42}`$.
The practical limit is double-double arithmetic, about 106 significant bits.
The included 384-bit validation measures normalized logarithm error
$`2.14\times10^{-32}`$, arctangent error $`3.11\times10^{-32}`$, and complete
complex-phase relative error $`3.52\times10^{-15}`$.

The source remains split into named numerical modules. C++ private headers
retain a single numerical translation unit; Rust modules retain internal
visibility; Julia public and native APIs remain separate. Build/debug examples,
formatting configurations, formula comments and a
[developer guide](development.md) explain ownership, coordinates and failure
diagnosis. These structural changes are part of this delivery.

A bounded smaller-step WKB retry was tested and removed: it reduced the number
of patches but added enough acceptance work to make construction slower.
Reassociation of sensitive recurrences, disabling CR checks, weaker accuracy
thresholds and reuse of a previously solved mode as a purported initialization
were not used. At near-extremal high frequency, WKB coefficient construction
remains the major cost; the results do not claim a proven global speed optimum.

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

## Validation and remaining limits

| Check | Result |
|---|---|
| Julia numerical suite | 661 assertions passed, including new batch and scalar-WKB equivalence cases |
| Julia old/new reference | 27 modes, six state components at five radii, matching coefficients, patch counts and CR statistics agree exactly |
| Julia parameter sweep | 1120 points; maximum radial residual 7.56e-10; resolved Wronskian deviation 7.03e-9 |
| Independent 192-bit/Taylor reference | 27 points; maximum Rin difference 1.25e-8 and Rup difference 2.04e-9 |
| Native old/new query identity | 27 modes ×1000 points per backend; all six outputs bitwise identical with supplied lambda |
| C++ / Rust vs frozen Julia states | Maximum relative differences 2.78e-8 / 8.29e-9 |
| C++ / Rust independent ODE residual | 5.47e-10 / 3.33e-10 |
| C++ / Rust resolved Wronskian deviation | 1.01e-8 / 1.14e-8 |
| C++ / Rust largest CR acceptance ratio | 0.793 / 0.756, both below 1 |
| Native angular stress comparisons | C++ 80 cases, maximum normalized lambda difference 1.64e-13; Rust 133 comparable cases, 1.01e-13 |
| Rust extra angular cases | Two near-zero cases that failed in the old dense implementation converge with the banded path |
| Wrapper checks | Python four groups passed; Julia 920 interface +42 negative/complex-frequency +58 binary identity assertions passed |
| Native unit checks | C++ CR/GSN/index/WKB/angular checks passed; Rust 10 tests passed |
| C++ phase checks | 2000 random plus 1157 boundary/subnormal cases against 384-bit arithmetic passed |

Old/new state identity uses an identical precomputed lambda. The changed angular
algorithm is independently tested to numerical tolerances, not required to
return the same last bit. CR tests include nonholomorphic counterexamples and
incorrect derivatives. Cross-interface identity compares Python and Julia
against the same library; it does not equate independently written kernels.
The C++ 80-case angular sweep retains its aggregate and worst case only;
its temporary per-case output was not saved. Five targeted angular cases
remain in the permanent C++ regression suite. The archive records that
provenance explicitly rather than presenting those five as the full sweep.

The acceptance limits remain 2e-7 for native six-state comparisons and 1e-8
for native ODE residuals. `tol=1e-13` is a local target, not a global error bound.
Each native backend still has **22 unresolved reflected amplitudes** under the
matching-condition threshold of 1e4. They pass an empirical absolute-error
compatibility check, not a reliable relative-accuracy guarantee. Twelve sets
of 192-bit amplitude references are retained in `native/testdata/amplitudes_big.csv`.
Do not infer reflection accuracy solely from a small ODE residual.

BigFloat, explicit MST/Tricomi U, angular eigenfunctions and user-defined complex
continuation paths remain Julia features. Native kernels use Float64 and the
validated asymptotic boundary strategy; they implement the core radial
boundary-value problem and complex-frequency solves. Zero frequency, extremal
Kerr, synchronous frequencies and exact Frobenius resonances are explicitly
rejected. All measurements here are on macOS arm64; Linux build branches and
remote CI execution were not validated in this run.

## Relation to the paper

[Section IV, Figure 4 and Table I](https://arxiv.org/html/2507.15363v1#S4) report
roughly 0.2–1 ms per 1000 points on one Intel Xeon Gold 6342 thread at 2.80 GHz.
The three tabulated initialization times are 32.8, 37.5 and 49.5 microseconds;
reported mean per-point times are 108, 107 and 136 nanoseconds.

The 20 real-frequency batch workloads reach that Figure 4 timing scale on this
machine. Initialization remains above the tens-of-microseconds targets: at
$`a=0.7,\omega=10^{-4}`$, radial construction is about 369 microseconds in Julia,
226 in C++, and 198 in Rust. At $`a=0.7,\omega=1`$, complete six-output batch
costs are about 170, 180 and 178 ns per point, respectively, above 136 ns.

The authors' implementation has not been run on this computer, and matching
angular work, derivative orders, CR checks and cache construction has not been
confirmed. These are comparisons of timing scales, not a strict reproduction
or a cross-hardware language speedup claim.

## Reproduction

The recorded tools are Julia 1.11.9, Apple Clang 17, Rust 1.90, Python 3.12.14
and NumPy 2.3.5. C++ uses `-O3`; Rust uses release optimization, thin LTO and
one codegen unit. Neither uses fast-math. Julia dependencies are pinned;
Rust has no third-party crates. Native angular solves use system LAPACK.

```sh
sh native/build_all.sh
native/build/test_cpp
cargo test --release --offline --manifest-path native/rust/Cargo.toml
julia --project=. test/runtests.jl
python3 native/test_python.py
julia --project=. native/test_julia.jl
julia --project=. examples/validation_grid.jl
julia --project=. examples/precision_comparison.jl
julia --startup-file=no native/cpp/validate_phase.jl
JH_SAMPLES=15 sh native/run_comparison.sh
julia --project=examples/plotting examples/plotting/plot_languages.jl
```

Set `JH_JULIA_BIN` and `JH_PYTHON_BIN` when using explicit interpreter paths.
The comparison runner fixes the numerical library thread counts and records
machine versions, input hashes and source hashes. The plot script accepts an
optional archived directory argument and reads its data without recomputation.

The [round-three snapshot](benchmarks/2026-10-20-round3/README.md) retains all
current and before timings, the exact baseline numerical sources, paired
checks, validation data and environment. Its reproduction instructions also
regenerate the before/after speedup table and figure. The [native interface
guide](native_interfaces.md) documents layout, lifetime and concurrency.
