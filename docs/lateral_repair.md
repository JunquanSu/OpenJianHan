# Imaginary-frequency bank repair

This report covers the 2026-10-22 repair following the
[before-repair diagnosis](imaginary_frequencies_and_branch_cuts.md). The target
is the pair of limits `omega = ±epsilon + i*gamma`, with `epsilon > 0`.
Exact points on the imaginary axis remain outside this guarantee. The two
banks are evaluated separately; no averaging removes a physical branch cut.

The Julia implementation now evaluates the boundary-defined radial states
through a guarded path near the imaginary axis and at complex low frequencies.
The C++ and Rust implementations have independent multiprecision paths behind
the existing C ABI. Ordinary real-frequency calls retain their original path.
The angular repair is described separately in
[Angular lateral reliability](angular_lateral_repair.md).

## What failed and what changed

A small ODE residual and a passing Cauchy–Riemann (CR) test are local properties.
An unwanted homogeneous solution also satisfies both. They therefore cannot
detect the amplification of a tiny admixture with the wrong boundary condition.

| Failure | Repair |
|---|---|
| Lower-half-plane `Rin` contaminated by propagation from an unnecessarily tiny horizon seed | Evaluate a converged high-order Frobenius germ farther inside its unit disc; query the boundary-defined basis directly. |
| Upper-half-plane decaying `Rup` queried by propagating outward from a nearby matching patch | Start at the real infinity germ and propagate inward; retain that stable direction for cache misses. |
| A rotated infinity seed balances the exponential but misses the Coulomb power | Balance the complete leading incoming/outgoing prefactor before continuation. |
| Low-frequency CR stencil crosses a principal `U`/logarithm cut | Bound the entire independent real/imaginary stencil by its distance to the mapped cut. |
| An underflowed zero seed passes the local CR test | Require a nonzero boundary state; retain sufficient exponent range internally and check the final conversion. |
| Higher precision repeats the same wrong truncation | Change precision and truncation tolerance independently; for MST also change series order and root tolerance. |
| Tiny angular tails lose all relative accuracy from noisy coefficients and cancellation | Refine the stored angular eigenpair on the same sheet and independently check increased precision and degree. |

The final legacy sweep also caught a Rust routing regression: an intermediate
double-double horizon initializer had reached an ordinary near-extremal complex
mode outside the protected region (`a=0.9999, omega=0.4-0.08i`). That branch now
uses its original initializer. A frozen six-component regression was added;
all 27 old modes and 810 complex state values pass. This restoration does not
change the protected two-bank arithmetic.

## Radial equations and numerical direction

Use `G=c=M=1`, `kappa=sqrt(1-a^2)` and

$$
x=\frac{1+\kappa-r}{2\kappa},\qquad
\epsilon_\omega=2\omega,\qquad
\tau=\frac{\epsilon_\omega-ma}{\kappa}.
$$

The exterior has `x<0`. The transformed equation is

$$
x(1-x)P''+b(x)P'+c(x)P=0.
$$

`p_equation` supplies the polynomial coefficients. Physical states are
`(R, dR/dr, d²R/dr²)`; second derivatives used in equation residuals come from
differentiating the local expansion, rather than substituting the equation
being tested.

At the horizon, the Frobenius exponents are `0` and
`rho=s+i*(epsilon_omega+tau)`. A small initial admixture in the other exponent
can grow like a power of the ratio between the query and seed positions.
Starting extremely close to zero can therefore make the continuation less
accurate. The repair evaluates the full germ at a moderate radius inside
`|x|<1`, compares orders beyond the other Frobenius index, and checks the value
and both derivative tails after applying their common prefactor. An apparently
small tail before the recurrence's later coefficient peak is not accepted.

For the infinity pair, the logarithm of the leading outgoing/incoming ratio is

$$
\Phi(x)=-2i\epsilon_\omega\kappa x+
       (2i\epsilon_\omega-2s)\log(-x).
$$

A purely oscillatory exponential does not imply `Re(Phi)=0`. For example, near
`omega=-30i` the omitted power alone can create a factor of order `|x|^124`.
The new seed keeps the appropriate bank's imaginary sign and solves
`Re(Phi)=0` for its real coordinate. The continuation contour stays in that
same half-plane and avoids `x=0`, `x=1` and the logarithm cuts.

For `Im(omega)>0`, the outgoing real-axis solution decays towards infinity.
Its real infinity germ has a stable inward route. For `Im(omega)<0`, the
lateral contour is retained: a real-axis dominant asymptotic expansion cannot
by itself supply the exponentially small information distinguishing the banks.

```mermaid
flowchart TD
    A[Mode and supplied lambda] --> B{Real or ordinary complex frequency?}
    B -->|Yes| C[Existing fast path]
    B -->|Near imaginary axis or complex low frequency| D[Boundary germs with guard precision]
    D --> E[Balance complete infinity prefactors on chosen bank]
    E --> F[Independent CR-checked Taylor continuation]
    F --> G[Repeat with more bits and different truncation]
    G --> H{Each requested component agrees?}
    H -->|Yes| I[Check output rounding and return]
    H -->|No| J[Increase precision and accuracy or report convergence failure]
```

## Julia interface and acceptance contract

For Float64 inputs, automatic radial protection applies when both frequency
coordinates are nonzero and either `abs(real(omega)) <= abs(imag(omega))/4`
or `abs(omega)<0.01`. The latter protects complex low frequencies even when
the real offset is comparable to the imaginary coordinate.

`solve_radial` returns a `GuardedRadialSolution` in this region. Its public
scalar/batch output remains `ComplexF64`. It implements radial derivatives,
amplitudes, connections, determinants, Green functions, Wronskians and CR
metadata. The internal solutions retain BigFloat range. BigFloat inputs keep
the explicit caller-selected precision path.

The guard compares every physical component independently, including small
values that a larger second derivative could otherwise hide. It also checks
the final Float64 rounding against the error budget. Nonzero subnormal results
are rejected when their remaining relative precision is inadequate. Genuine
output overflow or underflow is reported explicitly, rather than returning
`Inf` or an apparently valid zero.

The public Float64 CR threshold remains `500*eps(Float64)^(4/5)` unless the
caller sets `cr_tol`. Additional internal precision controls conditioning and
propagation; it does not disable CR checks. Every accepted seed and Taylor
patch still uses independent real/imaginary finite differences and the analytic
first derivative. These are necessary numerical checks, not a formal global
error enclosure.

The two internal paths use different precision and local truncation tolerance.
The low-frequency paths additionally use MST orders differing by eight and
different continued-fraction root tolerances. Automatic retries include
convergence failures during construction and verification queries. Input and
domain errors are not swallowed by a retry.

The radial protection certifies the equation with the **supplied lambda**.
Promoting the same Float64 separation constant twice is not independent
certification of its angular eigenvalue. The guard does not silently choose
another angular sheet.

```julia
using JiangHan

sol = solve_radial(-2, 2, 2, 0.7, 1e-8 - 30im)
state = radial(sol, :up, 5.0)
output = Matrix{ComplexF64}(undef, 6, 3)
radial!(output, sol, [3.0, 5.0, 10.0])
report = analyticity_report(sol)
```

The default matching coordinate is `-0.5` in the protected region and `-1`
elsewhere; an explicit `match_x` is honored. `guard=:off` is an experimental
opt-out from the automatic precision comparison; it never disables CR.

## Evidence and boundaries of the result

The recorded grid uses `s=-2`, `l=m=2`, `a=0.7`,
`epsilon in {1e-3,1e-6,1e-8}`, both real-offset signs,
`gamma in ±{1e-4,1e-3,0.1,1,5,10,30}`, and radii `3,5,10`.
It tests both fixed `lambda=4` and the angularly determined lambda. The
regular grid has 168 modes and 3024 physical scalar components.

The independent incoming-horizon reference changes all of working precision
(384/512 bits), order (1536/2048), and germ anchor (`-0.7`/`-0.75`). Taylor
propagation uses `tol=1e-50`, order 80 and independent CR checks. Across
`|Im(omega)| in {0.1,1,5,10,30,100}`, its largest componentwise disagreement
is below `5.51e-54`. This reference does not use four-basis matching.

The extended `±1e-8 ±100i` grid returns all 96 physical components at radii
3 and 5. The 16 branch queries at radius 10 are explicitly rejected because
the physical states exceed Float64 range or cannot meet the requested output
rounding precision. For example, the fixed-lambda incoming state near
`omega=-100i,r=10` is of order `1e590`; increasing internal precision cannot
make that raw result representable in Float64.

Small reflected amplitudes require a separate convergence check. Raising only
the working precision was insufficient: the old infinity expansion capped at
180 terms could repeat the same small-coefficient error. Above
`abs(imag(omega))=40`, the two Julia paths permit 512/640 infinity terms.
Negative imaginary frequencies use a same-bank complex matching anchor near
`0.4 ± 0.4i`; positive imaginary frequencies retain the real `-0.5` anchor.
Independent 512/768-term and different-anchor probes resolve the tiny reflected
coefficients before their Float64 conversion. The final extreme Julia run
passes all **80 amplitude and connection components** across its eight modes.
Each requested coefficient still raises `ConvergenceError` if its comparison
fails; success of the physical states does not bypass that check.

The Abel Wronskian uses the validated connection identity, avoiding subtraction
of exponentially large nearly parallel physical states. Green functions combine
the internal wide-range states before narrowing. For example,
`omega=-1e-8+100im`, `lambda=4`, `G(10,10)` is
`-4.982572784914708e-5 + 6.973483206006219e-9im`, even though the raw radial
six-vector at that radius is not a valid Float64 result. The additive native
`jh_green_function` ABI makes this available to both Python and Julia callers.

The original scalar and gravitational angular loops retain their one-loop
sheet exchange and two-loop restoration. The fixed-lambda radial cut near
`omega=±epsilon-0.1i` retains a nonzero outgoing projective gap, approximately
`0.01460536` as `epsilon` decreases; the incoming gap tends to zero. The new
regression checks this distinction directly.

The radial equation also inherits the **angular** sheet exchange through its
supplied separation constant. A separate post-repair test holds frequency
fixed and supplies the angular loop's zero-, one- and two-turn endpoint
eigenvalues. For the gravitational mode, the one-turn projective gaps of
`Rin/Rup` at radii 3 and 5 range from `2.9607e-4` to `4.0267e-4`; the two-turn
outputs return to the initial rounded values. The scalar example behaves the
same way. All 24 states pass CR; the largest independent ODE residual is
`1.972e-12`. This inherited angular cut is distinct from the intrinsic radial
cut measured at fixed lambda. It does not establish an angular cut in the
Green function summed over all angular modes, where paired terms may cancel.

![Componentwise accuracy before and after repair](benchmarks/2026-10-22-lateral-repair/lateral_repair_accuracy.png)

The radial panels compare identical archived inputs and lambda values over
both banks and all three state components. The angular panel compares tiny
tails and their first two derivatives. Zero recorded differences indicate
identical rounded values and appear at the labelled display floor. The full
native grid's maximum differences are `3.51e-14` (C++) and `5.78e-14` (Rust);
all scalar/batch comparisons are bitwise identical.

The retained [results and source manifests](benchmarks/2026-10-22-lateral-repair/README.md)
distinguish the bulk accuracy images from the final libraries used for complete
interface checks. This matters because the additive Green interface and
extreme-only refinements were built after the regular bulk grid.

The final Python interface compares **644 requested API components** against
independent guarded Julia references, with maximum relative difference
`3.995e-14`. The Julia native interface loads the same immutable library copies
and checks the same inputs. Direct ABI outputs must be bitwise identical
between callers. The Wronskian is assembled from the determinant in each host
language; host integer powers and trigonometric functions may introduce a few
ulps, which are recorded separately with a strict `8eps(Float64)` caller budget.
Every value still has to meet the unchanged `1e-10` independent-reference
comparison threshold.

All **1304 assertions** in the final Julia interface run pass. Its 608 direct
ABI outputs are bitwise identical to Python. The separately assembled
Wronskians differ by at most `1.994e-16` between host languages. The ordinary
interface suites also pass: Python's four broad test groups and Julia's
920 interface, 42 negative/complex-low-frequency and 58 caller-identity checks.
The main Julia package suite passes all **689 tests**. C++ retains 144000
bitwise-identical ordinary real-frequency state components, while Rust passes
17 ordinary and two explicitly executed extreme tests.

## Reproduction

From the repository root:

```sh
julia --project=. test/runtests.jl
julia --project=. validation/lateral_horizon_reference.jl
julia --project=. validation/lateral_repair.jl
julia --project=. validation/lateral_repair.jl --large
julia --project=. validation/angular_lateral_repair.jl
julia --project=. validation/inherited_angular_cut.jl --input-dir output/lateral_repair --output-dir output/lateral_repair
sh native/build_all.sh
python3 validation/compare_lateral_backends.py
julia --project=. validation/lateral_interface_reference.jl
julia --project=. validation/lateral_green_supplement.jl
python3 validation/check_lateral_interfaces.py
julia --project=. validation/check_lateral_interfaces.jl
JULIA_NUM_THREADS=2 julia --project=. validation/lateral_thread_safety.jl
python3 native/test_python.py
julia --project=. native/test_julia.jl
```

The [archive guide](benchmarks/2026-10-22-lateral-repair/README.md) lists the full
ordered pipeline, including exact-input before/after comparisons and plots.

Use Julia 1.11.9 and the pinned package environments for the recorded results.
Python requires NumPy. Plotting has a separate `examples/plotting` environment.
Native multiprecision dependencies and build overrides are documented in
[native interfaces](native_interfaces.md) and the backend READMEs.

All package-owned BigFloat precision changes share a reentrant lock. This
serializes the guard's precision contexts across radial and angular calls and
restores precision on exceptions. The two-thread regression checks 18 concurrent
radial/angular evaluations, with four aggregate assertions. This does not cover
application code changing BigFloat precision outside that lock.

## Cost of the protected path

![Protected-path initialization and calling costs](benchmarks/2026-10-22-lateral-repair/lateral_repair_performance.png)

The dedicated benchmark fixes `s=-2,l=m=2,a=0.7,lambda=4` and
`omega=1e-6-0.001i` or `1e-6+10i`. It runs serially with one thread after accuracy
jobs stop. Each operation is warmed up, then measured three times; the figure
shows the median and observed min–max range. Initialization includes the
independent precision comparisons and default CR checks. Each query consumes
six complex components at each of radii 3 and 5. The angular solve is excluded.
The [full timing table](benchmarks/2026-10-22-lateral-repair/benchmark_summary.md)
and [environment manifest](benchmarks/2026-10-22-lateral-repair/benchmark_manifest.json)
retain every measurement and checksum.

For `omega=1e-6-0.001i`, the median two-radius batch costs are **0.619 ms**
for Julia, **642.425 ms** for C++/Python and **360.328 ms** for Rust/Python.
Initialization costs are respectively **1417.726, 781.993 and 939.041 ms**.
The current native guard starts fresh continuation from its boundary seed for
these queries; Julia can reuse retained local paths. The result is a substantial
implementation/cache-policy difference, not evidence that the native languages
are intrinsically slower. Reusing verified native continuation patches is a
future optimization opportunity; the current timings include every guard.

Rust's Julia-host batch times are about **1.30–1.32 times** its Python-host
times, while the C++ callers are close. A read-only check of the same GMP image
finds default GMP allocation functions in standalone Python and Julia's
`jl_gc_counted_*` allocation functions in Julia. The latter installation is
visible in the installed Julia 1.11.9 `base/gmp.jl`, lines 102–115. This is a
concrete host-runtime difference and a plausible contributor to the MPFR cost;
the benchmark does **not** isolate its causal share. The evidence is retained
in `python_gmp_allocator.json` and `julia_gmp_allocator.txt`. Direct ABI outputs
remain bitwise identical despite the timing difference.

The native kernels use different arithmetic libraries and guard budgets:
Boost.Multiprecision in C++, MPFR in Rust, and BigFloat/Arb where applicable in
Julia. These measurements compare complete implementations; they do not isolate
the programming language. In this region, validated continuation dominates the
cost, so batching cannot be assumed to provide the large speedups observed for
ordinary real-frequency cache lookups. Three samples also do not resolve small
timing differences reliably.

Raw accuracy-sweep timings may share CPU with other jobs and are not isolated
performance benchmarks. The guard is substantially more expensive than the
earlier complex-frequency route. The previous real-frequency benchmark remains
a separate workload. This repair does not establish the paper's reported
initialization speed for these protected complex frequencies.
