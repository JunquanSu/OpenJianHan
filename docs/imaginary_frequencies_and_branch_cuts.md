# Imaginary frequencies and Kerr branch cuts

> Historical diagnosis before the two-bank repair. Its failure tables are
> preserved as evidence. See [the completed repair](lateral_repair.md) for the
> current algorithms, tests, and remaining Float64 range boundaries.

Tested on 2026-10-22 against numerical sources from commit
`8a50fb0255dfb767331cff10037c986b1875add9`, on macOS arm64 with Julia 1.11.9.
The production Julia, C++, Rust and Python-binding code was not changed.
The new diagnostic scripts preserve all independent Cauchy–Riemann (CR)
checks and their existing thresholds.

**Angular and radial branch structure can both be resolved, but the current
package is not uniformly reliable on the imaginary-frequency axis.** Small
negative-imaginary frequencies expose a special-function branch convention
defect; large imaginary frequencies expose unstable radial query continuation
and loss of relative accuracy in very small angular-function tails. Successful
construction and a small local ODE residual do not exclude these failures.

The [retained dataset](benchmarks/2026-10-22-imaginary/README.md) contains raw
failed cases as well as successful cases, source hashes, independent references,
and the two figures below. These runs diagnose accuracy and branches; their
wall times include startup/JIT and concurrent work and are not performance
benchmarks.

## Scope and test design

Units are `G=c=M=1`. The spheroidal parameter is
$`c=a\omega`$; an angular test at $`c=100i`$ is distinct from a radial test at
$`\omega=100i,a=0.7`$, for which $`c=70i`$.

| Test | Parameters and independent checks |
|---|---|
| Julia pure imaginary frequency | $`s=-2,\ell=m=2,a=0.7`$; $`\omega=\pm i\{10^{-6},10^{-4},10^{-3},0.01,0.1,1,5,10,30,100\}`$; states at $`r=3,5,10`$ |
| Julia precision / method comparison | Float64 versus 192-bit, Taylor-only continuation, at $`\omega=\pm i\{0.001,0.1,1,10\}`$; four additional 192-bit cases at $`\pm30i,\pm100i`$ |
| Radial lateral limits | $`\omega=\pm\varepsilon+i\gamma`$, $`\gamma=-0.001,-0.1,-1,+0.1`$; $`\varepsilon=10^{-3},10^{-4},10^{-5},10^{-6}`$; angular lambda and separately fixed lambda=4 |
| High-precision lateral limits | Repeat $`\gamma=-0.1`$, $`\varepsilon=10^{-4},10^{-6}`$, both lambda choices, at 192 bits |
| Native kernels | Each of C++ and Rust at $`\pm i\{10^{-4},10^{-3},0.01,0.1,1,5,10,30\}`$; supplied common lambda and native angular solve; additional signed-zero and two-sided limits |
| Angular imaginary parameters | $`(s,\ell,m)=(-2,2,2),(0,0,0),(0,2,0)`$, $`c=\pm i\{10^{-4},0.01,0.1,1,5,10,30,100\}`$; 48 cases |
| Angular sheet exchange | Scalar $`\ell=0,2`$ and gravitational $`\ell=2,3,m=2`$; truncations 24/32/40, 96/192 steps per loop, one and two loops |
| Angular pointwise reference | $`c=100i`$, 21 angular points across the three modes, 192-bit eigenpair correction and degree 160/192 convergence |

Julia Float64 uses `tol=1e-13`, order 40. The radial 192-bit checks use
`tol=1e-28`, order 64, `high_frequency=false`, and angular tolerance `1e-38`.
The local continuation budget is still `max(tol/100, 10eps(T))`.
High-precision numbers on an exact branch cut are comparisons, not automatic
certificates of the intended global boundary condition.
Both arithmetic precision and requested local tolerance change in that comparison;
it is a combined sensitivity check, not a precision-only experiment.

## Angular branch cuts: observed in scalar and gravitational Kerr modes

The angular spectral operator is

```math
H(c)=D+2scX-c^2X^2,\qquad
A(c)\text{ an eigenvalue},\qquad \lambda=A+c^2-2mc.
```

Here $`X`$ represents multiplication by $`x=\cos\theta`$ in the normalized
spherical basis and $`D_{\ell\ell}=\ell(\ell+1)-s(s+1)`$.
Coalescing eigenvalues form square-root exceptional points. A branch cut is
a convention for representing their sheets; the invariant test is the exchange
of eigenvalues around a closed contour. This is the angular-cut structure
discussed in [Casals, Kavanagh and Ottewill, Appendix A](https://arxiv.org/html/1608.05392v1#A1).

Two resolved examples are:

| Modes | Exceptional point in the c-plane | Evidence |
|---|---|---|
| Scalar $`s=m=0,\ell=0,2`$ | $`2.60167069289031834+1.82477074920880470i`$ | Independently refined at 192 bits using $`P(A,c)=\partial_A P(A,c)=0`$; degree 24→32 shifts c by $`6.97\times10^{-43}`$ |
| Gravitational $`s=-2,m=2,\ell=2,3`$ | Approximately $`0.030372511272+2.952098134825i`$ | Float64 location, multiple truncations and closed-path checks; no arbitrary-precision location claimed |

Each loop is counterclockwise with radius 0.3 and starts immediately to the
right of its exceptional point. Both pairs **exchange after one loop and
return after two loops**. The squared eigenvalue gap winds once per circuit.
Distinct assignments and phase-independent eigenvector overlaps prevent an
independent eigenvalue sort from manufacturing this exchange. Matrix and
extended-truncation residuals remain small, and the independent local CR
checks around the loop pass. Exactly repeated endpoint matrices return exactly
repeated LAPACK eigenvalues; the recorded zero restoration error is not an
arbitrary-precision error bound.

`angular_mode(s,l,m,c)` restarts from the spherical mode at `c=0` and follows
a straight path to each requested endpoint. Repeated endpoint calls therefore
do not retain the sheet reached by a previous loop. The diagnostic explicitly
stores and continues the eigenvectors along the entire contour.

For this complex symmetric operator, the analytic eigenvalue derivative is

```math
A'(c)=\frac{v^T H'(c)v}{v^T v}.
```

The denominator becomes small near an exceptional point. The tests use
neighborhoods away from the point, recompute eigensystems in both complex
directions, and compare against this derivative. The arbitrary phase and
unit-L2 normalization of an eigenvector are not themselves holomorphic gauges;
their phase jumps are not used as branch-cut evidence.

## Radial branching: an intrinsic cut and inherited angular sheets

For the outgoing-at-infinity solution, define

```math
R^{\mathrm{up},\pm}(r,-i\sigma)
=\lim_{\varepsilon\downarrow0}R^{\mathrm{up}}(r,\pm\varepsilon-i\sigma).
```

The zero-frequency radial branch cut is conventionally taken down the negative
imaginary axis. Its two sides need not agree even though their dominant
infinity asymptotic expansions agree. The distinction between the incoming
and outgoing radial solutions is developed in
[Casals, Kavanagh and Ottewill, Section V](https://arxiv.org/html/1608.05392v1#S5).

We compare $`u=(R,MR_r)`$ using the projective distance

```math
d(u_+,u_-)=\frac{|u_{+,1}u_{-,2}-u_{+,2}u_{-,1}|}
{\|u_+\|_2\|u_-\|_2}.
```

This removes independent complex rescalings and avoids dividing by a possibly
small function value. With $`s=-2,\ell=m=2,a=0.7,\sigma=0.1,r=5`$:

| Epsilon | Rin, angular lambda | Rup, angular lambda | Rup, fixed lambda=4 |
|---:|---:|---:|---:|
| 1e-3 | 7.28752e-4 | 0.01418701 | 0.01592971 |
| 1e-4 | 7.28750e-5 | 0.01333150 | 0.01473863 |
| 1e-5 | 7.28750e-6 | 0.01324595 | 0.01461749 |
| 1e-6 | 7.28750e-7 | 0.01323739 | 0.01460536 |

At 192 bits the last two Rup columns at epsilon `1e-6` are
`0.0132373919869643` and `0.0146053608326704`; the Float64 values agree to
about `1e-11` in absolute distance. Rin differences decrease with epsilon,
whereas Rup approaches a nonzero plateau. Persistence at **fixed lambda**
shows this is radial branching, independent of angular sheet selection.
The analogous positive-imaginary-axis control decreases with epsilon.
At sigma `0.001`, a small Float64 jump is unresolved; at sigma `1`, unstable
propagation can mask a jump. Neither is evidence that a radial cut is absent.

There is also inherited angular structure in an individual radial mode.
Supplying the measured angular loop endpoints to the radial equation at the
same frequency gives, for the gravitational example at `r=3`, a one-turn
Rin projective difference `2.9607e-4` and a two-turn difference of zero.
Rup and the scalar example also exchange and restore. This is separate from
the radial origin cut. It does not establish an angular cut in the full
Green function summed over all angular modes, where the paired angular
contributions can cancel as described in the cited appendix.

![Angular sheet exchange, radial limits and precision comparisons](benchmarks/2026-10-22-imaginary/branch_diagnostics.png)

The upper panels trace the two angular eigenvalues through one circuit;
circles mark starts and triangles mark ends. Lower left: a nonzero Rup plateau
survives fixed-lambda and 192-bit checks. Lower right: exact-axis computations
can disagree strongly despite passing local checks; these are differences
between runs, not certified errors against a universally valid reference.

## Pure imaginary frequency: what succeeded and what failed

Of the 20 Julia Float64 exact-axis cases, **14 returned finite states with
local ODE checks below 1e-8**, and six raised exceptions:

| Frequencies | Observed failure |
|---|---|
| $`-10^{-6}i,-10^{-4}i,-10^{-3}i`$ | Low-frequency boundary CR fails; repeated retries ultimately report an unresolved CR neighborhood |
| $`+30i,+100i,-100i`$ | Singular WKB matching basis |

These return counts are not an accuracy pass rate. Forcing the exact-axis
asymptotic initializer makes negative small-imaginary cases return, but does
not resolve their boundary ambiguity. At `-0.001i` and `-0.1i`, the Float64
and 192-bit Rup states differ by `1.37` and `6.19` relative to the larger
precision run's norm; both computations pass local CR/ODE tests. At `-10i`,
the corresponding Rin difference is about `1.0005`. Positive `0.001i`, `0.1i`,
`1i` and `10i` exact-axis comparisons are much better, but that does not validate
different complex-ray query paths or every radius in the native kernels.

The native experiment comprises **308 isolated stages and 528 six-state
queries**, including signed zeros and lateral limits. All returned finite
values, with largest local ODE residual `5.56e-13` and largest construction
CR acceptance ratio `0.976`. Nevertheless the two kernels disagree by order
unity in several large-imaginary cases, even when supplied an identical
lambda. This is an accuracy failure hidden by the local acceptance checks.

### Cause 1: exact-axis side conventions and the low-frequency U function

The infinity-ray factor in Julia uses `sign(real(omega))`, which is zero for
either signed zero. Thus pure imaginary frequencies retain a real-axis seed
instead of the oscillatory complex ray. C++ treats either signed zero as the
right side. Rust uses `signum`, selecting the right side for `+0` and left
side for `-0`. Exact-axis calls are therefore not equivalent across languages.

The low-frequency basis has

```math
z=4i\kappa\omega(1-x),\qquad
U_{\rm out}=U(a,b,-z),\qquad
N_{\rm out}\propto\exp[a_0(\log z-\log(-z))].
```

The principal U function has a negative-real third-argument cut, as specified
by [NIST DLMF 13.2](https://dlmf.nist.gov/13.2#i). Julia logarithms preserve
signed-zero side information, while the Acb special-function argument does
not retain that bit. At `omega=complex(+0.0,-1e-6)`, the outgoing center value
and its normalization use inconsistent side conventions: initial CR ratio
`82409.27`. Replacing only the frequency's real zero by `-0.0` gives ratio
`0.165`. The MST nu and its continued-fraction residual (`1.49e-51`) are the
same. The center phase discrepancy matches `exp(-2pi*i*a0)`, identifying a
representation/normalization defect rather than a nu-root failure.

Repeated outward retries do not correct this mismatch and can push the
transformed exponential beyond Float64 range. A CR stencil must also stay
within one analytic sector; straddling a mapped U cut is not a valid local
holomorphy test. Disabling CR would hide this problem.

### Cause 2: unstable direction when a real query misses a complex-ray cache

The complex-ray cached discs can miss `r=5`. The nearest anchor is then the
matching point `x=-1`, or `r=3.14242852856`. Continuing the outgoing solution
from that anchor toward larger real radius amplifies a growing contaminant
when the intended solution decays. In contrast, `r=3` is covered by a cache,
and `r=10` can use the infinity expression directly.

The controlled diagnostic compares the returned solution with a scaled
infinity seed continued **inward** by Taylor series, retaining the same
Float64 coefficients and original CR thresholds:

| Frequency and method | Rup three-state relative difference at r=5 |
|---|---:|
| `+5i`, WKB enabled | 5.013e1 |
| `+10i`, WKB enabled | 1.594e17 |
| `+30i`, WKB enabled | 2.829e85 |
| `+30i`, WKB disabled | 1.863e87 |

At `+30i`, the stable value has magnitude about `2.60015e-62`, while the
unscaled complex-ray query gives about `7.20e23` or `4.74e25`. The stable
inward result agrees with the independent 192-bit real-axis computation.
Changing the valid infinity seed position changes `(R,Rr)` by at most
`2.28e-13` across the twelve checks. At `r=3/10`, the returned states instead
agree at roughly `1e-14–1e-13`. This localizes the failure to the query route;
correcting the pure-imaginary ray sign alone is insufficient.

For a dominant outgoing infinity wave on the negative imaginary axis, an
additional problem is loss of the subdominant/Stokes information in a purely
algebraic asymptotic seed. At `-0.1i`, the exponential-only contamination
amplification from the recorded infinity seeds to `r=5` is about `2.49e11`
(Float64) and `6.28e25` (192-bit). A smaller tolerance moves the seed farther
out, potentially offsetting the extra arithmetic precision. These are
conditioning estimates, not rigorous error bounds.

### Cause 3: large imaginary angular parameters and exponentially small tails

All 48 angular public-API cases converge, with normalized matrix residual at
most `2.83e-16`. Halving the independent tracking steps selects the same
eigenvalue. This does not guarantee pointwise relative accuracy of `S(x)`.
At `c=100i`, gravitational `l=m=2`:

| x | 192-bit magnitude of S | Float64 relative value error |
|---:|---:|---:|
| 0.23 | 1.67320723e-1 | 4.10e-15 |
| 0.8 | 1.49677773e-17 | 4.38e1 |
| 0.9 | 1.39022131e-24 | 1.27e9 |

Degree 160/192 high-precision values agree to better than `1.2e-25` relative
at the smallest tested tails. Separate coefficient-promotion and summation
experiments show both coefficient noise and cancellation in the spherical
expansion. Summing the same Float64 coefficients at higher precision cannot
recover the missing coefficient digits. This is a real relative-accuracy
limitation, not a sheet-exchange failure.

Four of the additional raw angular CR probes, at gravitational `c=±10i,±100i`,
also fail because finite differences amplify LAPACK eigenvalue noise.
Recomputing each independent sample's eigenvector and evaluating the bilinear
Rayleigh quotient passes all 48 checks at the original tolerance. Both raw
failures and refined results are retained; no production threshold was changed.

![Radial query contamination and angular-tail cancellation](benchmarks/2026-10-22-imaginary/imaginary_failure_modes.png)

Left: native `+30i` queries have a spurious intermediate-radius spike, whereas
the stable inward calculation continues the decaying solution. Right: the
Float64 angular expansion reaches its coefficient/summation noise floor in
small tails, despite a converged eigenvalue.

### Other distinct failure classes

At Schwarzschild `a=0`, the Frobenius exponent difference becomes integral
at some imaginary frequencies. For `s=-2`, the implemented basis has a
singular recurrence at `-0.25i` or `-0.75i`; at `-0.5i` the two recipes coincide
and matching degenerates. Those require a limiting/logarithmic basis and are
separate from the nonresonant Kerr tests above.

Unscaled transformed P states can also underflow to the zero function. A zero
function is holomorphic, so a CR pass alone cannot certify nonzero boundary
normalization. The audit explicitly rejects zero seeds in its stable reference;
earlier unscaled reference failures are retained and excluded from conclusions.
At magnitude 100 the raw state dynamic range can itself exceed Float64.
BigFloat removes that range restriction but does not establish a correct
global boundary solution by itself.

## Why the previous local checks did not catch every failure

CR checks differentiate the radial coordinate at fixed omega and lambda.
They test local holomorphy, not the selected sheet as omega varies. Both a
correct solution and an incorrect linear combination satisfy the local ODE
and CR conditions. Even adding a multiple of Rin to Rup leaves
`W(Rin,Rup)` unchanged, so a Wronskian identity using the same matched bases
is not an independent boundary certificate.

The existing real-frequency performance/accuracy snapshots remain unchanged.
They did not include the exact-axis stress cases tested here and cannot be
used to infer reliability there.

## Reproduce the diagnostics

From the repository root, with the existing Julia and plotting environments:

```sh
# Scalar/gravitational angular loops, pure imaginary c and pointwise references.
julia --project=. validation/angular_branch_diagnostics.jl --section=all

# Isolated Julia processes; timeout records are retained rather than dropped.
python3 validation/run_imaginary_frequencies.py --suite smoke --timeout 45
python3 validation/run_imaginary_frequencies.py --suite sides --timeout 30
python3 validation/run_imaginary_frequencies.py --suite precision --timeout 75
python3 validation/run_imaginary_frequencies.py --suite lateral_precision --timeout 75
python3 validation/run_imaginary_frequencies.py --suite large_precision --timeout 120

# Controlled temporary-source ray experiment, then angular inheritance.
julia --project=. validation/imaginary_ray_ab.jl
julia --project=. validation/inherited_angular_cut.jl

# U branch, Frobenius and query-route diagnosis.
julia --project=. validation/radial_branch_probe.jl
julia --project=. validation/radial_branch_probe.jl --query
julia --project=. validation/radial_branch_probe.jl --query --seed-factor=1.05

# Native controls: identical supplied lambda, signed zeros and lateral limits.
python3 validation/native_imaginary_frequencies.py --timeout 25
python3 validation/native_imaginary_frequencies.py --timeout 25 --real-offset=-0.0 \
    --magnitudes 0.01 0.1 1 5 10 30 --prefix native_negative_zero
python3 validation/native_imaginary_frequencies.py --timeout 25 --real-offset=1e-8 \
    --magnitudes 0.1 1 5 10 --prefix native_right_limit
python3 validation/native_imaginary_frequencies.py --timeout 25 --real-offset=-1e-8 \
    --magnitudes 0.1 1 5 10 --prefix native_left_limit

python3 validation/summarize_imaginary_frequencies.py
julia --project=examples/plotting examples/plotting/plot_imaginary_frequencies.jl
```

`JH_JULIA_BIN` selects an explicit Julia executable for the Python runner.
The runner uses only the Python standard library; the native driver requires
NumPy and the built libraries. Its four recorded commands are in the archived
[native findings](benchmarks/2026-10-22-imaginary/native_findings.md).
All initializations are capped per subprocess; wall-clock termination is
reported separately from mathematical nonconvergence. No cases timed out
in this recorded run.

## Implementation map and remaining repairs

| Code | Diagnosed behavior | Repair direction |
|---|---|---|
| `src/solver.jl`, native radial constructors | Exact-axis ray sign and implicit language-dependent sides | An explicit, consistently applied lateral-side convention |
| `src/low_frequency.jl` | U/log normalization disagrees on signed-zero cut points | Sector-consistent special-function evaluation and off-cut analytic neighborhoods |
| `basis_value` / native nearest-anchor continuation | Recessive outgoing solution propagated in an unstable direction | Scaled states and boundary-aware contours/caches; compare independent routes |
| WKB matching and boundary seeds | Singular/unscaled matches and zero underflow | Scaling, nonzero-normalization guards and controlled fallback |
| `src/angular.jl` pointwise evaluation | Coefficient noise and cancellation in tiny tails | High-precision coefficients and evaluation with conditioning diagnostics |

This test round implements the diagnostics and records the causes; it does
not claim these production defects have been repaired. The physically resolved
branch cuts and the numerical failures must remain distinct during those repairs.
