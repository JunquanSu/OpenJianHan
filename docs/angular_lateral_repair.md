# Angular pointwise reliability near imaginary frequencies

The Julia angular evaluator now detects strongly cancelling spherical expansions
and, when needed, re-solves the supplied eigenpair at higher precision before
evaluating the function and its derivatives. In the recorded tests at
`c = ±1e-6 ± 100im`, this reduces the maximum relative error across 24 function
and derivative values to **8.21e-17**, while preserving Float64 outputs and the
supplied angular sheet. This is an angular pointwise repair; it does not certify
the separate radial boundary problem.

This note describes the implementation and evidence collected on 2026-10-22
with Julia 1.11.9 on macOS arm64. The earlier failure investigation is retained
in [Imaginary frequencies and Kerr branch cuts](imaginary_frequencies_and_branch_cuts.md).
The repair changes `src/angular.jl`, the angular residual function in
`src/diagnostics.jl`, and adds `validation/angular_lateral_repair.jl`. It does not
change the fields of `AngularMode` or the endpoint mode-tracking convention.
The new pointwise assertions live in the standalone angular validation script;
the package's original angular tests remain intact.

## Why spectral convergence was insufficient

Let $x=\cos\theta$, $c=a\omega$, and let $s,\ell,m$ be the spin weight and angular
indices. Here $x$ is the angular coordinate, not the transformed radial
coordinate used elsewhere in the package. The angular equation is

$$
(1-x^2)S''-2xS'
+\left[c^2x^2-2csx+s+A-\frac{(m+sx)^2}{1-x^2}\right]S=0,
\qquad \lambda=A+c^2-2mc.
$$

The solver expands the unit-normalized mode in normalized spherical functions,

$$
S(x)=\sum_{j=j_{\min}}^L v_jY_{s j m}(x),
\qquad j_{\min}=\max(|s|,|m|),\qquad H(c)v=Av.
$$

Convergence of $A$ and the last coefficients of $v$ controls the spectral
approximation, but does not by itself bound the *relative* error of a very small
point value. The summation condition indicator

$$
\kappa_{\mathrm{sum}}(x)=
\frac{\sum_j|v_jY_{s j m}(x)|}{|\sum_j v_jY_{s j m}(x)|}
$$

can be very large. Both Float64 eigenvector errors and cancellation in the final
sum then matter. Simply converting the old coefficients to BigFloat retains
their original errors.

The earlier exact-axis diagnostic illustrates the scale of the problem for
$s=-2,\ell=m=2,c=100i$:

| Point | High-precision $\lvert S\rvert$ | Original Float64 $\lvert S\rvert$ | Original relative error |
|---|---:|---:|---:|
| $x=0.8$ | 1.4967777345e-17 | 6.6221390397e-16 | 4.38e1 |
| $x=0.9$ | 1.3902213105e-24 | 1.7603686744e-15 | 1.27e9 |

The current repair validation uses nonzero real parts on both sides of the
imaginary axis. The exact-axis examples above explain the mechanism; they are
not the lateral test inputs. In particular, angular `c=100im` and radial
`omega=100im, a=0.7` are different parameters.

## Evaluation and error contract

The following controls are available through `spheroidal`, the callable
`mode(x; ...)`, `angular_derivatives`, and `angular_residual`:

| Keyword | Default | Meaning |
|---|---|---|
| `precision` | `:auto` | Estimate cancellation, and refine when needed. |
| `rtol` | `max(2e-13, 128eps(T))` | Relative budget for each requested component. |
| `atol` | `0` | Absolute budget; useful at zeros. |
| `max_precision` | `512` | Maximum BigFloat arithmetic precision, in bits. |
| `max_degree` | `512` | Maximum spherical degree of the refined expansion. |

`T` is the promoted floating type of the mode and the supplied point.
`precision=:native` explicitly bypasses the guard. `precision=:guarded` always
compares increased arithmetic precision and spectral degree, except when an
endpoint weight proves an exact structural zero. Interior all-zero floating
sums are not assumed exact: they can be underflowed values.

The auto trigger uses, for each independently accumulated component $q_k$,

$$
e_{k,\mathrm{native}}=
\max(64\epsilon_T,4\,\texttt{mode.error})
\sum_j |\text{component summand}_{j,k}|.
$$

This is a conservative trigger estimate, **not a rigorous coefficient-wise
error bound**. If it exceeds `atol + rtol*abs(q_k)`, the evaluator refines the
eigenpair. Users requiring the explicit two-resolution check can request
`:guarded` even when the auto estimate is small.

```mermaid
flowchart TD
    A[Stored eigenpair and angular point] --> B[Native values and absolute summand scales]
    B --> C{Auto estimate within budget?}
    C -->|Yes| D[Return native values]
    C -->|No or guarded requested| E[Isolate the supplied eigenvalue]
    E --> F[Correct eigenpair with BigFloat at fixed c]
    F --> G[Raise precision by 64 bits and degree by 16]
    G --> H{Successive values plus rounding meet every component budget?}
    H -->|Yes| I[Return values in original promoted type]
    H -->|No, budget remains| F
    H -->|No, limits reached| J[Throw ConvergenceError]
```

The diagram describes the guarded path and the default auto path. The explicit
`:native` option returns after the initial evaluation.

## Correcting the same eigenpair

The guard works at the supplied endpoint $c$, starting from the stored $(A,v)$.
It does not restart a continuation from $c=0$. The stored expansion is padded
to the working degree, and a bordered Newton system corrects the eigenpair:

$$
\begin{bmatrix}H-AI&-v\\v^\dagger&0\end{bmatrix}
\begin{bmatrix}\delta v\\\delta A\end{bmatrix}
=\begin{bmatrix}-(Hv-Av)\\0\end{bmatrix}.
$$

Each iteration renormalizes $v$. The residual must reach the working-precision
threshold, and $A$ must remain in a neighborhood centered on the supplied
eigenvalue. The radius is one quarter of the distance to the nearest competing
endpoint eigenvalue. This neighborhood is estimated with the Float64 spectrum;
an unresolved separation raises `ConvergenceError`. It is a practical sheet
isolation check, not a certified enclosure near an exceptional point.

The coefficient that had maximum magnitude in the *input* mode anchors the
phase throughout refinement. Re-selecting a dominant coefficient after each
correction could introduce phase jumps. Keeping the input anchor also preserves
a mode supplied with an arbitrary constant phase.

The first calculation uses at least 192 bits and the original degree. Subsequent
calculations add 64 bits and 16 degrees. For consecutive component values
$q_k^{\mathrm{old}},q_k^{\mathrm{new}}$, the acceptance estimate is

$$
e_k=8|q_k^{\mathrm{new}}-q_k^{\mathrm{old}}|
+128\epsilon_{\mathrm{Big}}N\sum_j|\text{summand}_{j,k}|
+|\operatorname{round}_T(q_k^{\mathrm{new}})-q_k^{\mathrm{new}}|.
$$

Every requested component must satisfy
$e_k\le\texttt{atol}+\texttt{rtol}|q_k^{\mathrm{new}}|$. The last term accounts
for output rounding, including values that cannot retain the requested
relative accuracy in the output type. Unresolved cases and exhausted budgets
raise `ConvergenceError`; the guard never relaxes the requested tolerance.
This is numerical convergence verification, **not an interval proof**.

## Independent derivatives and residuals

The first derivative differentiates each Jacobi-based spherical function.
The second derivative uses each individual spherical function's $c=0$
equation before summation. It does not substitute the target spheroidal
equation to manufacture its second derivative. Consequently, the residual

$$
\mathcal R=
\frac{|t_1+t_2+t_3|}{\max(|t_1|,|t_2|,|t_3|,\text{small positive floor})}
$$

with $t_1=(1-x^2)S''$, $t_2=-2xS'$, and $t_3$ equal to the potential term
times $S$, remains an independent equation check. When the guard is active,
`angular_residual` uses the refined eigenvalue and protected point values.
Returned derivatives of order three and higher continue to use the existing
ODE recurrence; their values are included in the precision comparison, but
they are not independent ODE residual checks.

The validation reference differentiates Jacobi polynomials analytically using
the shifted-polynomial formulas for both $P_n'$ and $P_n''$. Its second
derivative therefore follows a different calculation from the production
residual's spherical-equation differentiation.

## Validation evidence and branch preservation

The lateral test uses $s=-2,\ell=m=2$, all four combinations
$c=\pm10^{-6}\pm100i$, and $x=0.8,0.9$. It records $S,S',S''$ for each point.
Independent references re-solve the eigenpair at 320 bits with degrees 160
and 192. The reference starts from a smaller truncation than production,
checks its eigenpair residual, and uses the analytic Jacobi derivatives.

| Check | Result |
|---|---|
| Large-parameter assertions | 112 passed |
| Final ordinary, error-control, zero, sheet and phase assertions | 62 passed |
| Recorded values and derivatives | 24 components |
| Maximum repaired relative error | 8.2029600934e-17 |
| Maximum reference L160/L192 relative difference | 4.0320689126e-25 |
| Accepted guard resolution for all recorded components | 256 bits, degree 238 |
| Ordinary points retaining native evaluation | 11 of 12 |
| Formatting verification | 3 Julia files; no changes required |

The remaining ordinary point triggered refinement conservatively and agreed
with its reference. The full four-mode validation took about eight minutes on
a shared machine; this includes expensive reference calculations and is not
a performance benchmark. This repair adds no global mode cache, so repeated
guarded calls repeat the high-precision work.

The guarded path changes Julia's BigFloat precision temporarily. In Julia 1.11
this setting is global. The package now serializes its owned precision contexts
with a shared reentrant lock, including the guarded residual calculation.
Uncoordinated external `setprecision` calls are outside that protection. The
recorded numerical validation is serial; it is not a concurrent stress test.

Branch preservation is checked separately from pointwise accuracy. Calling
`angular_mode` repeatedly at a loop endpoint would restart its straight path
from $c=0$ and would not test monodromy. The diagnostic instead transports
the eigenvectors around an explicit closed path, tracking the two distinct
states by overlaps. For scalar $s=m=0$ it follows the $\ell=0,2$ pair; for
$s=-2,m=2$ it follows the $\ell=2,3$ pair. One turn exchanges the two states,
and two turns restore them.

Both regenerated monodromy CSVs are byte-identical to the earlier diagnostic
outputs. Tests at degrees 24, 32, 40 and 96/192 steps per turn retain the
exchange/restoration and pass independent Cauchy–Riemann checks. Those checks
use separately evaluated real- and imaginary-direction perturbations, with
bilinear Rayleigh eigenvalues to reduce LAPACK eigenvalue roundoff. They do
not infer analyticity merely from an eigenvector phase or sorting order.
The stored `A0/A2` columns denote the two trajectories; for the spin-weighted
case their actual labels are $\ell=2,3$, as recorded in its metadata.

This evidence preserves the identified angular sheet exchanges. It does not
choose a unique physical placement of branch cuts, prove accuracy arbitrarily
close to an exceptional point, or remove angular-sheet dependence from a
single separated radial mode.

## Separate observation: noisy eigenvalues can delay construction

A read-only diagnostic at `c=±7e-9+70im` examines a different issue: the
eigenvalue returned by LAPACK can fluctuate between spectral degrees even
after the eigenvector tail is negligible. At the positive-real bank, the
L154→L162 and L162→L170 relative eigenvalue changes were `2.938e-14` and
`2.511e-14`, both above the default Float64 spectral threshold, approximately
`2.220e-14`. This can cause unnecessary additional degree increases.

Using the **same tracked eigenvector**, the bilinear Rayleigh quotient
$A_R=v^T H v/(v^T v)$ reduced those changes to `7.167e-16` and `2.353e-16`.
Rebuilding the endpoint matrix and accumulating that quotient at 192 bits
gave identical Float64-rounded eigenvalues across all three degrees.
The bilinear eigenvector condition indicator was approximately `1.0595`, so
this example is well separated from exceptional-point self-orthogonality.

This observation is recorded in
[`angular_rayleigh_review.csv`](benchmarks/2026-10-22-lateral-repair/angular_rayleigh_review.csv)
and can be reproduced with
`julia --project=. validation/angular_rayleigh_probe.jl`. It suggests a useful
future construction optimization, but **the production angular constructor
was not changed by this diagnostic**. A general change would still require
branch, eigenvector-isolation and near-exceptional-point validation; a small
bilinear denominator must not be ignored.

## Code and data map

| File | Purpose |
|---|---|
| [`src/angular.jl`](../src/angular.jl) | Native sums, isolated eigenpair correction, error controls and public angular evaluation. |
| [`src/diagnostics.jl`](../src/diagnostics.jl) | Protected, independently differentiated angular residual. |
| [`validation/angular_lateral_repair.jl`](../validation/angular_lateral_repair.jl) | Ordinary-path, error-control, sheet/phase and independent large-parameter tests. |
| [`validation/angular_branch_diagnostics.jl`](../validation/angular_branch_diagnostics.jl) | Explicit-path exceptional-point and monodromy diagnostics. |
| [`angular_lateral_repair.csv`](benchmarks/2026-10-22-lateral-repair/angular_lateral_repair.csv) | All 24 pointwise comparison rows, reference convergence and accepted guard resolutions. |
| [`angular_final_smoke.log`](benchmarks/2026-10-22-lateral-repair/angular_final_smoke.log) | Final 62 smoke and edge-case assertions. |
| [`angular_monodromy.csv`](benchmarks/2026-10-22-lateral-repair/angular_monodromy.csv) | Scalar one- and two-loop results. |
| [`angular_spin_monodromy.csv`](benchmarks/2026-10-22-lateral-repair/angular_spin_monodromy.csv) | Gravitational one- and two-loop results. |
| [`angular_repair_summary.txt`](benchmarks/2026-10-22-lateral-repair/angular_repair_summary.txt) | Compact implementation and evidence summary. |

## Reproduction and use

Run from the repository root after instantiating the ordinary Julia project.
Single-threaded BLAS is used for reproducibility, not as a correctness condition:

```sh
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=. validation/angular_lateral_repair.jl
julia --project=. validation/angular_lateral_repair.jl --smoke-only
julia --project=. validation/angular_branch_diagnostics.jl --section=exceptional --output-dir=output/lateral_repair
julia --project=. validation/angular_branch_diagnostics.jl --section=spin --output-dir=output/lateral_repair
```

The full repair script writes `output/lateral_repair/angular_lateral_repair.csv`;
`--smoke-only` leaves that CSV untouched. `--quick` runs only the two
positive-imaginary lateral modes and replaces that CSV with the smaller dataset.
The branch diagnostic commands write their own named outputs in the chosen
directory. To preserve a historical dataset, copy it or select a new output
directory before rerunning the branch diagnostics.

```julia
using JiangHan

mode = angular_mode(-2, 2, 2, 1e-6 + 100im)
S = mode(0.9)                         # Automatic pointwise protection.
d = angular_derivatives(mode, 0.9, 2; precision=:guarded)
residual = angular_residual(mode, 0.9; precision=:guarded)

# At an unresolved zero, choose an absolute accuracy meaningful to the use case.
S_with_absolute_budget = mode(0.9; precision=:guarded, rtol=2e-13, atol=1e-35)
```

Only the angular guard is described here. The package's radial CR tests,
boundary normalization, and native-language fallbacks have their own
validation requirements. A successful angular pointwise check does not
replace them.
