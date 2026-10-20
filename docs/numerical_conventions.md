# Numerical conventions and implementation details

This implementation follows [arXiv:2507.15363v1](https://arxiv.org/abs/2507.15363)
and checks the transformed formulas against the original radial Teukolsky
equation. The corrections below follow from the derivations and numerical
validation in this implementation; they are not an erratum issued by the authors.

## Coordinates, boundaries and amplitudes

```math
\kappa=\sqrt{1-a^2},\quad r_\pm=1\pm\kappa,\quad
x=\frac{r_+-r}{2\kappa},\quad
\epsilon=2\omega,\quad\tau=\frac{\epsilon-ma}{\kappa}.
```

In the physical exterior, $`x<0`$, the solver uses real-valued $`\log(-x)`$ and
$`\log(1-x)`$. Complex continuation follows the corresponding principal branches,
and local expansion disks do not cross singularities.

```math
T=e^{i\epsilon\kappa x}(-x)^{-s-i(\epsilon+\tau)/2}
(1-x)^{i(\epsilon-\tau)/2},\qquad R=TP .
```

The tortoise-coordinate constant follows Eq. (7) of the paper:

```math
r_*=r+\frac{r_+}{\kappa}\log\frac{r-r_+}{2}
-\frac{r_-}{\kappa}\log\frac{r-r_-}{2}.
```

The horizon frequency must be $`k=\omega-ma/(2r_+)`$. The expression
$`\omega-ma/r_+`$ in the text following Eq. (7) is missing a factor of 2 and is
inconsistent with the Frobenius exponent in Eq. (10).

When the leading coefficients of all four local $`P`$ series are 1, their
physical radial amplitudes are

```math
\begin{aligned}
g_{H-}&=(4\kappa^2)^s\kappa^{2ik}e^{ikr_+},\\
g_{H+}&=\kappa^{-2ik}e^{-ikr_+},\\
g_{\infty-}&=2\kappa^{1+2i\omega}e^{i\omega r_+},\\
g_{\infty+}&=(2\kappa)^{2s+1}\kappa^{-2i\omega}e^{-i\omega r_+}.
\end{aligned}
```

For example, $`TP_{\infty}^{out}/(r^{-2s-1}e^{i\omega r_*})\to g_{\infty+}`$. This is the **solution/reference wave** ratio computed directly
from the limit, whereas the left sides of Eqs. (55–58) print the inverse ratio.
The reference-wave exponent in Eq. (56) should have the positive outgoing sign,
and the right side of Eq. (58) is also missing $`2^{2s}`$.

The connection coefficients give
$`B^{trans}=g_{H-}`$, $`B^{inc}=C_\infty^{in}g_{\infty-}`$ and
$`B^{ref}=C_\infty^{out}g_{\infty+}`$, with analogous relations for the other
branch. Unit-transmission normalization divides the entire solution and all its
amplitudes by the corresponding transmission amplitude. Tests evaluate the
ratios directly as $`r\to r_+`$ and $`r\to\infty`$.

## Wronskian signs and the Jacobian

With $`\mathcal I_x(f,g)=fg_x-f_xg`$ and $`\iota`$ as defined in Eq. (50),
the identity $`d\log(-x)/dx=1/x`$ gives, on the negative real axis,

```math
\iota\mathcal I_x(P_0^{in},P_0^{out})=-[s+i(\epsilon+\tau)],
\qquad
\iota\mathcal I_x(P_\infty^{in},P_\infty^{out})=-2i\epsilon\kappa.
```

Using the positive signs in Eqs. (48–54) under these same conventions would
reverse the signs of the connection coefficients. Abel's identity gives the
physical radial invariant directly:

```math
\mathcal W_r=\Delta^{s+1}(R^{in}R_r^{up}-R_r^{in}R^{up})
=2i\omega B^{inc}C^{trans}.
```

Placing $`\Delta^{s+1}`$ in the denominator after Eq. (94) is inconsistent with
Abel's identity for the original equation. The implementation also uses
$`dx/dr=-1/(2\kappa)`$ to convert derivatives. Matching uses analytic constants
to avoid ill-conditioned numerical Wronskian denominators.

## Recurrences and local error

For $`A(x)P''+B(x)P'+C(x)P=0`$, expand each polynomial about an ordinary point
$`x_0`$ and match powers directly to obtain the coefficients of $`P`$. The
unnormalized values $`P(x_0),P'(x_0)`$ are retained without division by
$`P(x_0)`$, allowing continuation through zeros of the solution. The step size
is constrained jointly by the nearest singularity and by the contributions of
the final four terms to the value and derivatives.

Near the horizon, the two Frobenius exponents are $`0`$ and
$`s+i(\epsilon+\tau)`$. At infinity, substituting
$`P=e^{\sigma x}(-x)^\rho F(1/x)`$ into the same equation generates a three-term
recurrence. All recurrences are generated from the underlying ODE coefficients;
tests substitute the results back into the untransformed physical equation.
At infinity, the truncation order is first chosen to minimize the estimated
starting radius, followed by an independent residual check with the exponential
factor removed.

At low frequencies, the two basis solutions at infinity can become nearly
parallel. Direct linear combinations may then lose all significant digits even
when the matching coefficients are correct. The implementation also caches
direct continuations of `Rin` and `Rup` in the overlap region. Outside the cache,
it continues to use direct continuation when the condition number of the
combination deteriorates.

## High-frequency branch

The substitution $`R=E X`$, with $`E=[(-x)(1-x)]^{-(s+1)/2}`$, gives
$`X''=fX`$. If the original radial equation multiplied by $`\Delta`$ is
$`A_rR''+B_rR'+C_rR=0`$, the numerator of the normal-form potential is

```math
\alpha(x)=-\frac{C_r(r_+-2\kappa x)}{4\kappa^2}
-\frac{s+1}{2}(1-2x+2x^2)
+\frac{(s+1)^2}{4}(1-4x+4x^2).
```

This definition avoids transcribing Eqs. (64–68) term by term. `turning_points`
computes the roots of the quartic polynomial for this actual potential at the
current complex frequency. The limiting illustration in Eq. (130) is not used
as a finite-frequency approximation.

`wkb_local` implements Eq. (74) with truncated power-series algebra, retaining
orders beyond the fourth-order terms displayed in the paper. `wkb_horizon`
implements Eq. (84) and normalizes at the horizon using the selected Frobenius
exponent and $`\log(-x)`$. Every candidate WKB segment at an ordinary point is
checked against a lower-order approximation, the ODE residual and the CR
conditions. A failed candidate falls back to Taylor continuation. A horizon
WKB seed must also agree with an independent Frobenius seed.

## Low-frequency branch

The MST three-term recurrence follows
[Fujita & Tagoshi, gr-qc/0410018, Eq. (2.10)](https://arxiv.org/abs/gr-qc/0410018).
The implementation obtains minimal solutions from backward continued fractions
in both directions, solves the matching condition for $`\nu`$, and verifies the
result by doubling the continued-fraction depth. It does not use the Olver
algorithm suggested, but not required, by the paper. The normalization is
`f_0=1`, and the complex Tricomi $`U`$ function is evaluated with Arb/FLINT.

The two functions in Eq. (108) are normalized by their leading terms at
infinity: they must be **divided by** the corresponding sums in Eqs. (110–111)
to make the leading coefficient 1. The outgoing phase is evaluated through
$`\exp[a(\log z-\log(-z))]`$, accommodating both positive and negative real
frequencies. Derivatives use $`U_z(a,b,z)=-aU(a+1,b+1,z)`$, avoiding the
$`b=2`$ denominator in Eq. (112). Both tails are checked, and failure to
converge produces an explicit error.

Terms are accumulated in the order $`n=0,\pm1,\pm2,\ldots`$. After passing any
special recurrence locations near integer indices, summation may stop early
only when three consecutive levels contribute less than
$`256\epsilon_{\rm mach}`$ times the accumulated value at the current guard
precision, for both the function and every required derivative. Otherwise the
full $`-N:N`$ range is evaluated. `series_value(q,x; adaptive=false)` retains
the full-sum reference, and tests compare adaptive results against it. CR
samples still call the special functions directly, but compute only function
values, avoiding unused $`U'`$ and $`U''`$ evaluations. Analytic derivatives
are still obtained independently from neighboring-parameter $`U`$ identities.

The basis solutions at infinity are initialized in the wave zone,
$`|x|\ge(l+1)/(\kappa|\omega|)`$, and then continued inward. The low-frequency
outgoing solution is recessive in the near region. Propagating it outward from
that region can amplify roundoff contamination from the other independent
solution even when local ODE residuals, CR errors and Wronskian deviations
remain small. An independent 192-bit calculation at
$`a=0.9999,\omega=10^{-4},r=2,10,200`$ is included in the tests specifically to
prevent this regression.

## Angular functions, higher derivatives and CR checks

Using the normalized Jacobi basis of Eq. (101), represent multiplication by
$`x`$ as a tridiagonal matrix $`X`$, then form

```math
H=\operatorname{diag}(l'(l'+1)-s(s+1))+2scX-c^2X^2.
```

One additional basis function is retained when forming $`X^2`$ to preserve the
coupling contribution to the highest-order diagonal entry. For real $`c`$,
eigenvalues follow Sturm–Liouville ordering. For complex $`c`$, eigenvectors
are tracked continuously from 0. High-precision calculations apply Newton
corrections to the eigenpairs. Jacobi derivatives use
$`J_n'=\tfrac12(n+\alpha+\beta+1)J_{n-1}^{(\alpha+1,\beta+1)}`$, avoiding the
coefficient issue in Eq. (107).

Higher radial and angular derivatives use fixed-bandwidth recurrences derived
directly from the polynomial ODE after clearing denominators. For the angular
equation, this also avoids sign discrepancies from transcribing Eq. (117)
term by term. Very high derivative orders can amplify roundoff; increase the
working precision and check convergence with precision.

CR checks use independent five-point differences:

```math
D_hf=\frac{8[f(z+h)-f(z-h)]-[f(z+2h)-f(z-2h)]}{12h},
```

For the imaginary direction, replace the sample displacement by $`ih`$ while
keeping the denominator $`12h`$. Check $`D_x+iD_y`$ and consistency with the
analytic derivative in both directions. Richardson extrapolation with step
sizes $`h`$ and $`h/2`$ eliminates the fourth-order error. The default
$`h\propto\epsilon_{\rm mach}^{1/7}`$ balances sixth-order truncation error
against subtraction roundoff, and an explicit roundoff bound is reported.
Local CR checks are not sufficient to establish correct boundary conditions,
so the package also tests Wronskians, matching-point variation, segment joins,
complex-path independence and external GSN results.

Finite-difference displacements are quantized to floating-point spacings
representable in both coordinates, preventing rounding in `z+h` from appearing
as a CR residual. Elementary exponentials with large phases are evaluated at
guard precision before conversion to Float64. Checkpoints away from the path
are also constrained by the local exponential growth scale. Final acceptance
requires `max(CR_error, derivative_error) <= tolerance + roundoff_bound`.
An `analyticity_report(...).max_acceptance_ratio <= 1` means that every
construction check passed.

After optimization, typical large-phase Float64 evaluations compute the complex
phase with `Double64` (about 106 significant binary bits), split it into high
and low parts, and obtain the Float64 result through
$`\exp(z_{\rm hi})\exp(z_{\rm lo})`$. Simply rounding a large phase to Float64
first would feed the lost low-order bits into the trigonometric functions.
Extreme exponent ranges retain the original 128-bit MPFR fallback. Tests
compare this path with direct 192-bit evaluation, with unchanged CR tolerances.

During construction, high-frequency correction series are combined into the
polynomial coefficients of $`S_\pm(h)=\sum_n(\pm\beta)^{-n}A_n(h)`$.
Evaluation then uses the two combined polynomials, avoiding repeated summation
over orders. Cached WKB segments are evaluated and differentiated directly
through $`R=EX`$, avoiding repeated phase transformations through
$`X\to P\to R`$. Float64 real-axis segments also use an interval index,
replacing linear scans with binary searches while preserving the original
"first covering segment" selection rule. Index endpoints are expanded by one
floating-point spacing, and the actual disk is still checked after lookup.
Julia complex paths retain the original disk search. The native implementations
also index conservative real-axis intersections of complex disks, with outward
rounding and exact membership checks; a false hit falls back to the original
first-covering-disk search.

Subsequent optimization rounds retain these conventions. Real Float64
low-frequency modes now initialize at the asymptotic far boundary and continue
inward; explicit hypergeometric initialization remains available, and is still
the default for low-frequency complex or BigFloat modes. Query-only inverse-power
prefix selection bounds omitted values and first/second derivatives; boundary
construction and CR acceptance continue to use the complete expansion.
Physical infinity phases are algebraically combined before guarded evaluation.
The full numerical checks and independent C++/Rust comparison are recorded in
[cross_language_performance.md](cross_language_performance.md).
