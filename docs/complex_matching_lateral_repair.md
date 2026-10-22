# Complex matching and infinity expansion depth near the imaginary axis

At large nearly imaginary frequency, accurate physical radial solutions do not
automatically imply accurate scattering amplitudes. The experiments below show
two useful controls: choose a stable complex matching location, and increase
the order available to the infinity expansion. For the two fixed-separation
cases tested here, an infinity order limit of 512 resolves all four connection
coefficients at multiple matching locations. An order limit of 180 leaves
some coefficients unresolved, despite successful local CR checks.

This is a focused diagnostic record from 2026-10-22, not the final integration
claim for every lateral frequency. It covers
`s=-2, l=m=2, a=0.7, lambda=4, omega=1e-8 ± 100im`.
The supplied constant `lambda=4` deliberately separates radial conditioning
from angular eigenvalue error. Tests of both signs of the real part and of
angularly computed lambda belong to the separate full integration sweep.

## What is matched

The transformed radial coordinate is

$$
x=\frac{1+\kappa-r}{2\kappa},\qquad
\kappa=\sqrt{1-a^2},\qquad \epsilon=2\omega,\qquad
\tau=\frac{\epsilon-ma}{\kappa}.
$$

The four normalized transformed solutions are the horizon functions
$H_{\rm in},H_{\rm out}$ and the infinity functions
$I_{\rm in},I_{\rm out}$. Their local state is $(P,P',P'')$, with derivatives
in $x$. Define

$$
D(f,g)=fg'-f'g,
$$

and the integrating factor

$$
\iota(x)=e^{2i\kappa\epsilon x}
(1-x)^{s-i\tau+i\epsilon+1}
(-x)^{1-s-i\tau-i\epsilon}.
$$

The analytic boundary Wronskian constants are
$W_H=-(s+i(\epsilon+\tau))$ and $W_I=-2i\epsilon\kappa$.
The four coefficients are computed directly as

$$
\begin{aligned}
c_1&=\iota D(H_{\rm in},I_{\rm out})/W_I, &
c_2&=-\iota D(H_{\rm in},I_{\rm in})/W_I,\\
c_3&=\iota D(I_{\rm out},H_{\rm out})/W_H, &
c_4&=-\iota D(I_{\rm out},H_{\rm in})/W_H.
\end{aligned}
$$

They express $H_{\rm in}=c_1I_{\rm in}+c_2I_{\rm out}$ and
$I_{\rm out}=c_3H_{\rm in}+c_4H_{\rm out}$. In the CSVs their names are
`infinity_in`, `infinity_out`, `horizon_in`, and `horizon_out`.
For fixed parameters, multiplying by the physical normalization factors gives
the scattering amplitudes. The experiments compare these four coefficients
directly, so they do not hide errors by projectively renormalizing a state.

## Independent diagnostic construction

[`validation/complex_matching_probe.jl`](../validation/complex_matching_probe.jl)
does not call production `solve_radial` to obtain its matching coefficients.
It builds the boundary expansions and transports both infinity bases directly
to each requested matching point. Physical query caches and their matching
coefficients are not reused.

The horizon functions are evaluated directly from their Frobenius series at
points with $|x|<0.7$. Truncation checks apply the Frobenius prefactor and the
first two differentiated product factors to the last 16 terms, then compare
each component separately. Agreement between successive expansion orders is
also required.

The infinity seed balances the full leading ratio of its two waves,

$$
\Re\left[-2i\epsilon\kappa x+
(2i\epsilon-2s)\log(-x)\right]=0.
$$

For $\Im\omega>0$, the outgoing infinity solution instead retains its
unambiguous decaying seed on the negative real $x$ axis, matching the production
boundary convention. Complex target points are mirrored with the frequency
bank so that their direct paths do not cross the logarithm cut on the positive real
$`x`$ axis. Arbitrarily choosing the opposite half-plane is not equivalent.

```mermaid
flowchart LR
    H[Converged horizon series] --> M[Direct determinant at a chosen match]
    I[Infinity expansion with controlled order limit] --> S[Balanced seed or upper-plane outgoing real seed]
    S --> C[Independent CR-checked continuation]
    C --> M
    M --> V[Compare precision, tolerance and matching location]
    V --> A[Accept only resolved coefficients]
```

All seeds, direct horizon evaluations, and accepted continuation patches retain
the independent real/imaginary CR checks. Their tolerance is the original
Float64-input default, `500eps(Float64)^(4/5)`. Higher arithmetic precision is
used for propagation and matching; no CR threshold is relaxed.

The CSV column `tolerance_digits=d` denotes the nominal tolerance $10^{-d}$.
Boundary and local continuation calculations use $10^{-(d+2)}$, consistent
with the production solver's local tolerance factor. The continuation Taylor
order is 132 in these experiments. Infinity `max_order` is explicitly 180 or
512, rather than inherited from a production default.

## Negative imaginary frequency: matching location and order both matter

For $\omega=10^{-8}-100i$, the initial settings were 512, 768 and 896 bits,
with nominal tolerances $10^{-112},10^{-120},10^{-128}$ respectively.

| Infinity order limit | Match point | Precision comparison | Maximum relative change across four coefficients |
|---|---|---|---:|
| 180 | $-0.5$ | 512 → 768 bits | approximately 1 |
| 180 | $-0.45-0.45i$ | 512 → 768 bits | approximately 1 |
| 180 | $0.4-0.4i$ | 512 → 768 bits | 2.565e-15 |
| 180 | $0.4-0.4i$ | 768 → 896 bits | 1.475e-16 |
| 180 | $0.5-0.3i$ | 768 → 896 bits | 2.169e-23 |
| 512 | $-0.5$ | 512 → 768 bits | 1.648e-38 |
| 512 | $0.4-0.4i$ | 512 → 768 bits | 2.372e-34 |

With the 180-term limit, the independent matches $0.4-0.4i$ and $0.5-0.3i$
agree to a maximum relative difference of **1.116e-23** at 896 bits.
The latter point fails its direct horizon CR check at 512 bits; that failure is
retained in the CSV and is not accepted as a coefficient estimate.

With the 512-term limit, the 768-bit results at $-0.5$,
$-0.45-0.45i$, $0.3-0.45i$, $0.4-0.4i$, and $0.5-0.3i$ agree to a maximum
relative difference of **3.140e-39**. The opposite-half-plane point
$-0.45+0.45i$ remains unreliable and is not included in this successful set.

These results support a stable complex anchor as a fallback, but also show
that increasing the available infinity order can repair the original real
matching point. A blanket rule that every match must have positive real $x$
would be unjustified.

## Positive imaginary frequency: the 180-term ceiling is insufficient

For $\omega=10^{-8}+100i$, the strict comparison uses 1024 and 1280 bits,
with nominal tolerances $10^{-112}$ and $10^{-120}$. The horizon outgoing
reference requires an extra order comparison: its 2048-term expansion at
$x=-0.7$ has relative tail approximately $10^{-86}$, whereas the 4096-term
tail is approximately $10^{-376}$. Comparing 4096 only against 2048 cannot
certify the requested $10^{-114}$ or $10^{-122}$ local tolerance. The diagnostic
therefore also computes 8192 terms and requires the same tail and successive
order checks. This strengthens the reference; it does not relax any check.

| Infinity order limit | Match point | Maximum relative change across four coefficients, 1024 → 1280 bits |
|---|---|---:|
| 180 | $-0.5$ | approximately 1; `infinity_out` unresolved |
| 180 | $-0.45+0.45i$ | approximately 1; `infinity_out` unresolved |
| 512 | $-0.5$ | 5.430e-63 |
| 512 | $-0.45+0.45i$ | 6.185e-55 |

At 1280 bits with the 512-term limit, the two successful matching points agree
to a maximum relative difference of **6.180e-55**. Thus the remedy is not
merely more arithmetic precision while holding the boundary representation
at 180 terms.

The positive-real point $0.4+0.4i$ is a counterexample to a universal complex
anchor. Even with the 512-term limit, its `horizon_in` coefficient changes by
approximately 1 between the two settings, and at 1280 bits differs from the
real match by about **4.84e-9**. It must not replace the stable real or
negative-real complex anchor in this positive-imaginary case.

## Interpretation and limits

The local determinant condition indicator is

$$
\kappa_D=
\frac{|fg'|+|f'g|}{|fg'-f'g|}.
$$

It describes cancellation in one determinant, not all error accumulated in
its input states. A modest $\kappa_D$ and a successful local CR check do not
certify a small scattering coefficient when a boundary seed or transport path
has already introduced an unwanted admixture of the other solution.

The successful results require comparisons across precision, local tolerance,
available infinity order, and independent matching points. They are numerical
convergence evidence, not interval bounds or a proof that arbitrary complex
frequencies will converge. They also do not turn a physical value outside the
Float64 range into a representable value. Such values must still be returned
at an appropriate precision or rejected explicitly.

The production repair should retain the already verified physical solutions,
use the amplitude checks independently, and reject unresolved amplitudes.
The final coverage statement must come from the full integration sweep,
including both real-frequency signs and angularly computed separation
constants. This focused diagnostic supplies the mechanism and independent
fixed-lambda references for that integration.

## Reproduction and retained evidence

Run from the project root with Julia 1.11.9. The script fixes BLAS to one thread.
The commands below use the normal project dependencies and overwrite only
their named diagnostic CSVs under `output/lateral_repair`:

```sh
julia --project=. validation/complex_matching_probe.jl
julia --project=. validation/complex_matching_probe.jl --infinity-order=512 --quick
julia --project=. validation/complex_matching_probe.jl --positive
julia --project=. validation/complex_matching_probe.jl --positive --infinity-order=512
```

The negative-imaginary default uses all three settings; `--quick` uses the
first two. The positive-imaginary diagnostic always uses its two stricter
reference settings. `--negative-real` mirrors the frequency bank and writes a
distinct filename; that option was not exercised in the experiments reported
here. Individual runs take tens of seconds on the development machine, with
startup and compilation included; these are not performance benchmarks.

| Dataset | Evidence |
|---|---|
| [`complex_matching_negative.csv`](benchmarks/2026-10-22-lateral-repair/complex_matching_negative.csv) | 180-term limit; three settings and six matching points, including retained CR failure. |
| [`complex_matching_negative_order512.csv`](benchmarks/2026-10-22-lateral-repair/complex_matching_negative_order512.csv) | 512-term limit; two settings and independent matching locations. |
| [`complex_matching_positive.csv`](benchmarks/2026-10-22-lateral-repair/complex_matching_positive.csv) | 180-term limit; strict references and unresolved positive-plane coefficients. |
| [`complex_matching_positive_order512.csv`](benchmarks/2026-10-22-lateral-repair/complex_matching_positive_order512.csv) | Successful positive-plane real and complex matches at the 512-term limit, plus the rejected positive-real anchor. |
| [`complex_matching_positive_strict_germ_limit.csv`](benchmarks/2026-10-22-lateral-repair/complex_matching_positive_strict_germ_limit.csv) | Explicit failure of the former 4096-only successive-order check at the unusually strict reference tolerance. |

Each row records arithmetic precision, tolerance, coordinates, coefficient,
actual expansion orders, continuation patch count, CR acceptance ratio,
successive-setting difference, difference from the real match, and errors.
Construction or CR failures remain in the data rather than being silently
discarded.
