# Native pure-imaginary-frequency diagnostics

The C++ and Rust Python interfaces completed every requested operation, but
several large imaginary frequencies failed cross-implementation and small-input-
perturbation consistency checks. Finite output, a small local ODE residual, and
successful Cauchy–Riemann (CR) checks do **not** certify the global boundary
solution or its normalization.

## Protocol and reproduction

All runs use `s=-2`, `l=m=2`, `a=0.7`, the default tolerance `1e-13`, order `40`,
paper normalization, and radii `3, 5, 10`. Each frequency uses seven independent
subprocesses, each limited to 25 seconds:

1. NumPy `angular_mode`.
2. C++ `separation_constant`, radial initialization with the NumPy lambda, and
   default full solve, in three separate subprocesses.
3. The same three operations using Rust.

Both radial subprocesses evaluate all six complex components
`Rin, Rin', Rin'', Rup, Rup', Rup''`. They record finiteness, the independently
differentiated radial ODE residual, initialization CR diagnostics, exceptions,
and timeouts. The explicit-lambda comparison supplies exactly the same lambda
to both kernels. No numerical kernels or wrappers were edited or rebuilt.

Run from the repository root with Python and NumPy installed:

```sh
python3 validation/native_imaginary_frequencies.py --timeout 25
python3 validation/native_imaginary_frequencies.py --timeout 25 --real-offset=-0.0 --magnitudes 0.01 0.1 1 5 10 30 --prefix native_negative_zero
python3 validation/native_imaginary_frequencies.py --timeout 25 --real-offset=1e-8 --magnitudes 0.1 1 5 10 --prefix native_right_limit
python3 validation/native_imaginary_frequencies.py --timeout 25 --real-offset=-1e-8 --magnitudes 0.1 1 5 10 --prefix native_left_limit
```

The script tests both signs of every supplied imaginary magnitude.

| Protocol | Imaginary magnitudes | Frequency cases | Subprocess stages | Six-component queries |
|---|---|---:|---:|---:|
| Real part `+0.0` | `1e-4, 1e-3, .01, .1, 1, 5, 10, 30` | 16 | 112 | 192 |
| Real part `-0.0` | `.01, .1, 1, 5, 10, 30` | 12 | 84 | 144 |
| Real part `+1e-8` | `.1, 1, 5, 10` | 8 | 56 | 96 |
| Real part `-1e-8` | `.1, 1, 5, 10` | 8 | 56 | 96 |
| **Total** | | **44** | **308** | **528** |

Every subprocess completed without an exception or timeout; all 528 queries
were finite. Across these runs, the maximum normalized ODE residual was
`5.557312170682509e-13`, and the maximum CR acceptance ratio was
`0.9758338159659596` (acceptance requires a ratio at most one). Construction
diagnostics do not accumulate temporary query-continuation checks; those
continuations still enforce mandatory CR checks internally.

## Numerical failures and branch-side evidence

For the exact imaginary-axis sweep, the native angular eigenvalues agree with
the NumPy calculation within `4.45e-15` in normalized lambda error. This
agreement does not certify angular branch tracking over arbitrary complex
paths. The near-axis angular comparisons show no resolved finite jump in the
tested cases; the largest normalized left/right lambda difference is
`2.32e-8` for real offsets `+/-1e-8`.

The radial failures remain when both native implementations receive the same
lambda. The table uses `abs(a-b)/max(abs(a),abs(b),1e-300)` and includes the
value and its first two derivatives within the named branch.

| Frequency | Affected branch and radius | Evidence |
|---|---|---|
| `+1i` | `Rup`, `r=10` | Cross-kernel component difference reaches `3.29e-7`. |
| `+5i` | `Rup`, `r=5` | Difference reaches `0.804`; the same branch at `r=3,10` agrees closely. |
| `+10i` | `Rup`, `r=5` | Difference reaches `1.282`; `abs(Rup)` is `0.0081588` in C++ and `0.0030331` in Rust. |
| `+30i` | `Rin` at `r=5,10`; `Rup` at `r=5` | `abs(Rup(5))` is about `6.49e23` in C++, between `8.06e-11` at `r=3` and `2.02e-151` at `r=10`. |
| `-10i` | `Rin`, all three radii | Cross-kernel component differences are about `1.03`. |
| `-30i` | `Rin`, all three radii | C++ and Rust magnitudes differ by roughly 25 orders at the same supplied lambda. |

At `-30i`, changing from the supplied NumPy lambda to Rust's native lambda
changes lambda only at relative roundoff scale, yet a radial component changes
by `6.46e25` relative to the explicit-lambda result. This is strong evidence of
numerical ill-conditioning in the present evaluation strategy, not an angular
API exception. Neither kernel's result is established as the correct answer
by these native comparisons alone.

At `omega=-0.1i`, the `+/-1e-8` lateral `Rup` difference is approximately
`1.285`, while `Rin` differs by about `2.7e-7`. The coordinating task separately
confirmed a genuine negative-imaginary-axis branch jump at this frequency
using 192-bit lateral calculations. The order-one lateral discrepancies at
`+5i` and `+10i`, in contrast, accompany the radial numerical failures above
and must not be interpreted as evidence for a positive-imaginary-axis cut.

Signed zero exposes a separate, confirmed convention mismatch:

- C++ selects the positive-real side for both `+0.0` and `-0.0`, through
  `omega.real() < 0 ? -1 : 1` in `native/cpp/detail/radial_solver.hpp:45`.
- Rust uses `signum()` in `native/rust/src/solver.rs:154`, so `-0.0` selects the
  opposite infinity ray. At `-0.1i`, its signed-zero `Rup` difference is about
  `1.285`, while C++'s signed-zero difference is zero.

Two source-level mechanisms warrant investigation. The direct outward `Rin`
cache endpoint uses the real part of the rotated infinity seeds (C++ line 91;
Rust line 214), which reduces to `x=-1` on the pure imaginary frequency axis.
Uncovered real-axis queries then continue from the nearest complex-path
anchor (C++ line 239 onward). Growing/decaying mode contamination along such
continuations can pass local ODE and CR tests. These are localization clues,
not a proof that one specific mechanism explains every failed case.

## Artifacts and provenance

Each `native_pure_imaginary`, `native_negative_zero`, `native_right_limit`, and
`native_left_limit` prefix has `.jsonl` raw stage records, `.summary.json`,
`.csv`, and `.metadata.json`. Additional comparisons are in
`native_detailed_comparisons.csv`, `native_branch_sides.csv`, and
`native_branch_analysis.json`. The older `native_comparisons.csv` and
`native_analysis.json` use some one-sided relative denominators; use the
detailed CSV for the symmetric metric stated above.

The recorded environment was macOS arm64, Python 3.12.14, NumPy 2.3.5, Git HEAD
`8a50fb0255dfb767331cff10037c986b1875add9`. Kernel-reported versions were
`JiangHan C++ 0.2` and `JiangHan Rust 0.1.0`. The original metadata hashes were
verified against the unchanged binaries and wrapper after the tests:

| File | SHA-256 |
|---|---|
| `native/build/libjianghan_cpp.dylib` | `046a569c6ede1b95dadb69e59deee76b9c828deeeaf29c9c81c25730f80c1e64` |
| `native/build/libjianghan_rust.dylib` | `731f727bb0c8d41c66902bcd960abe3eaaabdb437ea3cf9a1a87787528425168` |
| `bindings/python/jianghan.py` | `b4a4502cda87e8fd4d497fbeea1571fb9811f88c86e5137625d1686186df3a8f` |

The metadata preserves the diagnostic script's hash at execution time. Its
subsequent Black formatting does not change the numerical protocol; the
original runs were not repeated for formatting.
