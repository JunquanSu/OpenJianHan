# Independent Rust backend

This implementation owns its numerical recurrences and continuation code. It does
not call the Julia or C++ solver. It exports the ABI in
`../include/jianghan.h`, consumed by the shared Python and Julia bindings.

## Build, run, and test

Run these commands from the repository root:

```sh
sh native/rust/build.sh
cargo run --offline --manifest-path native/rust/Cargo.toml --example basic
cargo test --release --offline --manifest-path native/rust/Cargo.toml
native/build/jianghan-rust-benchmark native/testdata/modes.csv
```

The build script finds a system Cargo or the workspace-local installation. If
Cargo is not already on your shell's PATH, activate the existing local toolchain
before running the other commands:

```sh
export RUSTUP_HOME="$PWD/tmp/rust-toolchain/rustup"
export CARGO_HOME="$PWD/tmp/rust-toolchain/cargo"
export PATH="$CARGO_HOME/bin:$PATH"
```

The [basic example](examples/basic.rs) separates the angular and radial stages,
evaluates all six physical outputs at `r=10`, and prints the CR summary. It is
also the smallest executable to open in a debugger. The Rust calls are:

```rust
use jianghan_rust::{separation_constant, Solution, C};

let lambda = separation_constant(-2, 2, 2, C::new(0.35, 0.0), 2e-14)?;
let solution = Solution::create(
    -2, 2, 2, 0.7, C::new(0.5, 0.0), lambda, 1e-13, 40,
)?;
let state = solution.evaluate(10.0, true)?;
let green = solution.green_function(10.0, 10.0)?;
// state: Rin, dRin/dr, d²Rin/dr², Rup, dRup/dr, d²Rup/dr².
// true selects unit transmission; false selects the paper P-basis normalization.
```

`Solution` owns its caches and is released by normal Rust ownership. C, Python,
and Julia use the opaque-handle ABI described below.

The measured compiler is Rust 1.90.0, release optimization level 3, thin LTO and
one code generation unit. No fast-math flags or third-party Rust crates are used.
On macOS, native angular eigensystems use Apple Accelerate LAPACK; other platforms
need a linkable LAPACK library. The guarded complex-frequency solver also links
MPFR and its GMP dependency. The tested runtime is MPFR 4.2.1 with thread-local
state enabled. The manifest has no third-party Cargo dependencies, so the
installed toolchain can build with `--offline`.

[build.rs](build.rs) searches `JH_MPFR_DIR`, common system library directories,
then an existing Julia installation's bundled scalar MPFR library. To select a
system or separately installed runtime explicitly:

```sh
JH_MPFR_DIR=/path/to/mpfr/lib sh native/rust/build.sh
```

The directory must contain a linkable `libmpfr.dylib` or `libmpfr.so`, and its
GMP dependency must remain available at runtime. The build records that library
directory as a runtime search path. Using Julia's bundled MPFR does not call Julia
or its solver: all complex arithmetic, recurrences, contour continuation, matching,
and validation are implemented in this Rust crate. The hand-written scalar FFI
uses the LP64 MPFR layout supported by the existing macOS/Linux targets.

## Source navigation

Start with [src/lib.rs](src/lib.rs), which re-exports the public API, then
[src/solver.rs](src/solver.rs). All numerical modules are private to the crate.
Shared kernel types have crate visibility; the solution's stored data stays
private and the FFI adapter only receives read-only copies of matching data.

| File | Responsibility and useful entry points |
| --- | --- |
| [solver.rs](src/solver.rs) | `Solution::create`, matching, direct solution caches, real patch index, `evaluate`, amplitudes, derivatives |
| [mode.rs](src/mode.rs) | `RadialMode`, Kerr parameters, P→R and X→R transformations, radial and normal-form polynomials |
| [boundary.rs](src/boundary.rs) | `BoundarySeries`, horizon Frobenius seeds, infinity asymptotic seeds, physical infinity queries |
| [continuation.rs](src/continuation.rs) | `continue_path`, Taylor/WKB candidate acceptance, step reduction, accepted `Patch` objects |
| [wkb.rs](src/wkb.rs) | `WkbExpansion`, phase/correction polynomials, weighted normal-form basis evaluation |
| [analyticity.rs](src/analyticity.rs) | `cr_check`, vectorized `cr_polynomial`, accepted `CrReport` aggregation |
| [angular.rs](src/angular.rs) | Jacobi matrix bands, selected LAPACK eigenpair and dense fallback, complex mode tracking, `separation_constant` |
| [polynomial.rs](src/polynomial.rs) | Ascending series, differentiated Horner evaluation, generic and fixed-degree polynomial ODE recurrences |
| [complex.rs](src/complex.rs) | Public complex scalar `C` and its Float64 arithmetic |
| [precision.rs](src/precision.rs) | `DoubleDouble`, `WideComplex`, guarded logarithms and phases |
| [lateral.rs](src/lateral.rs) | Complex-frequency dispatch, full-prefactor balanced infinity seeds, stable propagation directions |
| [lateral_mp.rs](src/lateral_mp.rs) | Independent MPFR four-basis solver; paired precision/truncation checks, API-specific acceptance |
| [multiprecision.rs](src/multiprecision.rs) | Owned MPFR primitives, complex arithmetic, high-order horizon germs; no global precision changes |
| [ffi.rs](src/ffi.rs) | Stable `jh_*` symbols, raw-buffer contracts, owned handles, thread-local errors |
| [tests.rs](src/tests.rs) | Numerical unit tests and independent high-precision phase references |
| [benchmark.rs](src/benchmark.rs) | Direct Rust timing protocol and checksum consumption |

[dd_coefficients.rs](src/dd_coefficients.rs) stores the documented high/low
constant tables. [phase_reference.rs](src/phase_reference.rs) stores independently
computed 256-bit reference values used only by tests.

The construction path is:

```text
separation_constant → Solution::create
  → RadialMode::new
  → horizon / infinity boundary series
  → independent boundary CR checks
  → continue_path: WKB attempt or Taylor fallback, with CR checks
  → matching coefficients and direct overlap caches
  → Solution::evaluate
```

### Mathematical names

Short mathematical names remain in recurrence formulas to make comparison with
the paper and Julia implementation straightforward. Their meanings are:

| Name | Meaning |
| --- | --- |
| `s, l, m` | Spin weight, angular degree, azimuthal index |
| `a`, `mode.a` | Dimensionless Kerr spin |
| `omega`, `lambda` | Complex frequency and radial separation constant |
| `kappa`, `epsilon`, `tau` | `sqrt((1-a)(1+a))`, `2*omega`, `(epsilon-m*a)/kappa` |
| `x`, `r` | Computational coordinate `(1+kappa-r)/(2*kappa)` and physical radius |
| `P`, `X`, `R` | Continued transformed basis, normal-form variable, physical radial solution |
| `State`, `v/d/d2` | Value and first two derivatives; x derivatives locally, r derivatives after physical conversion |
| Polynomial `a, b, c` | Ascending coefficients, or the A/B/C coefficient polynomials of an ODE; these are not the mode spin |
| `rho`, `sigma`, `eta`, `beta` | Local power exponent, exponential coefficient, WKB phase integral, and its leading frequency scale |
| `DoubleDouble.0/.1` | High and low words of a number; not an error interval |

The four stored bases always have the order horizon-in, horizon-out,
infinity-in, infinity-out. This differs from the public six-output physical
state and six-amplitude order, both documented on their Rust methods and in the
[C header](../include/jianghan.h).

## Debugging

Use a debug build for line stepping and local variables; use a release build
for performance comparisons. Neither command changes the release profile:

```sh
cargo build --offline --manifest-path native/rust/Cargo.toml --example basic
rust-lldb native/rust/target/debug/examples/basic
```

In LLDB, set a source breakpoint in `Solution::create` or `continue_path`, then
run the example. An editor with Rust support can open the manifest directly and
launch the same `basic` example. Useful places to inspect are:

| Symptom | Inspect |
| --- | --- |
| Boundary seed rejected | `boundary.rs` radius/truncation, then `analyticity.rs` stencil `h`, derivative mismatch, and acceptance budget |
| Continuation step underflow | `continuation.rs` Taylor tail, current `x`, proposed `h`, and CR result before halving |
| High-frequency WKB rejected | Upper/lower truncation difference, midpoint/endpoint ODE residuals, then CR |
| Large query error near an overlap | `solver.rs` selected patch and cancellation fallback; confirm x/r derivative conventions |
| Large relative error in a reflected amplitude | Matching condition numbers; do not infer state error from an unresolved tiny amplitude |
| Complex-frequency convergence failure | `lateral_mp.rs` two precision/truncation choices, balanced seeds, and componentwise error; local CR alone cannot detect the wrong homogeneous solution |
| FFI call fails or crashes | Error return and `jh_last_error`, then handle ownership, buffer length/alignment, and normalization arguments |

Run a focused existing test with backtraces and visible output:

```sh
RUST_BACKTRACE=1 cargo test --offline \
    --manifest-path native/rust/Cargo.toml published_fixture -- --nocapture
```

The independent CR stencils, derivative comparisons, precision guards, and
fallbacks are part of the numerical contract. Keep them enabled when debugging.
Algebraically equivalent regrouping of floating-point recurrence terms can
change near-extremal accuracy; preserve summation order when making a structural
edit.

Formatting is defined in [rustfmt.toml](rustfmt.toml): four spaces and a
100-column target. Check it with:

```sh
cargo fmt --manifest-path native/rust/Cargo.toml -- --check
```

Generate searchable API and internal-module documentation locally with:

```sh
cargo doc --offline --no-deps --document-private-items \
    --manifest-path native/rust/Cargo.toml
```

Open `native/rust/target/doc/jianghan_rust/index.html` after that command.

## ABI ownership and errors

`jh_create` returns an owned opaque handle or null. Destroy each successful
handle exactly once with `jh_destroy` from the same backend. Keep it alive for
the full duration of every evaluation; destruction must not overlap any read.

Complex outputs are interleaved real/imaginary doubles. Scalar radial evaluation
needs 12 doubles; a batch of `n` points needs `12*n`; derivatives through order
`n` need `2*(n+1)`. Input and output arrays must not overlap. Null checks cannot
detect dangling pointers, incorrect non-null buffer lengths, or mixed-backend
handles. The detailed `# Safety` comments are beside each exported function in
[ffi.rs](src/ffi.rs).

Zero return codes mean success. On failure, copy `jh_last_error()` before another
failing call on that thread, and ignore the output buffer, which may be partially
written. Error strings are borrowed and must not be freed. Rust panics are caught
at numerical ABI entry points; invalid raw pointers remain caller errors.

## Algorithms, validation, and limits

Implemented algorithms include adaptive angular spectral eigenvalues, horizon
Frobenius series, optimally truncated infinity series, ordinary-point Taylor and
WKB continuation, four-basis matching, both physical solutions and their
derivatives, scattering amplitudes, matching condition numbers, and generalized
boundary determinants. Angular mode selection follows the spherical eigenmode
continuously for complex parameters.

Every accepted boundary seed and continuation patch passes independent
real-direction and imaginary-direction Cauchy–Riemann stencils, with an
independent derivative comparison. The twelve polynomial stencil samples are
evaluated together for vectorization; their tolerance and acceptance rule are
unchanged. Guarded phases use fixed-size double-double arithmetic. Guarded
logarithms and complex phases have independent high-precision reference tests.

Real queries use a binary patch index, including outward-rounded intersections
of complex-centered discs with the real axis. Exact circle checks and linear
fallback preserve the first-covering-disc rule at rounded endpoints. Queries
also use real polynomial arithmetic, precomputed infinity truncation prefixes,
and shared infinity logarithms; each wave retains its own guarded phase and
physical second derivative. Batch evaluation reuses one solution handle and
avoids per-point foreign-function calls.

Construction reuses consecutive Taylor-tail powers and uses a fixed-degree P
recurrence with the original summation order. WKB CR samples evaluate values
only; the independently differentiated state still supplies the derivative
comparison. Real angular modes use LAPACK `DSBEVX` on the symmetric five-diagonal
matrix, retain the full eigenvector tail test, and check the eigenpair residual.
The dense `DSYEVR` path remains a fallback. Complex angular modes keep their
eigenvector-overlap continuation. No global mode cache is used.

The public native API uses Float64. Real frequencies retain the existing fast
solver and the validated far-boundary asymptotic strategy at low frequencies.
For nonzero real and imaginary parts, the guarded path is selected when
`abs(real(omega)) <= abs(imag(omega))/4` or `abs(omega) < 0.01`. It uses two
independent MPFR precision and truncation choices internally. This also covers
complex low frequencies whose boundary error would exceed the requested
accuracy in the ordinary Float64 path.

The guarded path initializes the regular horizon germ at a moderate radius with
adaptive high order, rather than propagating from an extremely small horizon
seed. Infinity seeds balance the complete leading incoming/outgoing ratio,
including its power factor. Upper-half-plane outgoing queries propagate inward
from a scaled real infinity seed. Every query evaluates Rin from its horizon germ;
it never reconstructs that solution through a poorly conditioned infinity basis.
The full four-basis calculation retains wide exponent range until physical output
conversion. Local CR probes and their original acceptance thresholds remain
mandatory. Each physical value and derivative must also agree across the two
precision/truncation choices, without an absolute floor that could hide a tiny
recessive solution.

Connection coefficients, amplitudes, and boundary determinants have separate
convergence checks. An unresolved tiny reflected coefficient can make those APIs
fail while reliable radial queries remain available. Rust users should call
`checked_amplitudes(unit)` to receive the error; the historical infallible
`amplitudes(unit)` signature returns NaNs on that failure. The C/Python/Julia ABI
always uses the checked method. A physical output outside the Float64 range,
including a nonzero result that would underflow completely, is an explicit error.
Nonzero subnormals are also rejected when conversion loses the requested relative
accuracy. `Solution::green_function(r, rprime)` and the additive C symbol
`jh_green_function` combine the radial factors and invariant Wronskian internally
before narrowing the completed result. Thus a representable Green kernel can
succeed even when either raw radial factor exceeds the Float64 range. The kernel
includes `Delta(rprime)^s`, so its radial derivative jump is `1/Delta(rprime)`.
Points exactly on the imaginary-frequency axis are outside this lateral-path
guarantee; no branch-cut value is invented by choosing a signed zero.

When `imag(omega) < -40`, matching moves inside the horizon convergence
circle to `x=0.4 +/- 0.4i`, with the sign inherited from the infinity contour.
Both horizon germs are evaluated directly there. Infinity bases continue to
that point from their own boundary seeds; in the upper frequency half-plane,
the outgoing seed stays on the real exterior to specify its unique recessive
solution. The upper frequency half-plane retains its real matching point.
This reduces cancellation in the matching Wronskians without changing the
physical query paths. For both signs with `abs(imag(omega)) > 40`, the infinity
order caps are independently varied between 512 and 640, allowing closer and
better conditioned boundary seeds. Extra precision and truncation digits are
retained, and every connection still must pass the paired convergence check.

Run the standalone fixed-lambda sweep or a focused lateral case with:

```sh
cargo run --release --offline --manifest-path native/rust/Cargo.toml \
    --example lateral_probe
cargo run --release --offline --manifest-path native/rust/Cargo.toml \
    --example lateral_probe 30 --epsilon=1e-6 --real-sign=1 --imag-sign=-1
python3 native/rust/examples/inspect_lateral_metadata.py --lambda-source both
python3 native/rust/examples/inspect_lateral_metadata.py --green-only
cargo test --release --offline --manifest-path native/rust/Cargo.toml \
    large_lateral -- --ignored
```

`--angular` computes a separation constant first. Fixed lambda isolates radial
branch behavior from angular mode tracking. The guarded path costs substantially
more than real-frequency evaluation; it is a reliability path, not a claim of
the paper's real-frequency timings for imaginary-frequency modes. The explicit
user-selectable arbitrary-precision and MST/Tricomi-U APIs remain available in
Julia. Native angular C ABI currently exposes the separation
constant, rather than angular eigenvectors or angular-function evaluation.
Mandatory CR checks are local numerical acceptance tests, not a proof of global
analyticity. Reported matching condition numbers identify reflected amplitudes
whose relative accuracy cannot be resolved in Float64.

The shared acceptance suite compares against frozen Julia data and independent
192-bit amplitude references. Seventeen Rust unit tests additionally cover the
published GSN fixture, invalid inputs, nonholomorphic functions, incorrect
derivatives, independent batched stencils, guarded logarithms and guarded phases,
WKB scalar/full-value equality, mixed-disc index boundaries, and small angular
eigenvalues, owned MPFR arithmetic beyond the Float64 exponent range, preservation
of real-frequency dispatch, the ordinary complex near-extremal Frobenius path,
a lower-half-plane Rin reference from independent
512-bit horizon continuation, and an upper-half-plane tiny Rup reference from
scaled inward continuation. The lateral reference comparisons use relative
errors for every physical derivative, not only ODE/CR residuals.
The Green-kernel test checks its source derivative jump and invalid radii.
Two additional slow regressions, run explicitly by the command above, check all
four large-frequency connection coefficients against independent 896-bit
calculations at two different complex matching points, and verify Green kernels
whose individual radial factors exceed the Float64 range. Large-frequency query
endpoints are corrected to the exact MP image of the caller's radius with an
additional checked Taylor translation, so coordinate rounding does not amplify
the physical phase error.
