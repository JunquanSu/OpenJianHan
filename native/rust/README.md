# Independent Rust backend

This implementation owns its numerical recurrences and continuation code. It does
not call the Julia or C++ solver. It exports the ABI in
`../include/jianghan.h`, consumed by the shared Python and Julia bindings.

Build from the project root:

```sh
sh native/rust/build.sh
cargo test --release --offline --manifest-path native/rust/Cargo.toml
native/build/jianghan-rust-benchmark native/testdata/modes.csv
```

The measured compiler is Rust 1.90.0, release optimization level 3, thin LTO and
one code generation unit. No fast-math flags or third-party Rust crates are used.
The build script discovers a system Cargo or the workspace-local toolchain in
`tmp/rust-toolchain`. On macOS, native angular eigensystems use Apple Accelerate
LAPACK; other platforms need a linkable LAPACK library.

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

Real queries use a binary patch index, real polynomial arithmetic, precomputed
infinity truncation prefixes, and combined physical infinity phases. Batch
evaluation reuses one solution handle and avoids per-point foreign-function
calls. Higher radial derivatives use the polynomial ODE recurrence.

This backend uses Float64 and the validated far-boundary asymptotic strategy at
low frequencies. The explicit arbitrary-precision and MST/Tricomi-U APIs remain
available in Julia. Native angular C ABI currently exposes the separation
constant, rather than angular eigenvectors or angular-function evaluation.
Mandatory CR checks are local numerical acceptance tests, not a proof of global
analyticity. Reported matching condition numbers identify reflected amplitudes
whose relative accuracy cannot be resolved in Float64.

The shared acceptance suite compares against frozen Julia data and independent
192-bit amplitude references. Seven Rust unit tests additionally cover the
published GSN fixture, invalid inputs, nonholomorphic functions, incorrect
derivatives, independent batched stencils, guarded logarithms and guarded phases.
