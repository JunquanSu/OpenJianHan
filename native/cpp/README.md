# Independent C++ numerical kernel

This C++17 implementation runs independently of Julia and Rust. It includes
angular spectral eigenvalues, horizon Frobenius expansions, inverse-power
expansions at infinity, Taylor analytic continuation, local WKB through order
12, four-basis matching, scattering amplitudes, radial derivatives through any
requested order up to the interface limit of 100, and modified-boundary
determinants. Angular linear algebra uses system LAPACK: Accelerate on macOS
and LAPACK/BLAS on Linux.

```sh
sh native/cpp/build.sh
native/build/test_cpp
native/build/benchmark_cpp 10 native/testdata/modes.csv
```

The build produces `native/build/libjianghan_cpp.dylib`; the Linux branch
produces a `.so` library. The tested platform is macOS arm64. Linux requires
separate validation. See the [public C ABI](../include/jianghan.h) and the
[Python and Julia bindings](../../bindings).

`jh_create` accepts an explicit separation constant so angular work and radial
initialization can be timed separately. Standalone C/C++ programs can first
call `jh_separation_constant`. Radial queries support real exterior radii and
complex frequencies, returning `Rin, Rin′, Rin″, Rup, Rup′, Rup″`. Scalar and
contiguous-array interfaces are provided; batch calls avoid per-point FFI costs.

Every boundary seed and accepted continuation patch must pass independent
real- and imaginary-direction Richardson finite-difference Cauchy–Riemann
checks and agree with the analytic derivative. Thresholds and roundoff budgets
match the Julia implementation. WKB must also pass order-convergence, ODE
residual, singularity-distance and turning-point-distance checks. CR checks are
local numerical acceptance conditions, not a proof of global analyticity.

At very low frequencies, inverse-power seeds are initialized in the far region
and propagated inward, avoiding expensive arbitrary-precision Tricomi U
initialization. During queries, physical phases are combined algebraically
before exponentiation, and large phases use built-in double-double arithmetic.
Inverse-power queries truncate coefficients according to the radius while
retaining the tail budget
`Σ |aₙ| r⁻ⁿ max(1,n(n+1)) ≤ eps/4`. Boundary construction and CR checks use the
full expansion. Real-coordinate Horner evaluation and shared phases for both
physical solutions are also optimized.

This is a Float64 kernel. Zero frequency, extremal Kerr (`|a|=1`), synchronous
frequencies, vanishing Frobenius denominators at resonance, overflow, and
failure to meet convergence or CR requirements produce explicit errors.
Arbitrary precision and intermediate MST/Tricomi U objects remain available in
the Julia implementation.

`jh_connection_condition` reports cancellation condition numbers for the four
matching determinants. A nearly zero reflected amplitude can have a large
relative error even when the radial functions, incident amplitude and ODE
residual remain accurate. Such Float64 amplitudes should not be used as
high-precision references. The shared validation suite combines independent
192-bit references with condition numbers. Tests also check CR rejection of
nonholomorphic functions and incorrect derivatives, and compare against
published GSN amplitudes and radial values.
