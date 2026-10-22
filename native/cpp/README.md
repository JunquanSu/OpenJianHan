# Independent C++ numerical kernel

This C++17 implementation runs independently of Julia and Rust. It includes
angular spectral eigenvalues, horizon Frobenius expansions, inverse-power
expansions at infinity, Taylor analytic continuation, local WKB through order
12, four-basis matching, scattering amplitudes, radial Green functions, radial derivatives through any
requested order up to the interface limit of 100, and modified-boundary
determinants. Angular linear algebra uses system LAPACK: Accelerate on macOS
and LAPACK/BLAS on Linux.

```sh
sh native/cpp/build.sh
native/build/test_cpp
native/build/example_cpp
native/build/benchmark_cpp 10 native/testdata/modes.csv
```

Run these commands from the repository root. The build requires a C++17
compiler, Boost multiprecision headers, and the system linear algebra libraries;
`CXX` can select another compiler. Boost is used as a header-only dependency:
no Boost shared library, Julia runtime or Python runtime is linked. The build
searches common system/Homebrew/Anaconda include directories; use
`BOOST_INCLUDEDIR=/path/to/include sh native/cpp/build.sh` for another location.
[example.cpp](example.cpp) is a complete standalone example: it
computes the angular separation constant, owns the solver handle with RAII,
evaluates three radii in one batch, and prints the CR diagnostics.

The build produces `native/build/libjianghan_cpp.dylib`; the Linux branch
produces a `.so` library. The tested platform is macOS arm64. Linux requires
separate validation. See the [public C ABI](../include/jianghan.h) and the
[Python and Julia bindings](../../bindings).
The library is linked to a temporary sibling and atomically renamed on success;
processes that already loaded the previous library keep their existing image.

`jh_create` accepts an explicit separation constant so angular work and radial
initialization can be timed separately. Standalone C/C++ programs can first
call `jh_separation_constant`. Radial queries support real exterior radii and
complex frequencies, returning `Rin, Rin′, Rin″, Rup, Rup′, Rup″`. Scalar and
contiguous-array interfaces are provided; batch calls avoid per-point FFI costs.

## Where to read the code

Start with [example.cpp](example.cpp), then [jianghan.cpp](jianghan.cpp) for the
public API and [detail/radial_solver.hpp](detail/radial_solver.hpp) for the
construction/query workflow. The remaining files separate the numerical layers.

| File | Responsibility |
| --- | --- |
| [detail/numeric_types.hpp](detail/numeric_types.hpp) | Complex numbers, ascending coefficient vectors, `{y,y′,y″}` states and shared tolerances |
| [detail/polynomials.hpp](detail/polynomials.hpp) | Differentiated Horner evaluation and truncated-series arithmetic |
| [detail/guarded_phase.hpp](detail/guarded_phase.hpp) | Double-double arithmetic, logarithms and guarded complex phases |
| [detail/phase_log_centers.hpp](detail/phase_log_centers.hpp) | Fixed high/low logarithm constants generated at 384-bit precision |
| [detail/radial_equation.hpp](detail/radial_equation.hpp) | Kerr parameters, coordinate conventions, transformed ODE and Taylor recurrence |
| [detail/boundary_series.hpp](detail/boundary_series.hpp) | Horizon/infinity expansions, truncation criteria and physical far-field queries |
| [detail/analyticity.hpp](detail/analyticity.hpp) | Independent CR stencils, analytic-derivative checks and roundoff allowances |
| [detail/wkb.hpp](detail/wkb.hpp) | Local WKB transport corrections and basis evaluation |
| [detail/patches.hpp](detail/patches.hpp) | Taylor/WKB patch representation, matching and interval lookup |
| [detail/radial_solver.hpp](detail/radial_solver.hpp) | Four boundary bases, continuation, matching, normalization and cached queries |
| [detail/lateral_continuation.hpp](detail/lateral_continuation.hpp) | Wide horizon germs, scaled states and propagation from the appropriate boundary |
| [detail/wide_lateral_solver.hpp](detail/wide_lateral_solver.hpp) | Complete native multiprecision boundary/matching/query solver for guarded complex-frequency modes |
| [detail/angular.hpp](detail/angular.hpp) | Angular matrix, real/complex eigenpair selection and adaptive spectral truncation |

The `detail/` headers are private implementation files with translation-unit
linkage. Keeping them in one translation unit preserves compiler visibility
across the hot numerical paths. External programs should include only
`native/include/jianghan.h`; the internal C++ names are not a supported ABI.

Coefficients are stored in ascending powers. Internal `SolutionState` entries
differentiate with respect to `x=(r_plus-r)/(2*kappa)`; public radial results
differentiate with respect to `r`. The four basis arrays consistently use
`horizon-in, horizon-out, infinity-in, infinity-out`. Comments beside the
matching and transformation formulas identify the signs and normalization
conventions that are easy to confuse.

## Debugging and formatting

```sh
sh native/cpp/build.sh debug
native/build/debug/test_cpp
native/build/debug/example_cpp
lldb native/build/debug/example_cpp
```

Debug artifacts live in `native/build/debug/` and do not overwrite release
artifacts. They use `-O0 -g -fno-omit-frame-pointer`. Within LLDB, useful starting
points are:

```text
breakpoint set --name jh_create
breakpoint set --func-regex 'RadialSolver::continue_path'
breakpoint set --func-regex check_polynomial_cauchy_riemann
run
```

`check_cauchy_riemann` handles general boundary/WKB functions;
`check_polynomial_cauchy_riemann` evaluates the same twelve independent stencil
points together for Taylor patches. A failed candidate is retried or falls
back to Taylor. `jh_last_error()` holds a thread-local message; read it
immediately after an unsuccessful API call. C++ exceptions do not cross the ABI.

The repository's [`.clang-format`](../../.clang-format) fixes indentation,
line width, braces and definition spacing. Format or check from the root:

```sh
clang-format -i native/cpp/*.cpp native/cpp/detail/*.hpp
clang-format --dry-run --Werror native/cpp/*.cpp native/cpp/detail/*.hpp
```

Preserve the written arithmetic order when editing recurrences, double-double
operations or acceptance tests. Do not add `-ffast-math`: reassociation can
invalidate compensated arithmetic and alter CR acceptance. Use the shared
Python/Julia validation suites after numerical changes, and time release
builds only.

The guard arithmetic has a separate, reproducible high-precision check:

```sh
julia --startup-file=no native/cpp/validate_phase.jl
```

This builds a temporary test library and checks 2,000 random cases plus
subnormal and table-boundary cases against 384-bit MPFR arithmetic. It needs
only Julia's standard library. `generate_phase_table.jl` regenerates the fixed
logarithm centers; format the generated header afterward.

The optimized logarithm reduces to the nearest exact binary center
`1+k/128`. Seven odd terms have a remainder below `4e-42`; high/low constants
retain approximately 106 significant bits. The complete phase still keeps
both words through exponentiation. No parameter-dependent global cache is used.

Real-axis query lookup projects complex continuation discs onto the real axis,
rounds their intervals outward, and preserves the first covering patch. It
rechecks actual circle membership at a hit and falls back to the general
search for a rounded-endpoint false positive. Index construction uses a
minimum heap, so thousands of patches no longer require quadratic scans.

The real angular solve uses LAPACK `DSBEVX` on the pentadiagonal matrix and
retains the complete selected eigenvector for the spectral tail check.
It also checks the matrix residual and finite eigenvector norm. A failed
banded driver or residual check retries the original dense `DSYEV` solver;
complex branch tracking retains `ZGEEV`.

## Numerical acceptance and limits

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

The public ABI uses Float64. Zero frequency, extremal Kerr (`|a|=1`), synchronous
frequencies, vanishing Frobenius denominators at resonance, overflow, and
failure to meet convergence or CR requirements produce explicit errors.
Intermediate MST/Tricomi U objects and a user-selectable arbitrary-precision
interface remain available in the Julia implementation.

### Lateral imaginary-frequency limits

For nonzero real and imaginary parts satisfying
`abs(real(omega)) <= abs(imag(omega))/4` or `abs(omega) < 0.01`, the C++ solver
automatically retains multiprecision arithmetic throughout the boundary
recurrences, Taylor continuation, matching and physical transformation. Ordinary
real-frequency queries retain the existing Float64/WKB/cache path and do not
perform multiprecision arithmetic. The exact imaginary axis is not covered by
the lateral-limit guarantee.

The regular horizon germ is evaluated beyond its Frobenius-index turnover;
a temporarily decreasing coefficient tail before that point must not trigger
convergence. Infinity seeds balance the complete incoming/outgoing prefactor,
including the power of radius. Recessive infinity waves start on the negative
real coordinate ray and propagate inward. Each physical solution is queried
from its own boundary seed, avoiding unstable reconstruction from a matched
combination. Complex logarithmic rescaling prevents an intermediate transformed
solution from underflowing while its physical radial value is representable.

Every requested state, connection coefficient, amplitude or boundary determinant
is compared component by component with a second computation using more guard
digits, an infinity seed 5% farther away, and eight additional decimal digits
in the truncation target. The original independent Float64 CR probes and
acceptance threshold remain mandatory at all seeds and continuation patches.
Passing CR/ODE checks alone does not establish the global boundary normalization.
An unresolved matching coefficient raises an error when that quantity is
requested; it does not prevent reliable radial states from being queried.

The main validation covers both signs of `real(omega)` at magnitudes
`1e-3, 1e-6, 1e-8`, both signs of `imag(omega)` through magnitude 30, fixed and
native-angular separation constants, and radii 3, 5 and 10. Extended magnitude
100 checks are much more costly and can reject individual matching quantities.
Nonzero values outside the Float64 range raise explicit overflow/underflow
errors; a multiprecision internal calculation does not expand the ABI's range.
Nonzero subnormal values must also pass an actual wide-to-double-to-wide relative
rounding check at the requested tolerance. Exactly representable subnormals are
allowed; finite but insufficiently accurate rounded results are rejected.
The additive `jh_green_function` entry point combines the two physical solutions
and the Abel Wronskian before narrowing. It can therefore return a representable
Green value when separate `jh_eval` factors exceed the ABI's range; it uses the
same independent precision/seed/truncation check as other lateral observables.
These numerical checks establish the tested cases, not every complex-frequency
parameter or branch sheet.

Run the dedicated diagnostic from the repository root with Python and NumPy:

```sh
python validation/cpp_lateral_repair.py --timeout 40
python validation/cpp_lateral_regression.py
```

It writes new results to `output/lateral_repair/cpp*`, including library/source
hashes and comparisons to the independently generated 512-bit horizon reference.
The previous pure-imaginary diagnostic archive is kept unchanged. Shared
cross-language validation additionally supplies exactly the same angular
separation constant to each radial solver.

The second command runs the existing 27-mode Python/C ABI suite for C++ and
writes separate results under the same directory. Its optional
`--baseline /path/to/libjianghan_cpp.dylib` argument compares all 24 real-frequency
modes at 1,000 radii, including every returned derivative, amplitude and CR
diagnostic. The pre-repair baseline used for this check was built from commit
`8a50fb0`; the result records both library hashes. It is a numerical regression
check, not a performance timing claim.

`jh_connection_condition` reports cancellation condition numbers for the four
matching determinants. A nearly zero reflected amplitude can have a large
relative error even when the radial functions, incident amplitude and ODE
residual remain accurate. Such Float64 amplitudes should not be used as
high-precision references. The shared validation suite combines independent
192-bit references with condition numbers. Tests also check CR rejection of
nonholomorphic functions and incorrect derivatives, and compare against
published GSN amplitudes and radial values.
