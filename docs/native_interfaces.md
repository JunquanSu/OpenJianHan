# C++, Rust and Python/Julia interfaces

The `native/cpp` and `native/rust` directories contain independent numerical
kernels. Neither starts Julia nor delegates calculations to the other. They
share the C ABI in `native/include/jianghan.h`. Angular matrix eigenproblems use
system LAPACK; the macOS validation uses Accelerate.

## Features and precision

The native kernels provide angular separation constants, horizon Frobenius
series, inverse-power series at infinity, ordinary-point Taylor continuation,
high-frequency WKB, four-basis matching, scattering amplitudes, radial
derivatives at requested orders, connection coefficients and determinants for
modified boundary conditions and Green functions. The Python and Julia
interfaces also provide complex-secant QNM searches. The
higher-derivative interface enforces a maximum order and rejects requests beyond
that limit.

The public native inputs and outputs use Float64. Ordinary frequencies retain
the original Float64 path; near the imaginary axis and at complex low
frequencies, independent C++ Boost.Multiprecision and Rust MPFR paths compare
precision/truncation settings before returning each requested component.
Automatic protection requires nonzero real and imaginary frequency coordinates
and either `abs(real(omega)) <= abs(imag(omega))/4` or `abs(omega)<0.01`.
Exact imaginary-axis values are outside the tested two-bank guarantee.
The Julia package retains user-selected BigFloat,
MST/Tricomi U low-frequency expansions, full angular eigenfunctions and their
derivatives, and research APIs for local expansions. Native low-frequency
initialization uses validated far-region inverse-power series continued inward,
an alternative algorithm for the same boundary-value problem. Arbitrary-precision
Arb/MST has not been ported. The [bank repair report](lateral_repair.md) records
the independent Julia/native comparisons, including small reflected amplitudes
at `abs(imag(omega))=100`. Spins approaching extremality and parameters outside
that recorded grid still need independent validation. Accuracy in one tested case does not establish
the same relative accuracy throughout the parameter domain. Python's
`angular_mode` also provides a NumPy angular-eigenvector reference;
`Library.separation_constant` and the default `Library.solve` use the native
angular kernel.

Every accepted boundary seed and continuation segment must pass independent
real- and imaginary-direction Cauchy–Riemann checks and agree with the analytic
derivative. Failure triggers a smaller step, a new seed location, Taylor
fallback or an error. The interface has no switch to disable CR checks.
`diagnostics()` reports the construction check count and maximum acceptance
ratio, which must not exceed 1. Temporary continuation during queries also
performs CR checks without changing the shared handle's construction statistics.

## Build and run

Requirements are a C++17 compiler, Boost headers, Rust/Cargo, MPFR and system LAPACK. The Python
interface requires NumPy; run the Julia interface in this project's environment.
The validated platform is macOS arm64. The scripts include Linux build branches,
but Linux validation has not been completed.

```sh
sh native/build_all.sh
python3 bindings/python/example.py
julia --project=. bindings/julia/example.jl

# Generate Python output first, then compare interfaces bit for bit
python3 native/test_python.py
julia --project=. native/test_julia.jl
sh native/run_comparison.sh
```

`build_all.sh` produces `native/build/libjianghan_cpp.dylib`,
`libjianghan_rust.dylib` (`.so` on Linux), and the common native benchmark driver.
Rust uses no third-party crates and builds offline. If Cargo is absent from
PATH, the script tries `tmp/rust-toolchain/cargo/bin/cargo` in this workspace.
That local toolchain is not part of the source distribution; install a Rust
toolchain before building on a new machine.

Boost.Multiprecision is header-only; `BOOST_INCLUDEDIR` selects a nonstandard
header installation. The Rust kernel links MPFR and its GMP dependency;
`JH_MPFR_DIR` selects an installation. The build script also checks system and
Julia-bundled locations. See the [C++](../native/cpp/README.md) and
[Rust](../native/rust/README.md) build guides for the exact search order and
runtime-library paths. These guarded calls are substantially slower than the
ordinary real-frequency benchmarks; precision checks are not optional.

The additive `jh_green_function` symbol combines wide internal states and the
Wronskian before converting the final Green value to Float64. A finite Green
function can therefore succeed when a raw radial state exceeds Float64 range.
Both wrappers detect this symbol; older libraries retain the previous wrapper
fallback. Raw overflow, underflow and insufficient final relative precision
raise errors rather than silently returning infinity or zero.

Set `JH_PYTHON_BIN` and `JH_JULIA_BIN` to select interpreters, and `JH_SAMPLES` to
set the benchmark repeat count (default 15; the separate direct Rust driver
retains its fixed 10 repetitions). The comparison script runs serially with Julia,
OpenBLAS and Accelerate configured for one thread, retaining separate native,
Python and Julia timing files and a machine/source-hash manifest.

## Python

```python
import sys
sys.path.insert(0, "bindings/python")
import numpy as np
from jianghan import Library

lib = Library("rust")  # Or "cpp"
with lib.solve(-2, 2, 2, 0.7, 0.5) as sol:
    # Six complex values: Rin, Rin', Rin'', Rup, Rup', Rup''
    one = sol.evaluate(10.0, normalization="unit")
    radii = np.linspace(2.0, 200.0, 1000)
    out = np.empty((len(radii), 6), dtype=np.complex128)
    sol.evaluate_batch(radii, out=out, normalization="unit")
    print(sol.amplitudes())
    print(sol.connection_condition())
    print(sol.diagnostics())

root = lib.find_mode(-2, 2, 2, 0.0, 0.37-0.09j)
```

`evaluate_batch` returns a C-contiguous `(number_of_points, 6)` array. Supplying
a preallocated `out` avoids repeated allocation. A contiguous float64 input
array also avoids copying. Scalar `evaluate` includes the ctypes call and
construction of a Python tuple of complex values; batch evaluation crosses the
language boundary once. The `with` statement releases the handle automatically;
you can also call `close()` explicitly. Queries after closure raise an error.

## Julia

```julia
include("bindings/julia/JiangHanNative.jl")
import .JiangHanNative as Native

lib = Native.NativeLibrary(:cpp) # Or :rust
sol = Native.solve_native(lib, -2, 2, 2, 0.7, 0.5)
try
    one = Native.evaluate(sol, 10.; normalization=:unit)
    rs = collect(range(2., 200.; length=1000))
    out = Matrix{ComplexF64}(undef, 6, length(rs))
    Native.evaluate!(out, sol, rs; normalization=:unit)
    @show Native.diagnostics(sol)
finally
    close(sol)
end
```

Julia uses column-major storage, so the output shape is `(6, number_of_points)`,
with one radius per column. Its memory order matches Python's
`(number_of_points, 6)` array. If a `TeukolskyMode{Float64}` is already available,
`solve_native(lib, mode)` reuses its angular separation constant. The
initialization benchmarks use this form to exclude angular work.

## C ABI and native programs

Complex language-specific types do not cross the ABI. Each complex value is
represented by adjacent real and imaginary doubles. `jh_eval` writes 12 doubles
and `jh_eval_batch` writes `12*n`. With `unit=0`, the leading coefficient of the
paper's P basis function is 1; `unit=1` sets the physical transmission amplitude
to 1. Callers must provide sufficiently large buffers and a valid handle.

```cpp
#include "native/include/jianghan.h"
#include <stdexcept>
double lambda[2], values[12];
if (jh_separation_constant(-2, 2, 2, 0.35, 0., 2.3e-14, lambda))
    throw std::runtime_error(jh_last_error());
void* sol = jh_create(-2, 2, 2, .7, .5, 0.,
                     lambda[0], lambda[1], 1e-13, 40);
if (!sol) throw std::runtime_error(jh_last_error());
int status = jh_eval(sol, 10., 1, values);
jh_destroy(sol);
if (status) throw std::runtime_error(jh_last_error());
```

A handle must be destroyed by the same library that created it. Both libraries
export the same symbol names, so dynamic loading should retain local symbol
scope. C++ exceptions and Rust panics are caught and reported through nonzero
return codes and thread-local error messages. Never pass a freed pointer or a
pointer from the other library to the C API. Python and Julia wrappers check
their own handle lifetimes. Concurrent read-only queries may share a handle,
provided `close()` cannot run concurrently. Concurrent queries must use separate
output buffers.

## Numerical diagnostics and interpretation

ODE residuals use the returned, independently computed second derivatives;
Wronskians test global matching. Neither replaces comparison with a
high-precision solution. The four connection coefficients involve determinants
of the form $`d=f g'-f'g`$. `connection_condition()` reports

```math
\kappa_d=\frac{|f g'|+|f'g|}{|f g'-f'g|}.
```

When $`\kappa_d`$ is large, two accurate solutions can still yield a small
reflected amplitude with unresolved relative accuracy. Tests record raw relative
amplitude differences, condition numbers and amplitude errors for condition
numbers below $`10^4`$. Ill-conditioned cases use an absolute-error
compatibility check based on measured state errors, propagation-step tolerances
and conditioning; this does not guarantee relative accuracy.
`native/testdata/amplitudes_big.csv` contains 12 independent 192-bit references.
Use high-precision calculations to resolve very small reflected coefficients.

See the [cross-language performance report](cross_language_performance.md) for
accuracy and timing results.

For source navigation, debug builds, breakpoint suggestions and diagnosis of
failed checks, see the [developer guide](development.md).
