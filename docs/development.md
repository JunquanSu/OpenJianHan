# Developer guide: reading, debugging and validating the solver

Start with [the numerical conventions](numerical_conventions.md), then follow
one mode through construction and evaluation. The [native interface
guide](native_interfaces.md) describes supported features, buffer layouts and
ownership. The [performance report](cross_language_performance.md) describes
the measured workloads and their limitations.

## Repository layout

| Location | Responsibility | Useful starting point |
|---|---|---|
| `src/JiangHan.jl` | Julia exports and dependency order | Module include list |
| `src/series.jl` | Truncated polynomial arithmetic and ODE recurrences | `series_value`, `ode_series` |
| `src/analyticity.jl` | Independent real/imaginary CR probes | `cauchy_riemann_check` |
| `src/angular.jl` | Angular eigenvalues, eigenfunctions and derivatives | `angular_mode` |
| `src/radial_series.jl` | Mode parameters, boundary expansions, coordinate transforms | `TeukolskyMode`, `horizon_series`, `infinity_series` |
| `src/high_frequency.jl` | Turning points and WKB expansions | `wkb_local` |
| `src/low_frequency.jl` | MST minimal solutions and Tricomi U | `low_frequency_series` |
| `src/solver.jl` | Continuation, matching, cache lookup and physical evaluation | `solve_radial`, `continue_path`, `radial`, `radial!` |
| `src/lateral.jl` | Two-bank precision guard, stable infinity seeds and component acceptance | `guarded_radial`, `lateral_horizon_series` |
| `src/diagnostics.jl` | ODE residuals, Wronskians, Green functions and mode searches | `radial_residual`, `wronskian_condition` |
| `native/include/jianghan.h` | Shared public C ABI and buffer contracts | `jh_create`, `jh_eval_batch` |
| `native/cpp/` | Independent C++ numerical core and ABI adapter | [C++ module map](../native/cpp/README.md) |
| `native/rust/` | Independent Rust numerical core and ABI adapter | [Rust module map](../native/rust/README.md) |
| `bindings/python/jianghan.py` | ctypes ownership, array validation and Python API | `Library`, `Solution` |
| `bindings/julia/JiangHanNative.jl` | Julia ccall adapter and handle lifetime | `NativeLibrary`, `NativeSolution` |
| `test/`, `native/test_*.{py,jl}` | Numerical, CR, ownership and interoperability checks | Named test sets and mode IDs |
| `native/testdata/` | Frozen mode, state and high-precision amplitude references | `modes.csv` identifies each test mode |
| `examples/`, `validation/` | Usage, diagnostics, benchmarks and external comparisons | `examples/debug_mode.jl` |
| `docs/benchmarks/`, `docs/assets/` | Retained measurement records and figures | Historical evidence; not generated source |
| `output/`, `tmp/`, `native/build/` | Local results, scratch files and build products | Ignored by version control |

The Julia package is the full research implementation, including BigFloat and
MST/Tricomi U. The native cores expose Float64 values and select their own
multiprecision path near the imaginary axis. Each core owns its numerical work.
The bindings marshal buffers and implement mode searches; the additive native
Green API preserves internal exponent range before returning a Float64 value.

## Follow one solve

1. Validate `(s, l, m, a, omega)` and obtain the angular separation constant.
   Supplying `lambda` skips the angular solve and is useful when isolating a
   radial issue.
2. Build four local bases: horizon-in, horizon-out, infinity-in and infinity-out.
   Boundary seeds must satisfy truncation/residual checks and independent CR
   checks.
3. Continue each basis to the matching point. At high frequency, try a WKB
   patch; otherwise use an ordinary Taylor patch. Acceptance includes local
   error, ODE and CR checks. A rejected candidate causes a smaller step, Taylor
   fallback, a new seed or an explicit convergence error.
4. Match the bases, calculate connection coefficients and retain local patches.
   Stable direct physical paths avoid evaluating an ill-conditioned linear
   combination at every query.
5. Evaluate a cached local expression and transform derivatives to physical
   radius. A real-path interval index accelerates lookup. A cache miss can
   require temporary continuation, which must also pass CR checks.

Construction and evaluation are separate for a reason: construct a solution
once and reuse it across radii. Python callers should use `evaluate_batch` when
measuring the numerical kernel rather than repeated ctypes dispatch.
Pure Julia callers can reuse a `6 × N` complex matrix with
`radial!(out, solution, radii)`. The scalar `radial` entry remains useful for
following a single branch in a debugger.

## Symbols, states and invariants

The short mathematical names follow the paper; container, ownership and
control-flow names should describe their role. Consult this table before
renaming a symbol or comparing values across modules.

| Symbol or object | Meaning |
|---|---|
| `s`, `l`, `m` | Spin weight and angular mode indices |
| `a`, `omega` | Dimensionless Kerr spin and complex frequency, with `G=c=M=1` |
| `c` in angular code | Spheroidicity `a*omega` |
| `lambda` | Radial separation constant `A + c² - 2mc` |
| `kappa` | `sqrt((1-a)*(1+a))`; this factored form matters near extremality |
| `r_plus`, `r_minus` | Horizon radii `1+kappa`, `1-kappa` |
| `x` in radial code | `(r_plus-r)/(2*kappa)`; the real exterior has `x < 0` |
| `x` in angular code | `cos(theta)`; angular derivatives use this coordinate |
| `epsilon`, `tau` | `2*omega`, `(epsilon-m*a)/kappa` |
| `P`, `R` | Transformed radial function and physical radial function, `R=T*P` |
| Local state | `(value, first derivative, second derivative)` in its local coordinate |
| Public radial state | `(R, dR/dr, d²R/dr²)` |
| Polynomial storage | Ascending powers; Julia index 1 and C++/Rust index 0 are the constant |
| `:paper` / `"paper"` | Unit leading coefficient in each local P basis |
| `:unit` / `"unit"` | Unit physical transmission amplitude for the selected solution |

The derivative Jacobian is `d/dr = -(2*kappa)^(-1) d/dx`. Keep this sign and
scale when comparing local and public states. The physical Abel invariant is
`Delta^(s+1)*(Rin*Rup' - Rin'*Rup) = 2im*omega*Binc*Ctrans`.

Numerical maintenance rules:

- Preserve arithmetic association and summation order unless an algorithm
  change is intentional and independently validated. Near-extremal modes and
  large phase arguments can expose differences invisible in ordinary modes.
- Preserve guarded phase arithmetic. On Apple arm64, C++ `long double` does not
  provide a wider significand than `double`.
- Keep CR samples in both real and imaginary directions. Multiplying an
  analytic derivative by `im` is not an independent imaginary-direction check.
  Do not disable CR to make a performance number smaller.
- Keep an independently differentiated second derivative for residual tests;
  deriving it from the same ODE being tested would make that test circular.
- Keep public units, normalization, output order and handle ownership stable.
  Update both bindings and interoperability tests for any deliberate ABI change.

## Debug one mode before a sweep

Run from the repository root:

```sh
julia --project=. examples/debug_mode.jl
```

Or use the REPL/editor debugger to change only the relevant parameters:

```julia
include("examples/debug_mode.jl")
sol = inspect_mode(; a=0.99, omega=10.0, radii=(2.0, 10.0, 200.0))

# Compare with Taylor continuation while keeping all CR checks.
taylor = inspect_mode(; a=0.99, omega=10.0, high_frequency=false)
```

The script separates angular initialization, reports the selected infinity
initializer, lists seed coordinates and patch counts, then prints radial
states, residuals and Wronskian conditioning. It returns the solution for
inspection. Its reads of `paths` and `seeds` are internal debugging aids, not
promises of a stable public API.

Useful Julia breakpoints are `solve_radial`, `continue_path`,
`check_local_analyticity`, `cauchy_riemann_check` and `radial`. At a rejected
continuation candidate inspect the center, proposed step, local error,
equation residual and CR acceptance ratio before changing tolerances.
`julia --check-bounds=yes --project=. test/runtests.jl` is useful after changes
to array indexing.

Build C++ with symbols without replacing release artifacts:

```sh
sh native/cpp/build.sh debug
lldb native/build/debug/test_cpp
```

Set a breakpoint at `jh_create` to debug the ABI entry, then in the continuation
or CR routine identified in the [C++ source map](../native/cpp/README.md).
Rust debug builds and native breakpoints are documented in the
[Rust guide](../native/rust/README.md). For a crash while crossing Python's
ctypes boundary, `python3 -X faulthandler bindings/python/example.py` retains
the Python call context; use LLDB for the native stack.

Both language wrappers accept an explicit library path, so the same small
reproducer can run against a debug library:

```python
lib = Library("cpp", path="native/build/debug/libjianghan_cpp.dylib")
```

```julia
lib = NativeLibrary(:cpp; path="native/build/debug/libjianghan_cpp.dylib")
```

Use `.so` on Linux. Linux build branches exist, but the recorded numerical and
performance validation is on macOS arm64.

## Interpret a failure

| Symptom | First checks |
|---|---|
| Angular solve fails | Check `c=a*omega`, valid indices and eigenvalue continuation; isolate with a frozen `lambda` |
| Seed or continuation is rejected | Inspect residual/CR values, singularity distance and step size; use a valid higher-precision input when Float64 is insufficient |
| Native and Julia results disagree | Compare the same lambda, radius, derivative coordinate and normalization; native Float64 does not use the MST initializer |
| A tiny reflection differs greatly in relative terms | Inspect `connection_condition()` and an independent high-precision amplitude before blaming the radial state |
| Wronskian deviation grows far from the hole | Inspect `wronskian_condition`; cancellation may dominate the subtraction |
| Query returns a closed-handle error | Check `with`/`finally` scope and owner lifetime; never reuse a destroyed native pointer |
| Batch results appear transposed | Python stores `(n,6)` in C order; Julia stores `(6,n)` in column-major order |
| Native crash at a raw ABI call | Check pointer validity, buffer length/alignment, library ownership and the ABI signature |
| Python scalar calls are slow | Compare batch calls using a reused output buffer, then compare the native process benchmark |

`tol` is a local acceptance target. A small residual or a passed CR check alone
does not establish a global relative error bound. Conversely, a cancellation
condition number explains loss of relative accuracy in a determinant; it does
not justify accepting an inaccurate radial state.

## Validation after an edit

Run the smallest relevant suite while developing. Before delivering a shared
numerical or ABI change, run the affected native unit tests and cross-language
tests:

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
sh native/build_all.sh
native/build/test_cpp
cargo test --release --offline --manifest-path native/rust/Cargo.toml

# Order matters: Python writes the binary output used by the Julia identity test.
python3 native/test_python.py
julia --project=. native/test_julia.jl
```

`native/test_python.py` reports backend and mode IDs for failing cases; match
that ID to `native/testdata/modes.csv`. Frozen reference files should change
only as part of an explicit, reviewed reference-generation step, not simply to
make a failing implementation pass.

For a numerical algorithm change, also run the parameter grid and independent
high-precision comparison described in [validation](validation.md). Benchmark
only after correctness passes, with release builds, warmed runtimes and one
benchmark process at a time:

```sh
sh native/run_comparison.sh
```

Retained benchmark hashes identify the sources that were measured. Readability
edits change those hashes even when results are identical; preserve the
historical records rather than relabeling them as fresh measurements.

## Formatting and review conventions

Use four spaces, UTF-8, a final newline, and blank lines between definitions
and conceptual steps. `.editorconfig` records editor defaults. Mathematical
symbols may stay short; use descriptive names for handles, caches, indices,
buffers, error estimates and pipeline stages.

Comments should explain a formula, unit, branch convention, accuracy tradeoff
or failure condition. Public docstrings should state parameter meaning, result
shape, normalization and ownership where applicable. Avoid comments that only
repeat the next assignment.

Language formatter settings live in `.JuliaFormatter.toml`, `.clang-format`,
`native/rust/rustfmt.toml` and `pyproject.toml`. Formatting tools are development
dependencies, separate from the solver's runtime dependencies. See
[`dev/README.md`](../dev/README.md) for setup and check commands.

For a numerical review, keep the mathematical change separate from a large
format-only diff where practical. Check the changed recurrence or acceptance
criterion against the convention document and an independent numerical
reference.
