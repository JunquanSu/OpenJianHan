using JiangHan, Statistics, DelimitedFiles
include(joinpath(@__DIR__, "..", "bindings", "julia", "JiangHanNative.jl"))
using .JiangHanNative: NativeLibrary, solve_native, evaluate, evaluate!, diagnostics
samples = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 10
samples >= 2 || error("samples must be >=2")
backends = "--julia-only" in ARGS ? (:julia,) : (:julia, :cpp, :rust)
modes =
    readdlm(joinpath(@__DIR__, "testdata", "modes.csv"), ',', Float64; skipstart = 1)[1:20, :]

# Sum real and imaginary parts separately, retaining all six complex outputs.
function evaluate_julia(sol, rs)
    total = 0.
    for r in rs
        a = radial(sol, :in, r)
        b = radial(sol, :up, r)
        for z in (a..., b...)
            total += real(z) + imag(z)
        end
    end
    total
end

# The fallback lets this same driver measure the frozen pre-optimization source.
# It materializes and consumes the identical six outputs in the identical layout.
function evaluate_julia_batch(sol, rs, out)
    @static if isdefined(JiangHan, :radial!)
        radial!(out, sol, rs)
    else
        for (column, r) in enumerate(rs)
            incoming = radial(sol, :in, r)
            outgoing = radial(sol, :up, r)
            for component = 1:3
                out[component, column] = incoming[component]
                out[component + 3, column] = outgoing[component]
            end
        end
    end
    sum(real, out) + sum(imag, out)
end
function evaluate_native(sol, rs)
    total = 0.
    for r in rs, z in evaluate(sol, r)
        total += real(z) + imag(z)
    end
    total
end
function evaluate_native_batch(sol, rs, out)
    evaluate!(out, sol, rs)
    sum(real, out) + sum(imag, out)
end

function measure(f, samples; cleanup = nothing)
    value = f()
    isnothing(cleanup) || cleanup(value)
    times = Float64[]
    checksum = 0.
    for _ = 1:samples
        t = time_ns()
        value = f()
        elapsed = (time_ns() - t) / 1e9
        push!(times, elapsed)
        if isnothing(cleanup)
            checksum += value
        else
            cleanup(value)
        end
    end
    median(times), minimum(times), maximum(times), checksum
end
println(
    "backend,caller,operation,mode_id,a,omega_re,omega_im,n,samples,median_seconds,min_seconds,max_seconds,checksum,cr_checks,cr_ratio",
)
for backend in backends
    lib = backend == :julia ? nothing : NativeLibrary(backend)
    for row in eachrow(modes)
        id, s, l, m, a, wr, wi, lr, li = row
        p = TeukolskyMode(Int(s), Int(l), Int(m), a, complex(wr, wi); lambda = complex(lr, li))
        create = backend == :julia ? () -> solve_radial(p) : () -> solve_native(lib, p)
        create_full =
            backend == :julia ? () -> solve_radial(Int(s), Int(l), Int(m), a, complex(wr, wi)) :
            () -> solve_native(lib, Int(s), Int(l), Int(m), a, complex(wr, wi))
        sol = create()
        rs = collect(range(2(1 + p.kappa), 20(1 + p.kappa); length = 1000))
        out = Matrix{ComplexF64}(undef, 6, length(rs))
        if backend == :julia
            diag = analyticity_report(sol)
            checks = diag.checks
            ratio = diag.max_acceptance_ratio
            routines = (
                ("scalar_1000", () -> evaluate_julia(sol, rs)),
                ("batch_1000", () -> evaluate_julia_batch(sol, rs, out)),
            )
        else
            diag = diagnostics(sol)
            checks = diag.cr_checks
            ratio = diag.cr_max_acceptance_ratio
            routines = (
                ("scalar_1000", () -> evaluate_native(sol, rs)),
                ("batch_1000", () -> evaluate_native_batch(sol, rs, out)),
            )
        end
        caller = backend == :julia ? "julia_direct" : "julia_ccall"
        cleanup = backend == :julia ? _ -> nothing : close
        GC.gc()
        timing = measure(create, samples; cleanup)
        println(
            join(
                (
                    backend,
                    caller,
                    "init",
                    Int(id),
                    a,
                    wr,
                    wi,
                    0,
                    samples,
                    timing...,
                    checks,
                    ratio,
                ),
                ',',
            ),
        )
        timing = measure(create_full, samples; cleanup)
        println(
            join(
                (
                    backend,
                    caller,
                    "init_full",
                    Int(id),
                    a,
                    wr,
                    wi,
                    0,
                    samples,
                    timing...,
                    checks,
                    ratio,
                ),
                ',',
            ),
        )
        for (operation, routine) in routines
            timing = measure(routine, samples)
            isfinite(timing[4]) || error("nonfinite checksum")
            println(
                join(
                    (
                        backend,
                        caller,
                        operation,
                        Int(id),
                        a,
                        wr,
                        wi,
                        1000,
                        samples,
                        timing...,
                        checks,
                        ratio,
                    ),
                    ',',
                ),
            )
        end
        backend == :julia || close(sol)
        flush(stdout)
    end
end
