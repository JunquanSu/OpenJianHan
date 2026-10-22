# Serial warm benchmark. Run after all numerical validation jobs have stopped.
using JiangHan, Statistics, LinearAlgebra, Libdl
include(joinpath(@__DIR__, "..", "bindings", "julia", "JiangHanNative.jl"))
const Native = JiangHanNative
BLAS.set_num_threads(1)
samples = isempty(ARGS) ? 3 : parse(Int, ARGS[1])
samples >= 3 || error("at least three samples required")
directory = joinpath(@__DIR__, "..", "output", "lateral_repair")

function measure(f, samples; cleanup = nothing)
    value = f()
    isnothing(cleanup) || cleanup(value)
    times, checksum = Float64[], 0.
    GC.gc()
    for _ = 1:samples
        start = time_ns()
        value = f()
        push!(times, (time_ns() - start) / 1e9)
        if isnothing(cleanup)
            checksum += value
        else
            cleanup(value)
        end
    end
    (median(times), minimum(times), maximum(times), checksum)
end

open(joinpath(directory, "benchmark_julia.csv"), "w") do output
    println(
        output,
        "backend,caller,omega_re,omega_im,operation,n,samples,median_seconds,min_seconds,max_seconds,checksum",
    )
    for backend in (:julia, :cpp, :rust)
        library = backend == :julia ? nothing : Native.NativeLibrary(backend)
        for omega in (1e-6 - 0.001im, 1e-6 + 10im)
            mode = TeukolskyMode(-2, 2, 2, 0.7, omega; lambda = 4)
            create =
                backend == :julia ? () -> solve_radial(mode) :
                () -> Native.solve_native(library, mode)
            sol = create()
            radii, out = [3., 5.], Matrix{ComplexF64}(undef, 6, 2)
            cleanup = backend == :julia ? _ -> nothing : close
            scalar = if backend == :julia
                () -> sum(
                    real(z) + imag(z) for r in radii for branch in (:in, :up) for
                    z in radial(sol, branch, r)
                )
            else
                () -> sum(real(z) + imag(z) for r in radii for z in Native.evaluate(sol, r))
            end
            batch =
                () -> begin
                    backend == :julia ? radial!(out, sol, radii) : Native.evaluate!(out, sol, radii)
                    sum(real, out) + sum(imag, out)
                end
            try
                isapprox(scalar(), batch(); rtol = 1e-12, atol = 0) ||
                    error("query checksums disagree")
                for (operation, routine, dispose) in (
                    ("init", create, cleanup),
                    ("scalar_2", scalar, nothing),
                    ("batch_2", batch, nothing),
                )
                    timing = measure(routine, samples; cleanup = dispose)
                    println(
                        output,
                        join(
                            (
                                backend,
                                backend == :julia ? "julia_direct" : "julia_ccall",
                                real(omega),
                                imag(omega),
                                operation,
                                operation == "init" ? 0 : 2,
                                samples,
                                timing...,
                            ),
                            ',',
                        ),
                    )
                    flush(output)
                end
            finally
                cleanup(sol)
            end
        end
    end
end
