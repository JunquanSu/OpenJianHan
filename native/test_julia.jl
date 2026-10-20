using JiangHan, Test, DelimitedFiles
include(joinpath(@__DIR__, "..", "bindings", "julia", "JiangHanNative.jl"))
using .JiangHanNative:
    NativeLibrary, solve_native, evaluate, evaluate!, diagnostics, derivatives
modes = readdlm(joinpath(@__DIR__, "testdata", "modes.csv"), ',', Float64; skipstart = 1)
@testset "Native Julia interfaces" begin
    for backend in (:cpp, :rust)
        lib = NativeLibrary(backend)
        @test !isempty(lib.version)
        for row in eachrow(modes)
            id, s, l, m, a, wr, wi, lr, li = row
            p = TeukolskyMode(
                Int(s),
                Int(l),
                Int(m),
                a,
                complex(wr, wi);
                lambda = complex(lr, li),
            )
            sol = solve_native(lib, p)
            ref = solve_radial(p)
            rs = [max(2., 1.01 * (1 + p.kappa)), 10., 200.]
            values = evaluate(sol, rs)
            @test size(values) == (6, 3)
            @test all(isfinite, values)
            @test diagnostics(sol).cr_max_acceptance_ratio <= 1
            out = similar(values)
            @test evaluate!(out, sol, rs) === out
            @test out == values
            for (j, r) in enumerate(rs)
                @test collect(evaluate(sol, r)) == values[:, j]
                expected = collect((radial(ref, :in, r)..., radial(ref, :up, r)...))
                @test maximum(abs.((values[:, j] .- expected) ./ expected)) < 2e-7
            end
            for branch in (:in, :up)
                got = derivatives(sol, branch, 10., 5)
                expected = radial_derivatives(ref, branch, 10., 5)
                @test maximum(abs.((got .- expected) ./ expected)) < 2e-7
            end
            @test_throws DimensionMismatch evaluate!(zeros(ComplexF64, 5, 3), sol, rs)
            @test_throws ArgumentError evaluate(sol, 10.; normalization = :bad)
            @test_throws ArgumentError derivatives(sol, :in, 10., typemax(Int))
            close(sol)
            close(sol)
            @test_throws ArgumentError evaluate(sol, 10.)
        end
    end
end

@testset "Native negative and complex low frequencies" begin
    for backend in (:cpp, :rust),
        (a, m, w) in ((0.7, 2, -0.5), (0.99, -2, -0.3), (0.9999, 2, 0.002 - 0.001im))

        p = TeukolskyMode(-2, 2, m, a, w)
        ref = solve_radial(p)
        sol = solve_native(NativeLibrary(backend), p)
        try
            @test diagnostics(sol).cr_max_acceptance_ratio <= 1
            for r in (2., 10., 200.)
                actual = collect(evaluate(sol, r))
                expected = collect((radial(ref, :in, r)..., radial(ref, :up, r)...))
                @test all(isfinite, actual)
                @test maximum(abs.((actual .- expected) ./ expected)) < 2e-7
            end
        finally
            close(sol)
        end
    end
end

# Python writes the very same inputs and interleaved output layout. Compare
# bits, not just tolerances, to isolate call mechanism from numerical method.
reference =
    readdlm(joinpath(@__DIR__, "testdata", "reference.csv"), ',', Float64; skipstart = 1)
@testset "Python versus Julia call identity" begin
    for backend in (:cpp, :rust)
        file = joinpath(@__DIR__, "..", "output", "$(backend)_python_values.bin")
        @test isfile(file)
        expected = reshape(reinterpret(ComplexF64, read(file)), 6, :)
        lib = NativeLibrary(backend)
        column = 0
        for row in eachrow(modes)
            id, s, l, m, a, wr, wi, lr, li = row
            p = TeukolskyMode(
                Int(s),
                Int(l),
                Int(m),
                a,
                complex(wr, wi);
                lambda = complex(lr, li),
            )
            sol = solve_native(lib, p)
            rs = reference[reference[:, 1] .== id, 2]
            actual = evaluate(sol, rs)
            wanted = expected[:, (column + 1):(column + length(rs))]
            @test reinterpret(UInt64, vec(actual)) == reinterpret(UInt64, vec(wanted))
            column += length(rs)
            close(sol)
        end
        @test column == size(expected, 2)
    end
end
