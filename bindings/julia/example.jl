include(joinpath(@__DIR__, "JiangHanNative.jl"))
using .JiangHanNative
for backend in (:cpp, :rust)
    lib = NativeLibrary(backend)
    sol = solve_native(lib, -2, 2, 2, 0.7, 0.5)
    try
        rs = collect(range(2., 200.; length = 1000))
        out = Matrix{ComplexF64}(undef, 6, length(rs))
        evaluate!(out, sol, rs; normalization = :unit)
        @show backend evaluate(sol, 10.; normalization = :unit) diagnostics(sol)
    finally
        close(sol)
    end
end
