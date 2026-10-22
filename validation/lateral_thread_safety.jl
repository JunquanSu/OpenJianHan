# Package-owned precision changes serialize across radial and angular guards.
# Run with JULIA_NUM_THREADS=2; external concurrent setprecision is unsupported.
using JiangHan, Test, LinearAlgebra
BLAS.set_num_threads(1)
Threads.nthreads() >= 2 || error("run with JULIA_NUM_THREADS=2")
original_precision = precision(BigFloat)
a = solve_radial(-2, 2, 2, 0.7, 1e-6 - 0.1im; lambda = 4)
b = solve_radial(-2, 2, 2, 0.7, 1e-6 - 30im; lambda = 4)
mode = angular_mode(-2, 2, 2, 20im)
expected_a, expected_b = radial(a, :up, 5.), radial(b, :in, 5.)
expected_s = mode(0.9; precision = :guarded)
@testset "Guard precision serialization and restoration" begin
    @test_throws ErrorException JiangHan.with_bigfloat_precision(80) do
        error("intentional precision restoration probe")
    end
    @test precision(BigFloat) == original_precision
    jobs = [
        Threads.@spawn(begin
            for _ = 1:3
                @assert radial(a, :up, 5.) == expected_a
                @assert radial(b, :in, 5.) == expected_b
                @assert mode(0.9; precision = :guarded) == expected_s
            end
            true
        end) for _ = 1:2
    ]
    @test all(fetch, jobs)
    @test precision(BigFloat) == original_precision
end
