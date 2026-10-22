# Reproduce with Julia 1.11+: julia --project=. validation/angular_lateral_repair.jl
# Independent references use a smaller spectral matrix, more precision, and
# analytic first/second Jacobi derivatives rather than the spheroidal ODE.
using JiangHan
using LinearAlgebra
using Test

const JH = JiangHan
const OUTPUT = joinpath(@__DIR__, "..", "output", "lateral_repair")
mkpath(OUTPUT)
BLAS.set_num_threads(1)

function reference_mode(mode, degree, bits)
    setprecision(BigFloat, bits) do
        c = Complex{BigFloat}(mode.c)
        A = Complex{BigFloat}(mode.A)
        n = degree - mode.lmin + 1
        vector = Complex{BigFloat}.(mode.coefficients[1:n])
        vector /= norm(vector)
        H = JH.angular_matrix(mode.s, mode.m, c, degree)
        for _ = 1:12
            residual = H * vector - A * vector
            norm(residual) < big"1e-70" && break
            correction = [H - A * I -vector; vector' zero(A)] \ vcat(-residual, zero(A))
            vector += correction[1:n]
            A += correction[end]
            vector /= norm(vector)
        end
        @test norm(H * vector - A * vector) < big"1e-65"
        anchor = argmax(abs.(mode.coefficients))
        target = Complex{BigFloat}(mode.coefficients[anchor])
        vector *= (target / abs(target)) * conj(vector[anchor]) / abs(vector[anchor])
        AngularMode{BigFloat}(
            mode.s,
            mode.l,
            mode.m,
            c,
            A,
            A + c * c - 2mode.m * c,
            vector,
            mode.lmin,
            zero(BigFloat),
        )
    end
end

function jacobi_reference(mode, x)
    setprecision(BigFloat, 320) do
        x = BigFloat(x)
        α, β = abs(mode.m + mode.s), abs(mode.m - mode.s)
        weight = (1 - x) ^ (BigFloat(α) / 2) * (1 + x) ^ (BigFloat(β) / 2)
        logarithmic = -α / (2(1 - x)) + β / (2(1 + x))
        logarithmic_prime = -α / (2(1 - x) ^ 2) - β / (2(1 + x) ^ 2)
        state = zeros(Complex{BigFloat}, 3)
        for j in eachindex(mode.coefficients)
            n = mode.lmin + j - 1 - max(abs(mode.s), abs(mode.m))
            normalization = sqrt(
                BigFloat((2n + α + β + 1) * factorial(big(n)) * factorial(big(n + α + β))) /
                BigFloat(big(2) ^ (α + β + 1) * factorial(big(n + α)) * factorial(big(n + β))),
            )
            p = JH.jacobi(n, α, β, x)
            dp = BigFloat(n + α + β + 1) / 2 * JH.jacobi(n - 1, α + 1, β + 1, x)
            d2p =
                BigFloat((n + α + β + 1) * (n + α + β + 2)) / 4 *
                JH.jacobi(n - 2, α + 2, β + 2, x)
            factor = mode.coefficients[j] * normalization * weight
            state[1] += factor * p
            state[2] += factor * (dp + logarithmic * p)
            state[3] +=
                factor * (d2p + 2logarithmic * dp + (logarithmic ^ 2 + logarithmic_prime) * p)
        end
        state
    end
end

function native_sum(mode, x)
    sum(
        mode.coefficients[j] * spherical(mode.s, mode.lmin + j - 1, mode.m, x) for
        j in eachindex(mode.coefficients)
    )
end

@testset "Angular ordinary path and explicit error controls" begin
    native_count = 0
    for c in (0.0, 0.35, 2.0, 0.3 - 0.2im), x in (-0.7, 0.23, 0.8)
        mode = angular_mode(-2, 2, 2, c)
        data = JH.protected_angular_data(mode, x, 0)
        native_count += !data.guarded
        @test mode(x) ≈ native_sum(mode, x) rtol = 2e-13
        @test mode(x; precision = :native) == native_sum(mode, x)
        @test mode(x; precision = :guarded) ≈ mode(x) rtol = 2e-13
        @test angular_residual(mode, x) < 2e-11
    end
    @test native_count >= 11
    mode = angular_mode(-2, 2, 2, 0.35)
    @test_throws ArgumentError mode(0.2; precision = :invalid)
    @test_throws ArgumentError mode(0.2; rtol = -1)
    @test_throws ArgumentError mode(0.2; rtol = 0, atol = 0)
    @test_throws DomainError mode(NaN)
    @test_throws DomainError mode(1.01)
    @test_throws ConvergenceError mode(0.2; precision = :guarded, max_precision = 192)
    @test_throws ConvergenceError mode(
        0.2;
        precision = :guarded,
        max_degree = length(mode.coefficients) + mode.lmin - 1,
    )
    @test_throws ConvergenceError mode(
        0.2;
        precision = :guarded,
        rtol = 1e-30,
        max_precision = 256,
    )
end

@testset "Exact angular zeros and mixed tolerance" begin
    odd = angular_mode(0, 1, 0, 0.0)
    @test odd(0.0; precision = :guarded, rtol = 0, atol = 1e-30) == 0
    mode = angular_mode(-2, 2, 2, 0.35)
    @test mode(-1.0; precision = :guarded, max_precision = 64) == 0
end

@testset "Supplied angular sheet and phase are preserved" begin
    c = 0.3303725112717559 + 2.95209813482528im
    first = angular_mode(-2, 2, 2, c)
    second = angular_mode(-2, 3, 2, c)
    # A mode carried around the EP can have the original label but the other
    # endpoint eigenpair. Guarded evaluation must follow the stored eigenpair.
    continued = AngularMode(
        second.s,
        first.l,
        second.m,
        second.c,
        second.A,
        second.lambda,
        copy(second.coefficients),
        second.lmin,
        second.error,
    )
    phase = cis(0.73)
    rotated = AngularMode(
        continued.s,
        continued.l,
        continued.m,
        continued.c,
        continued.A,
        continued.lambda,
        phase .* continued.coefficients,
        continued.lmin,
        continued.error,
    )
    x = 0.23
    expected = second(x; precision = :guarded)
    @test continued(x; precision = :guarded) ≈ expected rtol = 2e-13
    @test abs(expected - first(x; precision = :guarded)) > 0.1
    @test rotated(x; precision = :guarded) ≈ phase * expected rtol = 2e-13
end

if !("--smoke-only" in ARGS)
    @testset "Large imaginary parameters on both lateral sides" begin
        frequencies = "--quick" in ARGS ? (100.0,) : (-100.0, 100.0)
        open(joinpath(OUTPUT, "angular_lateral_repair.csv"), "w") do io
            println(
                io,
                "c_re,c_im,x,component,native_abs_error,repaired_abs_error,repaired_relative_error,reference_abs_value,reference_degree_relative_difference,guard_estimated_error,guard_bits,guard_degree",
            )
            for imaginary in frequencies, side in (-1.0, 1.0)
                c = side * 1e-6 + imaginary * im
                println("Checking angular lateral point c=", c)
                flush(stdout)
                mode = angular_mode(-2, 2, 2, c)
                smaller = reference_mode(mode, 160, 320)
                reference = reference_mode(mode, 192, 320)
                for x in (0.8, 0.9)
                    expected = jacobi_reference(reference, x)
                    smaller_state = jacobi_reference(smaller, x)
                    native = angular_derivatives(mode, x, 2; precision = :native)
                    data = JH.protected_angular_data(mode, x, 2)
                    repaired = data.values
                    @test data.guarded
                    @test eltype(repaired) === ComplexF64
                    for component = 1:3
                        reference_difference =
                            abs(smaller_state[component] - expected[component]) /
                            abs(expected[component])
                        discrepancy = abs(repaired[component] - expected[component])
                        @test reference_difference < big"1e-20"
                        @test discrepancy < 2e-13 * abs(expected[component])
                        @test data.errors[component] <= 2e-13 * abs(repaired[component])
                        println(
                            io,
                            join(
                                (
                                    real(c),
                                    imag(c),
                                    x,
                                    component,
                                    abs(native[component] - expected[component]),
                                    discrepancy,
                                    discrepancy / abs(expected[component]),
                                    abs(expected[component]),
                                    reference_difference,
                                    data.errors[component],
                                    data.bits,
                                    data.degree,
                                ),
                                ',',
                            ),
                        )
                        flush(io)
                    end
                    @test mode(x) ≈ expected[1] rtol = 2e-13
                    @test angular_residual(mode, x) < 2e-12
                end
            end
        end
    end
end
