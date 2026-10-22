# Read-only production comparison: no replacement of angular_eigenpair.
# Run julia --project=. validation/angular_rayleigh_probe.jl from the project root.
using JiangHan, LinearAlgebra
BLAS.set_num_threads(1)
const J = JiangHan

function endpoint_metrics(c, degree)
    elapsed = @elapsed A, v = J.angular_eigenpair(-2, 2, 2, c, degree)
    H = J.angular_matrix(-2, 2, c, degree)
    denominator = transpose(v) * v
    rayleigh = (transpose(v) * (H * v)) / denominator
    high_rayleigh = setprecision(BigFloat, 192) do
        vector = Complex{BigFloat}.(v)
        operator = J.angular_matrix(-2, 2, Complex{BigFloat}(c), degree)
        ComplexF64((transpose(vector) * (operator * vector)) / (transpose(vector) * vector))
    end
    matrix_scale = opnorm(H, Inf)
    residual = norm(H * v - rayleigh * v) / matrix_scale
    (;
        A,
        rayleigh,
        high_rayleigh,
        tail = norm(v[(end - 3):end]),
        condition = 1 / abs(denominator),
        residual,
        elapsed,
    )
end

const OUTPUT_DIRECTORY = joinpath(@__DIR__, "..", "output", "lateral_repair")
mkpath(OUTPUT_DIRECTORY)
open(joinpath(OUTPUT_DIRECTORY, "angular_rayleigh_review.csv"), "w") do io
    println(
        io,
        "c_re,c_im,degree,A_re,A_im,rayleigh_re,rayleigh_im,high_rayleigh_re,high_rayleigh_im,raw_degree_change,rayleigh_degree_change,high_rayleigh_degree_change,eigenvector_tail,bilinear_condition,matrix_residual,seconds",
    )
    for c in (7e-9 + 70im, -7e-9 + 70im)
        previous = nothing
        for degree in (154, 162, 170)
            r = endpoint_metrics(c, degree)
            changes =
                isnothing(previous) ? (NaN, NaN, NaN) :
                (
                    abs(r.A - previous.A) / max(1, abs(r.A)),
                    abs(r.rayleigh - previous.rayleigh) / max(1, abs(r.rayleigh)),
                    abs(r.high_rayleigh - previous.high_rayleigh) /
                    max(1, abs(r.high_rayleigh)),
                )
            row = (
                real(c),
                imag(c),
                degree,
                real(r.A),
                imag(r.A),
                real(r.rayleigh),
                imag(r.rayleigh),
                real(r.high_rayleigh),
                imag(r.high_rayleigh),
                changes...,
                r.tail,
                r.condition,
                r.residual,
                r.elapsed,
            )
            println(io, join(row, ','))
            flush(io)
            println(
                "c=",
                c,
                " L=",
                degree,
                " changes=",
                changes,
                " condition=",
                r.condition,
                " seconds=",
                r.elapsed,
            )
            flush(stdout)
            previous = r
        end
    end
end
