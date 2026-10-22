# Selected complete API references, including Green functions whose raw R's
# cannot be represented as Float64. Lambda is fixed and identical in each API.
using JiangHan, LinearAlgebra
BLAS.set_num_threads(1)
const CASES =
    ((-1e-3, -1e-3), (-1e-6, -0.1), (1e-6, -0.1), (1e-6, 10.), (-1e-8, 100.), (1e-8, -100.))
open("output/lateral_repair/interface_reference.csv", "w") do io
    println(io, "omega_re,omega_im,kind,r,rprime,branch,component,re,im")
    function record(re, im, kind, r, rp, branch, values)
        for (j, z) in enumerate(values)
            println(io, join((re, im, kind, r, rp, branch, j, real(z), imag(z)), ','))
        end
        flush(io)
    end
    for (re, im) in CASES
        sol = solve_radial(-2, 2, 2, 0.7, complex(re, im); lambda = 4)
        for r in (3., 5.), branch in (:in, :up)
            record(re, im, "state", r, 0, branch, radial(sol, branch, r))
            record(re, im, "derivative", r, 0, branch, radial_derivatives(sol, branch, r, 4))
        end
        record(re, im, "unit_in", 5., 0, :in, radial(sol, :in, 5.; normalization = :unit))
        record(re, im, "unit_up", 5., 0, :up, radial(sol, :up, 5.; normalization = :unit))
        record(re, im, "amplitude", 0, 0, :none, values(amplitudes(sol)))
        record(re, im, "connection", 0, 0, :none, values(connection_coefficients(sol)))
        record(re, im, "determinant", 0, 0, :none, (boundary_determinant(sol),))
        for r in (3., 5., 10.)
            record(re, im, "wronskian", r, 0, :none, (wronskian(sol, r),))
        end
        record(re, im, "green", 3., 3., :none, (green_function(sol, 3., 3.),))
        if im > 0
            record(re, im, "green", 10., 10., :none, (green_function(sol, 10., 10.),))
        end
    end
end
