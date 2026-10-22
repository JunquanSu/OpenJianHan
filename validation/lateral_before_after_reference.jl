# Exact archived lambda values distinguish radial repair from angular changes.
using JiangHan, DelimitedFiles
input = readdlm("output/lateral_repair/before_after_inputs.csv", ',', Float64; skipstart = 1)
open("output/lateral_repair/before_after_reference.csv", "w") do io
    println(io, "omega_re,omega_im,lambda_re,lambda_im,r,component,re,im")
    for row in eachrow(input)
        re, im, lr, li = row
        sol = solve_radial(-2, 2, 2, 0.7, complex(re, im); lambda = complex(lr, li))
        for r in (3., 5., 10.)
            state = (radial(sol, :in, r)..., radial(sol, :up, r)...)
            for (j, value) in enumerate(state)
                println(io, join((re, im, lr, li, r, j, real(value), imag(value)), ','))
            end
        end
        flush(io)
    end
end
