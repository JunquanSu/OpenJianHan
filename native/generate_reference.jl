using JiangHan, Printf
out = joinpath(@__DIR__, "testdata");
mkpath(out)
# This reference is independent of both native implementations. Preserve the
# generated values so integration tests need no Julia installation.
modes = [
    (-2, 2, 2, a, complex(w)) for a in (0., 0.7, 0.99, 0.9999) for
    w in (1e-4, 0.01, 1., 10., 100.)
]
append!(modes, [(-2, 2, 2, a, 0.4 - 0.08im) for a in (0.7, 0.99, 0.9999)])
append!(modes, [(s, max(abs(s), 1), 1, 0.7, 0.3 + 0im) for s in (-1, 0, 1, 2)])
open(joinpath(out, "modes.csv"), "w") do mi
    open(joinpath(out, "reference.csv"), "w") do ri
        println(mi, "id,s,l,m,a,omega_re,omega_im,lambda_re,lambda_im")
        println(
            ri,
            join(
                vcat(
                    ["id", "r"],
                    [
                        "$(b)_$(d)_$(part)" for b in ("in", "up") for d = 0:2 for
                        part in ("re", "im")
                    ],
                    [
                        "$(name)_$(part)" for
                        name in ("Binc", "Bref", "Btrans", "Cinc", "Cref", "Ctrans") for
                        part in ("re", "im")
                    ],
                ),
                ',',
            ),
        )
        for (id, (s, l, m, a, w)) in enumerate(modes)
            p = TeukolskyMode(s, l, m, a, w)
            sol = solve_radial(p)
            println(
                mi,
                join((id, s, l, m, a, real(w), imag(w), real(p.lambda), imag(p.lambda)), ','),
            )
            amp = amplitudes(sol)
            rp = first(horizon_radii(p))
            for r in unique((max(2., 1.01rp), 2rp, 10., 20rp, 200.))
                states = (radial(sol, :in, r)..., radial(sol, :up, r)..., values(amp)...)
                all(isfinite, states) || error("nonfinite reference")
                println(
                    ri,
                    join(
                        vcat([id, r], reduce(vcat, ([real(z), imag(z)] for z in states))),
                        ',',
                    ),
                )
            end
            flush(mi)
            flush(ri)
            println("reference $id: a=$a omega=$w s=$s")
            flush(stdout)
        end
    end
end
