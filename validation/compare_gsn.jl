using JiangHan, GeneralizedSasakiNakamura
using Printf
out = normpath(joinpath(@__DIR__, "..", "output"));
mkpath(out)
open(joinpath(out, "gsn_comparison.csv"), "w") do io
    println(io, "a,omega,r,relative_in,relative_up,relative_Binc,relative_Bref")
    for (a, w) in ((0., 0.3), (0.7, 0.5), (0.99, 1.))
        jh = solve_radial(-2, 2, 2, a, w)
        # Keep the optional SciML solver behind an inference barrier: specializing
        # this entire comparison loop through its nested solver return types is
        # unnecessarily expensive on Julia 1.11.
        rin, rup = Base.invokelatest(
            Teukolsky_radial,
            -2,
            2,
            2,
            a,
            w;
            tolerance = 1e-12,
            method = "linear",
        )
        amp = amplitudes(jh; normalization = :unit)
        bi = abs(amp.Binc / rin.incidence_amplitude - 1)
        br = abs(amp.Bref / rin.reflection_amplitude - 1)
        all(isfinite, (bi, br)) && max(bi, br) < 2e-6 ||
            error("independent GSN amplitude disagreement: $((a,w,bi,br))")
        for r in (3., 5., 10., 30.)
            ri = abs(radial(jh, :in, r; normalization = :unit)[1] / rin(r) - 1)
            ru = abs(radial(jh, :up, r; normalization = :unit)[1] / rup(r) - 1)
            @printf(io, "%.6g,%.6g,%.6g,%.8e,%.8e,%.8e,%.8e\n", a, w, r, ri, ru, bi, br)
            # Independent GSN integration has its own finite-boundary error.
            max(ri, ru) < 2e-6 || error("independent GSN disagreement: $((a,w,r,ri,ru))")
        end
        flush(io)
        println("GSN comparison completed: a=$a omega=$w")
        flush(stdout)
    end
end
println("Independent GSN comparison passed.")
