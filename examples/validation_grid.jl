using JiangHan
using Printf

# Reproducible tests in the style of Figs. 2–3. Wronskians at large r can be
# cancellation limited: retain their condition numbers in the output.
out = joinpath(@__DIR__, "..", "output")
mkpath(out)
path = joinpath(out, "validation_grid.csv")
worst_residual = 0.;
worst_resolved_wronskian = 0.;
count = 0
open(path, "w") do io
    println(
        io,
        "a,omega_re,omega_im,r,residual_in,residual_up,wronskian_deviation,wronskian_condition,wkb_patches,cr_checks,cr_max_residual,cr_max_acceptance_ratio",
    )
    for a in (0., 0.7, 0.99, 0.9999), omega in (1e-4, 0.01, 0.3, 1., 10., 100., 0.4 - 0.08im)
        sol = solve_radial(-2, 2, 2, a, omega)
        cr = analyticity_report(sol)
        cr.max_acceptance_ratio <= 1 || error("Cauchy–Riemann acceptance failed")
        rp = first(horizon_radii(sol.mode))
        for r in exp.(range(log(max(2., 1.01rp)), log(200.); length = 40))
            ri = radial_residual(sol, :in, r)
            ru = radial_residual(sol, :up, r)
            wd = wronskian_deviation(sol, r)
            wc = wronskian_condition(sol, r)
            @printf(
                io,
                "%.8g,%.8g,%.8g,%.16g,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e\n",
                a,
                real(omega),
                imag(omega),
                r,
                ri,
                ru,
                wd,
                wc,
                sol.wkb_patches,
                cr.checks,
                cr.max_residual,
                cr.max_acceptance_ratio
            )
            global count += 1
            global worst_residual = max(worst_residual, ri, ru)
            if wc < 1e4
                global worst_resolved_wronskian = max(worst_resolved_wronskian, wd)
            end
            isfinite(ri) && isfinite(ru) && max(ri, ru) < 1e-8 ||
                error("radial residual failed for a=$a omega=$omega r=$r")
            wc >= 1e4 ||
                wd < 2e-8 ||
                error("well-conditioned Wronskian check failed for a=$a omega=$omega r=$r")
        end
    end
end
println("Wrote $count rows to $path")
println("Maximum radial residual: $worst_residual")
println("Maximum Wronskian deviation where condition < 1e4: $worst_resolved_wronskian")
