using JiangHan, Printf
out = normpath(joinpath(@__DIR__, "..", "output"));
mkpath(out)
low_only = "--low-only" in ARGS
filename = low_only ? "precision_comparison_low.csv" : "precision_comparison.csv"
frequencies = low_only ? (1e-4,) : (1e-4, 0.4 - 0.08im, 100.)
open(joinpath(out, filename), "w") do io
    println(io, "a,omega_re,omega_im,r,relative_in,relative_up,big_residual,big_wronskian")
    for a in (0.7, 0.99, 0.9999), ω in frequencies
        # Identical binary input parameters for both precision levels.
        low = solve_radial(-2, 2, 2, a, ω)
        setprecision(192) do
            p = TeukolskyMode(
                -2,
                2,
                2,
                BigFloat(a),
                Complex{BigFloat}(ω);
                angular_tol = big"1e-38",
            )
            # Taylor-only reference also makes this a cross-method check of the
            # Float64 high-frequency WKB patches. Twelve-term WKB candidates
            # are expensive to repeatedly reject at a 1e-30 tolerance.
            high = solve_radial(
                p;
                tol = big"1e-30",
                order = 72,
                low_frequency_bits = 256,
                high_frequency = false,
            )
            for r in (2., 10., 200.)
                ri = abs(radial(low, :in, r)[1] / radial(high, :in, BigFloat(r))[1] - 1)
                ru = abs(radial(low, :up, r)[1] / radial(high, :up, BigFloat(r))[1] - 1)
                res = max(
                    radial_residual(high, :in, BigFloat(r)),
                    radial_residual(high, :up, BigFloat(r)),
                )
                wd = wronskian_deviation(high, BigFloat(r))
                all(isfinite, (ri, ru, res, wd)) || error("nonfinite precision comparison")
                max(ri, ru) < 1e-7 || error("Float64/BigFloat disagreement: $((a,ω,r,ri,ru))")
                abs(ω) == 1e-4 &&
                    max(ri, ru) >= 1e-9 &&
                    error("low-frequency stability regression: $((a,r,ri,ru))")
                @printf(
                    io,
                    "%.8g,%.8g,%.8g,%.8g,%.8e,%.8e,%.8e,%.8e\n",
                    a,
                    real(ω),
                    imag(ω),
                    r,
                    ri,
                    ru,
                    res,
                    wd
                )
                flush(io)
            end
        end
        println("Precision comparison completed: a=$a omega=$ω")
        flush(stdout)
    end
end
