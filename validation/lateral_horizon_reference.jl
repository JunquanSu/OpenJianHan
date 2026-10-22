# Independent horizon-bank reference: vary precision, order, and germ anchor.
using JiangHan
const J = JiangHan
mkpath("output/lateral_repair")
open("output/lateral_repair/horizon_reference.csv", "w") do io
    println(io, "epsilon,sigma,bits,anchor,r,component,re,im,cr_ratio")
    for sigma in (0.1, 1.0, 5.0, 10.0, 30.0, 100.0),
        epsilon in (-1e-6, 1e-6),
        bits in (384, 512)

        setprecision(bits) do
            p = TeukolskyMode(
                -2,
                2,
                2,
                BigFloat(0.7),
                Complex{BigFloat}(complex(epsilon, -sigma));
                lambda = big"4",
            )
            anchor = bits == 384 ? big"-0.7" : big"-0.75"
            h = horizon_series(p, :in; order = bits == 384 ? 1536 : 2048, tol = big"1e-60")
            initial = series_value(h, complex(anchor))
            cr = J.check_local_analyticity(
                p,
                z -> series_value(h, z),
                complex(anchor),
                initial,
                big"0.05";
                tol = big"1e-35",
                scalar = z -> J.series_scalar(h, z),
            )
            cr.passed || error("horizon germ CR failed")
            for r in (3.0, 5.0, 10.0)
                x = complex(J.xcoordinate(p, BigFloat(r)))
                path, st, _, checks = J.continue_path(
                    p,
                    complex(anchor),
                    initial,
                    x;
                    tol = big"1e-50",
                    order = 80,
                    high_frequency = false,
                    cr_tol = big"1e-35",
                )
                state = isempty(path) ? initial : J.patch_value(p, last(path), x)
                physical = J.to_radial(p, x, state)
                for j = 1:3
                    println(
                        io,
                        join(
                            (
                                epsilon,
                                sigma,
                                bits,
                                anchor,
                                r,
                                j,
                                real(physical[j]),
                                imag(physical[j]),
                                max(cr.acceptance_ratio, checks.max_acceptance_ratio),
                            ),
                            ',',
                        ),
                    )
                end
                flush(io)
            end
        end
    end
end
