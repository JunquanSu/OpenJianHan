using JiangHan, DelimitedFiles
data = readdlm(joinpath(@__DIR__, "testdata", "modes.csv"), ',', Float64; skipstart = 1)
ids = (1, 3, 6, 7, 8, 9, 10, 11, 13, 16, 17, 18)
filename = joinpath(@__DIR__, "testdata", "amplitudes_big.csv")
open(filename, "w") do io
    names = ("Binc", "Bref", "Btrans", "Cinc", "Cref", "Ctrans")
    println(
        io,
        join(
            vcat(["id", "precision_bits"], ["$(n)_$(p)" for n in names for p in ("re", "im")]),
            ',',
        ),
    )
    for id in ids
        _, s, l, m, a, wr, wi, lr, li = data[id, :]
        setprecision(192) do
            # Exact same Float64 mode parameters and lambda as native input.
            p = TeukolskyMode(
                Int(s),
                Int(l),
                Int(m),
                BigFloat(a),
                complex(BigFloat(wr), BigFloat(wi));
                lambda = complex(BigFloat(lr), BigFloat(li)),
            )
            sol = solve_radial(
                p;
                tol = big"1e-30",
                order = 72,
                low_frequency_bits = 256,
                high_frequency = false,
            )
            amps = amplitudes(sol)
            all(isfinite, values(amps)) || error("nonfinite high precision amplitudes")
            println(
                io,
                join(
                    vcat(
                        [string(id), "192"],
                        [string(x) for z in values(amps) for x in (real(z), imag(z))],
                    ),
                    ',',
                ),
            )
            flush(io)
        end
        println("192-bit amplitude reference $id complete")
        flush(stdout)
    end
end
