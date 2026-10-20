using CairoMakie, LaTeXStrings

out = normpath(joinpath(@__DIR__, "..", "..", "output"))
function read_numeric_csv(file)
    lines = readlines(file)
    rows = [parse.(Float64, split(line, ',')) for line in lines[2:end]]
    permutedims(reduce(hcat, rows))
end
data = read_numeric_csv(joinpath(out, "validation_grid.csv"))
set_theme!(
    Theme(
        fonts = (regular = "Times New Roman", bold = "Times New Roman Bold"),
        fontsize = 16,
        linewidth = 1.5,
        Axis = (
            topspinevisible = true,
            rightspinevisible = true,
            bottomspinevisible = true,
            leftspinevisible = true,
            xgridvisible = false,
            ygridvisible = false,
        ),
    ),
)
fig = Figure(size = (1100, 760))
axs = [
    Axis(
        fig[i, j],
        xscale = log10,
        yscale = log10,
        xlabel = L"r/M",
        ylabel = j == 1 ? L"\max(\varepsilon_{\mathrm{in}},\varepsilon_{\mathrm{up}})" :
                 L"|\mathcal{W}-\mathcal{W}_\infty|/|\mathcal{W}|",
    ) for i = 1:2, j = 1:2
]
frequencies = (1e-4, 0.01, 1., 10.)
colors = Makie.wong_colors()
for (row, a) in enumerate((0.7, 0.99))
    axs[row, 1].title = "a/M = $a   •   ODE residual"
    axs[row, 2].title = "a/M = $a   •   Wronskian consistency"
    for (k, w) in enumerate(frequencies)
        selection = (data[:, 1] .== a) .& (data[:, 2] .== w) .& (data[:, 3] .== 0)
        d = data[selection, :]
        label = latexstring("\\omega M = ", string(w))
        lines!(
            axs[row, 1],
            d[:, 4],
            max.(max.(d[:, 5], d[:, 6]), 1e-18);
            color = colors[k],
            label,
        )
        lines!(axs[row, 2], d[:, 4], max.(d[:, 7], 1e-18); color = colors[k], label)
    end
end
Legend(fig[3, 1:2], axs[1, 1]; orientation = :horizontal, framevisible = false)
Label(fig[0, 1:2], "JiangHan.jl validation • Float64 • s = −2, l = m = 2"; fontsize = 21)
Label(
    fig[4, 1:2],
    "Far-field Wronskians may lose digits by cancellation; CSV includes condition numbers.";
    fontsize = 14,
)
save(joinpath(out, "validation.png"), fig; px_per_unit = 1.5)
save(joinpath(out, "validation.svg"), fig)

benchfile = joinpath(out, "benchmark.csv")
if isfile(benchfile)
    b = read_numeric_csv(benchfile)
    f = Figure(size = (1100, 440))
    a1 = Axis(
        f[1, 1],
        xscale = log10,
        yscale = log10,
        xlabel = L"\omega M",
        ylabel = "Initialization (ms)",
    )
    a2 = Axis(
        f[1, 2],
        xscale = log10,
        yscale = log10,
        xlabel = L"\omega M",
        ylabel = "1000 pairs + derivatives (ms)",
    )
    for (k, a) in enumerate(unique(b[:, 1]))
        d = b[b[:, 1] .== a, :]
        lines!(a1, d[:, 2], 1000d[:, 3]; color = colors[k], label = latexstring("a/M=", a))
        lines!(a2, d[:, 2], 1000d[:, 4]; color = colors[k], label = latexstring("a/M=", a))
    end
    Legend(f[2, 1:2], a1; orientation = :horizontal, framevisible = false)
    Label(
        f[0, 1:2],
        "Measured Julia timings • JIT warmup excluded • mandatory CR checks enabled";
        fontsize = 19,
    )
    save(joinpath(out, "benchmark.png"), f; px_per_unit = 1.5)
    save(joinpath(out, "benchmark.svg"), f)
end
println("Saved validation and available benchmark figures in $out")
