using CairoMakie, LaTeXStrings
# Optional first argument selects an archived benchmark directory.
out = isempty(ARGS) ? normpath(joinpath(@__DIR__, "..", "..", "output")) : abspath(ARGS[1])
function rows(file)
    lines = readlines(file)
    names = split(first(lines), ',')
    [Dict(zip(names, split(line, ','))) for line in lines[2:end]]
end
data = rows(joinpath(out, "language_comparison.csv"))
sample_counts = unique(parse(Int, row["samples"]) for row in data)
length(sample_counts) == 1 || error("the main figure requires a common sample count")
samples = only(sample_counts)
function selection(backend, caller, operation; a = 0.7)
    d = filter(
        r ->
            r["backend"] == backend &&
            r["caller"] == caller &&
            r["operation"] == operation &&
            parse(Float64, r["a"]) == a,
        data,
    )
    sort!(d; by = r -> parse(Float64, r["omega_re"]))
end
set_theme!(
    Theme(
        fonts = (regular = "Times New Roman", bold = "Times New Roman Bold"),
        fontsize = 17,
        linewidth = 2,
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
f = Figure(size = (1180, 900))
ax1 = Axis(
    f[1, 1],
    xscale = log10,
    yscale = log10,
    xlabel = L"\omega M",
    ylabel = "Initialization incl. angular solve (ms)",
    title = "(a) Fresh initialization",
)
ax2 = Axis(
    f[1, 2],
    xscale = log10,
    yscale = log10,
    xlabel = L"\omega M",
    ylabel = "1000 pairs + first/second derivatives (ms)",
    title = "(b) Warm evaluation",
)
cols = Makie.wong_colors()
for (k, (backend, caller, operation, label)) in enumerate((
    ("julia", "julia_direct", "batch_1000", "Julia"),
    ("cpp", "native_c_abi", "batch_1000", "C++"),
    ("rust", "native_c_abi", "batch_1000", "Rust"),
))
    initrows = selection(backend, caller, "init_full")
    queryrows = selection(backend, caller, operation)
    for (axis, selected) in ((ax1, initrows), (ax2, queryrows))
        medians = [1000parse(Float64, row["median_seconds"]) for row in selected]
        minima = [1000parse(Float64, row["min_seconds"]) for row in selected]
        maxima = [1000parse(Float64, row["max_seconds"]) for row in selected]
        errorbars!(
            axis,
            [parse(Float64, row["omega_re"]) for row in selected],
            medians,
            medians .- minima,
            maxima .- medians;
            color = (cols[k], 0.45),
            whiskerwidth = 5,
            linewidth = 1,
        )
    end
    scatterlines!(
        ax1,
        [parse(Float64, r["omega_re"]) for r in initrows],
        [1000parse(Float64, r["median_seconds"]) for r in initrows];
        color = cols[k],
        label,
        markersize = 8,
    )
    scatterlines!(
        ax2,
        [parse(Float64, r["omega_re"]) for r in queryrows],
        [1000parse(Float64, r["median_seconds"]) for r in queryrows];
        color = cols[k],
        label,
        markersize = 8,
    )
end
scatterlines!(
    ax1,
    [1e-4, 0.01, 1.],
    [0.0328, 0.0375, 0.0495];
    color = :gray,
    marker = :diamond,
    linestyle = :dash,
    label = "Paper: other hardware",
)
hlines!(ax2, [0.2, 1.]; color = (:gray, 0.6), linestyle = :dash, label = "Paper Figure 4 range")
Legend(f[2, 1], ax1; orientation = :horizontal, nbanks = 2, framevisible = false)
Legend(f[2, 2], ax2; orientation = :horizontal, nbanks = 2, framevisible = false)
labels = [
    "Native\nscalar",
    "Native\nbatch",
    "Python\nscalar",
    "Python raw\nscalar",
    "Python\nbatch",
    "Julia FFI\nscalar",
    "Julia FFI\nbatch",
]
paths = [
    ("native_c_abi", "scalar_1000"),
    ("native_c_abi", "batch_1000"),
    ("python_ctypes", "scalar_1000"),
    ("python_ctypes", "raw_scalar_1000"),
    ("python_ctypes", "batch_1000"),
    ("julia_ccall", "scalar_1000"),
    ("julia_ccall", "batch_1000"),
]
ax3 = Axis(
    f[3, 1:2],
    ylabel = "Time for 1000 points (ms)",
    yscale = log10,
    xticks = (1:7, labels),
    title = L"(c)\ \mathrm{Call\ mechanism},\ a/M=0.7,\ \omega M=1",
)
for (k, backend) in enumerate(("cpp", "rust"))
    times = Float64[]
    for (caller, operation) in paths
        row = only(
            filter(
                r -> parse(Float64, r["omega_re"]) == 1.,
                selection(backend, caller, operation),
            ),
        )
        push!(times, 1000parse(Float64, row["median_seconds"]))
    end
    barplot!(
        ax3,
        collect(1:7) .+ (k == 1 ? -0.18 : 0.18),
        times;
        color = cols[k + 1],
        width = 0.32,
        fillto = 0.05,
        label = k == 1 ? "C++" : "Rust",
    )
end
Legend(f[4, 1:2], ax3; orientation = :horizontal, framevisible = false)
Label(
    f[0, 1:2],
    "Apple M4 Pro • a = 0.7 • Float64 • CR checks enabled • median of $samples runs";
    fontsize = 21,
)
Label(
    f[5, 1:2],
    "Six complex outputs consumed; bars show observed min–max. Paper: Xeon Gold 6342, different hardware and workload.";
    fontsize = 14,
)
rowsize!(f.layout, 1, Relative(0.39))
rowsize!(f.layout, 3, Relative(0.36))
save(joinpath(out, "language_comparison.png"), f; px_per_unit = 1.5)
save(joinpath(out, "language_comparison.svg"), f)
println("Saved language_comparison.png and .svg")

# A second figure shows every real-frequency mode, including slowdowns. It uses
# the same operation before and after; new Julia batching has an explicit scalar
# materialization baseline, documented alongside the archived measurements.
speedup_file = joinpath(out, "optimization_speedups.csv")
if isfile(speedup_file)
    changes = rows(speedup_file)
    comparison = Figure(size = (1250, 780))
    spins = (0.0, 0.7, 0.99, 0.9999)
    operations = (
        ("init", "Radial initialization"),
        ("init_full", "Initialization incl. angular solve"),
        ("batch_1000", "1000-point batch evaluation"),
    )
    backend_paths = (
        ("julia", "julia_direct", "Julia"),
        ("cpp", "native_c_abi", "C++"),
        ("rust", "native_c_abi", "Rust"),
    )
    for (column, (backend, caller, label)) in enumerate(backend_paths)
        for (row_index, (operation, description)) in enumerate(operations)
            axis = Axis(
                comparison[row_index, column],
                xscale = log10,
                xlabel = row_index == 3 ? L"\omega M" : "",
                ylabel = column == 1 ? "Speedup (before / after)" : "",
                title = "$label · $description",
                titlesize = 16,
            )
            hlines!(axis, [1.0]; color = :gray, linestyle = :dash, linewidth = 1)
            for (spin_index, spin) in enumerate(spins)
                selected = filter(
                    row ->
                        row["backend"] == backend &&
                        row["caller"] == caller &&
                        row["operation"] == operation &&
                        parse(Float64, row["a"]) == spin,
                    changes,
                )
                sort!(selected; by = row -> parse(Float64, row["omega_re"]))
                length(selected) == 5 || error("incomplete before/after comparison")
                scatterlines!(
                    axis,
                    [parse(Float64, row["omega_re"]) for row in selected],
                    [parse(Float64, row["speedup"]) for row in selected];
                    color = cols[spin_index],
                    marker = (:circle, :rect, :diamond, :utriangle)[spin_index],
                    markersize = 7,
                    label = latexstring("a/M = $spin"),
                )
            end
            row_index == 1 &&
                column == 1 &&
                Legend(
                    comparison[4, 1:3],
                    axis;
                    orientation = :horizontal,
                    framevisible = false,
                )
        end
    end
    Label(
        comparison[0, 1:3],
        "Optimization gains on the same machine · all 20 real-frequency modes";
        fontsize = 22,
    )
    Label(
        comparison[5, 1:3],
        "Values above 1 are faster. Small differences may reflect timing noise; all CR and accuracy checks remain enabled.";
        fontsize = 15,
    )
    save(joinpath(out, "optimization_speedups.png"), comparison; px_per_unit = 1.5)
    save(joinpath(out, "optimization_speedups.svg"), comparison)
    println("Saved optimization_speedups.png and .svg")
end
