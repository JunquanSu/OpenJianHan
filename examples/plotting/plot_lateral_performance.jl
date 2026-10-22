# Reproduce from the repository root after both benchmark CSVs are complete:
# julia --project=examples/plotting examples/plotting/plot_lateral_performance.jl [data_directory]
# This script only reads retained timings. It never invokes a numerical solver.
using CairoMakie, LaTeXStrings

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const DIRECTORY = isempty(ARGS) ? joinpath(ROOT, "output", "lateral_repair") : abspath(ARGS[1])
const OPERATIONS = ("init", "scalar_2", "batch_2")
const FREQUENCIES = (1e-6 - 0.001im, 1e-6 + 10im)
const SERIES = (
    (
        backend = "julia",
        caller = "julia_direct",
        label = "Julia direct",
        color = "#444444",
        marker = :diamond,
    ),
    (
        backend = "cpp",
        caller = "python_ctypes",
        label = "C++ / Python",
        color = "#0072B2",
        marker = :circle,
    ),
    (
        backend = "cpp",
        caller = "julia_ccall",
        label = "C++ / Julia",
        color = "#56B4E9",
        marker = :rect,
    ),
    (
        backend = "rust",
        caller = "python_ctypes",
        label = "Rust / Python",
        color = "#D55E00",
        marker = :utriangle,
    ),
    (
        backend = "rust",
        caller = "julia_ccall",
        label = "Rust / Julia",
        color = "#E69F00",
        marker = :dtriangle,
    ),
)

function benchmark_rows(path)
    isfile(path) || error("Benchmark data are not ready: $path")
    lines = readlines(path)
    isempty(lines) && error("Empty benchmark table: $path")
    names = split(strip(first(lines)), ',')
    required = split(
        "backend caller omega_re omega_im operation n samples median_seconds min_seconds max_seconds checksum",
    )
    names == required || error("Unexpected benchmark CSV columns in $path")
    # These producer-controlled CSVs contain no quoted or embedded commas.
    rows = NamedTuple[]
    for (index, line) in enumerate(lines[2:end])
        isempty(strip(line)) && continue
        fields = split(strip(line), ',')
        length(fields) == length(names) || error("Incomplete CSV row $(index + 1): $path")
        row = Dict(zip(names, fields))
        # The raw ctypes measurement remains in its source CSV, but is not a
        # sixth series in this public-interface comparison.
        row["operation"] == "raw_scalar_2" && continue
        row["operation"] in OPERATIONS || error("Unexpected operation in $path")
        median_ms = 1000 * parse(Float64, row["median_seconds"])
        minimum_ms = 1000 * parse(Float64, row["min_seconds"])
        maximum_ms = 1000 * parse(Float64, row["max_seconds"])
        all(isfinite, (minimum_ms, median_ms, maximum_ms)) &&
        0 < minimum_ms <= median_ms <= maximum_ms ||
            error("Nonpositive or inconsistent timing bounds in $path")
        points = parse(Int, row["n"])
        points == (row["operation"] == "init" ? 0 : 2) ||
            error("Unexpected number of query points in $path")
        push!(
            rows,
            (
                backend = String(row["backend"]),
                caller = String(row["caller"]),
                omega = complex(
                    parse(Float64, row["omega_re"]),
                    parse(Float64, row["omega_im"]),
                ),
                operation = String(row["operation"]),
                samples = parse(Int, row["samples"]),
                median_ms,
                minimum_ms,
                maximum_ms,
            ),
        )
    end
    rows
end

function selected_rows(data, series, omega)
    map(OPERATIONS) do operation
        matches = filter(data) do row
            row.backend == series.backend &&
                row.caller == series.caller &&
                row.omega == omega &&
                row.operation == operation
        end
        length(matches) == 1 || error(
            "Expected exactly one $(series.label) $operation timing for $omega; found $(length(matches))",
        )
        only(matches)
    end
end

data = vcat(
    benchmark_rows(joinpath(DIRECTORY, "benchmark_python.csv")),
    benchmark_rows(joinpath(DIRECTORY, "benchmark_julia.csv")),
)
length(data) == 30 || error("Expected 30 plotted timings from the two completed benchmark CSVs")
sample_counts = unique(row.samples for row in data)
length(sample_counts) == 1 || error("The comparison requires a common measured sample count")
samples = only(sample_counts)
samples >= 3 || error("At least three measured samples are required")
# Check completeness before creating a figure, including both frequency panels.
for omega in FREQUENCIES, series in SERIES
    selected_rows(data, series, omega)
end

font_directory = "/System/Library/Fonts/Supplemental"
regular_font = joinpath(font_directory, "Times New Roman.ttf")
bold_font = joinpath(font_directory, "Times New Roman Bold.ttf")
set_theme!(
    Theme(
        fonts = (
            regular = isfile(regular_font) ? regular_font : "Times New Roman",
            bold = isfile(bold_font) ? bold_font : "Times New Roman Bold",
        ),
        fontsize = 19,
        linewidth = 2.3,
        Axis = (
            topspinevisible = true,
            rightspinevisible = true,
            bottomspinevisible = true,
            leftspinevisible = true,
            spinewidth = 1.0,
            xgridvisible = false,
            ygridcolor = (:gray, 0.16),
            ygridwidth = 0.7,
        ),
    ),
)

# A shared logarithmic scale makes the cost of the two modes comparable.
lower_exponent = floor(Int, log10(minimum(row.minimum_ms for row in data)))
upper_exponent = ceil(Int, log10(maximum(row.maximum_ms for row in data)))
upper_exponent = max(upper_exponent, lower_exponent + 1)
tick_step = max(1, ceil(Int, (upper_exponent - lower_exponent) / 6))
tick_exponents = collect(lower_exponent:tick_step:upper_exponent)
time_ticks = (10.0 .^ tick_exponents, [latexstring("10^{", n, "}") for n in tick_exponents])
time_limits = (10.0 ^ (lower_exponent - 0.12), 10.0 ^ (upper_exponent + 0.12))

figure = Figure(size = (1360, 800), figure_padding = (28, 28, 22, 22))
Label(figure[0, 1:2], "Protected complex-frequency performance"; fontsize = 30)
Label(
    figure[1, 1:2],
    L"s=-2,\quad \ell=m=2,\quad a/M=0.7,\quad \lambda=4\ \mathrm{(supplied)}";
    fontsize = 22,
)
titles = (L"(a)\quad \omega M=10^{-6}-0.001i", L"(b)\quad \omega M=10^{-6}+10i")
axes = Axis[]
for (panel, omega) in enumerate(FREQUENCIES)
    axis = Axis(
        figure[2, panel];
        title = titles[panel],
        titlesize = 23,
        xlabel = "Operation",
        ylabel = panel == 1 ? "Elapsed time (ms)" : "",
        xticks = (1:3, collect(OPERATIONS)),
        yticks = time_ticks,
        yscale = log10,
        limits = ((0.66, 3.34), time_limits),
    )
    push!(axes, axis)
    for (index, series) in enumerate(SERIES)
        rows = selected_rows(data, series, omega)
        # A small horizontal dodge keeps similar interface timings and their
        # min/max whiskers visible. All five curves retain the same categories.
        positions = collect(1:3) .+ 0.055 * (index - 3)
        medians = [row.median_ms for row in rows]
        minima = [row.minimum_ms for row in rows]
        maxima = [row.maximum_ms for row in rows]
        errorbars!(
            axis,
            positions,
            medians,
            medians .- minima,
            maxima .- medians;
            color = (series.color, 0.85),
            whiskerwidth = 10,
            linewidth = 1.5,
        )
        scatterlines!(
            axis,
            positions,
            medians;
            color = series.color,
            marker = series.marker,
            markersize = 10,
            strokecolor = :white,
            strokewidth = 0.7,
            label = series.label,
        )
    end
end
linkyaxes!(axes...)
Legend(
    figure[3, 1:2],
    first(axes);
    orientation = :horizontal,
    nbanks = 1,
    framevisible = false,
    labelsize = 18,
    patchsize = (34, 18),
)
Label(
    figure[4, 1:2],
    "1 thread • warmed execution • $samples measured samples • markers: median • whiskers: minimum–maximum";
    fontsize = 18,
)
Label(
    figure[5, 1:2],
    L"\mathrm{Queries:}\ r/M=3,5;\quad (R^{\mathrm{in}},R^{\mathrm{in}}_r,R^{\mathrm{in}}_{rr},R^{\mathrm{up}},R^{\mathrm{up}}_r,R^{\mathrm{up}}_{rr})\ \mathrm{at\ each\ point.}";
    fontsize = 19,
)
Label(
    figure[6, 1:2],
    "Protected precision validation and mandatory CR checks included; angular eigensolve excluded. Small horizontal offsets aid visibility.";
    fontsize = 16,
)
colgap!(figure.layout, 30)
rowgap!(figure.layout, 12)

png_path =
    get(ENV, "JULIA_FIGURE_OUTPUT", joinpath(DIRECTORY, "lateral_repair_performance.png"))
svg_path = joinpath(DIRECTORY, "lateral_repair_performance.svg")
save(png_path, figure; px_per_unit = 1.5)
save(svg_path, figure)
println("Saved ", png_path)
println("Saved ", svg_path)
