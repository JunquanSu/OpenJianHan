# Reproduce from the repository root:
# julia --project=examples/plotting examples/plotting/plot_lateral_repair.jl [data_directory]
# Aggregates retained CSVs only. No angular or radial solver is invoked.
using CairoMakie, LaTeXStrings

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const DIRECTORY = isempty(ARGS) ? joinpath(ROOT, "output", "lateral_repair") : abspath(ARGS[1])
const DISPLAY_FLOOR = 1e-17
const BACKEND_NAMES = Dict("cpp" => "C++", "rust" => "Rust")

# The separate standard-library summarizer records source hashes, complete
# coverage counts, and the exact aggregation used by this figure.
summary_script = joinpath(ROOT, "validation", "summarize_lateral_repair.py")
python_executable = get(ENV, "PYTHON", "python3")
run(`$python_executable $summary_script --input-dir $DIRECTORY`)

function plot_table()
    lines = readlines(joinpath(DIRECTORY, "accuracy_plot_data.csv"))
    fields(line) = split(strip(line), ',')
    names = fields(first(lines))
    # This controlled summary table contains no embedded commas or quoted text.
    [Dict(zip(names, fields(line))) for line in lines[2:end] if !isempty(strip(line))]
end

number(row, key) = parse(Float64, row[key])
display_error(value) = max(value, DISPLAY_FLOOR)

font_directory = "/System/Library/Fonts/Supplemental"
regular_font = joinpath(font_directory, "Times New Roman.ttf")
bold_font = joinpath(font_directory, "Times New Roman Bold.ttf")
set_theme!(
    Theme(
        fonts = (
            regular = isfile(regular_font) ? regular_font : "Times New Roman",
            bold = isfile(bold_font) ? bold_font : "Times New Roman Bold",
        ),
        fontsize = 18,
        linewidth = 2.4,
        Axis = (
            topspinevisible = true,
            rightspinevisible = true,
            bottomspinevisible = true,
            leftspinevisible = true,
            spinewidth = 1.0,
            xgridvisible = false,
            ygridcolor = (:gray, 0.13),
            ygridwidth = 0.7,
        ),
    ),
)

const COLORS = ("#0072B2", "#D55E00")
const MARKERS = (:circle, :rect)
const EXPONENTS = (-16, -8, 0, 8, 16)
const ERROR_TICKS =
    (10.0 .^ collect(EXPONENTS), [latexstring("10^{", n, "}") for n in EXPONENTS])

function radial_panel(position, data, panel, title; ylabel = "")
    axis = Axis(
        position;
        title,
        titlesize = 21,
        xlabel = L"\sigma=|\mathrm{Im}\,\omega|\,M",
        ylabel,
        yscale = log10,
        xscale = log10,
        xticks = ([0.1, 1, 5, 10], ["0.1", "1", "5", "10"]),
        yticks = ERROR_TICKS,
        limits = ((0.075, 14.0), (1e-18, 1e19)),
    )
    hspan!(axis, 1e-18, DISPLAY_FLOOR; color = (:gray, 0.07))
    for (index, backend) in enumerate(("cpp", "rust"))
        selected = filter(row -> row["panel"] == panel && row["backend"] == backend, data)
        sort!(selected; by = row -> number(row, "sigma"))
        xs = [number(row, "sigma") for row in selected]
        for (column, label, original) in (
            ("before_max_relative_error", "Original", true),
            ("after_max_relative_error", "Repaired", false),
        )
            raw = [number(row, column) for row in selected]
            ys = display_error.(raw)
            marker = all(raw .<= DISPLAY_FLOOR) ? :dtriangle : MARKERS[index]
            scatterlines!(
                axis,
                xs,
                ys;
                color = COLORS[index],
                # Non-solid lines distinguish the largely overlapping original
                # curves; repaired results remain solid.
                linestyle = original ? :dash : :solid,
                marker,
                markersize = 10,
                markercolor = original ? :white : COLORS[index],
                strokecolor = COLORS[index],
                strokewidth = 1.8,
                label = "$(BACKEND_NAMES[backend]): $label",
            )
        end
    end
    axis
end

function angular_panel(position, data)
    axis = Axis(
        position;
        title = L"(c)\ \mathrm{Angular\ tails},\ |\mathrm{Im}\,c|=100",
        titlesize = 21,
        xlabel = L"x=\cos\theta",
        yscale = log10,
        xticks = ([0.8, 0.9], ["0.8", "0.9"]),
        yticks = ERROR_TICKS,
        limits = ((0.78, 0.92), (1e-18, 1e19)),
    )
    hspan!(axis, 1e-18, DISPLAY_FLOOR; color = (:gray, 0.07))
    selected = filter(row -> row["panel"] == "angular_tail", data)
    sort!(selected; by = row -> number(row, "x"))
    xs = [number(row, "x") for row in selected]
    for (column, label, color, original) in (
        ("before_max_relative_error", "Julia: Original", "#555555", true),
        ("after_max_relative_error", "Julia: Guarded", "#009E73", false),
    )
        ys = display_error.([number(row, column) for row in selected])
        scatterlines!(
            axis,
            xs,
            ys;
            color,
            linestyle = original ? :dash : :solid,
            marker = :circle,
            markersize = 10,
            markercolor = original ? :white : color,
            strokecolor = color,
            strokewidth = 1.8,
            label,
        )
    end
    axis
end

data = plot_table()
figure = Figure(size = (1480, 660), figure_padding = (28, 28, 20, 20))
Label(figure[0, 1:3], "Accuracy before and after the lateral repair"; fontsize = 29)
upper = radial_panel(
    figure[1, 1],
    data,
    "upper_rup",
    L"(a)\ \mathrm{Upper\ half\!\! -\!\! plane}:\ R^{\mathrm{up}}(5M)";
    ylabel = L"\max\ |q-q_{\mathrm{ref}}|/|q_{\mathrm{ref}}|",
)
lower = radial_panel(
    figure[1, 2],
    data,
    "lower_rin",
    L"(b)\ \mathrm{Lower\ half\!\! -\!\! plane}:\ R^{\mathrm{in}}(3M)",
)
angular = angular_panel(figure[1, 3], data)
linkyaxes!(upper, lower, angular)
Legend(
    figure[2, 1:2],
    upper;
    orientation = :horizontal,
    nbanks = 2,
    framevisible = false,
    labelsize = 17,
)
Legend(
    figure[2, 3],
    angular;
    orientation = :horizontal,
    nbanks = 1,
    framevisible = false,
    labelsize = 17,
)
Label(
    figure[3, 1:3],
    L"\mathrm{Radial:}\ \omega=\pm10^{-8}\pm i\sigma,\ a=0.7;\quad \mathrm{angular:}\ c=\pm10^{-6}\pm100i;\quad s=-2,\ \ell=m=2.";
    fontsize = 18,
)
Label(
    figure[4, 1:3],
    "Maxima include both banks and the value plus two derivatives. Radial comparisons use the same supplied separation constant.";
    fontsize = 16,
)
Label(
    figure[5, 1:3],
    L"\mathrm{Display\ floor:}\ 10^{-17}.\quad\mathrm{Zero\ recorded\ differences\ mean\ identical\ rounded\ outputs,\ not\ zero\ mathematical\ error.}";
    fontsize = 16,
)
colgap!(figure.layout, 25)
rowgap!(figure.layout, 10)

png_path = get(ENV, "JULIA_FIGURE_OUTPUT", joinpath(DIRECTORY, "lateral_repair_accuracy.png"))
save(png_path, figure; px_per_unit = 1.5)
save(joinpath(DIRECTORY, "lateral_repair_accuracy.svg"), figure)
println("Saved ", png_path)
