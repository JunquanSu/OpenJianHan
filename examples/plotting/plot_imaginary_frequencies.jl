using CairoMakie, LaTeXStrings

const INPUT =
    isempty(ARGS) ? normpath(joinpath(@__DIR__, "..", "..", "output", "imaginary_frequency")) :
    abspath(ARGS[1])

# These diagnostic tables contain numeric/simple fields. Strip RFC-style outer
# quotes used by the radial audit writer; no general CSV dependency is needed.
function table(name)
    lines = readlines(joinpath(INPUT, name))
    fields(line) = [strip(value, '"') for value in split(line, ',')]
    names = fields(first(lines))
    [Dict(zip(names, fields(line))) for line in lines[2:end] if !isempty(line)]
end

number(row, key) = parse(Float64, row[key])
values(rows, key) = [number(row, key) for row in rows]

set_theme!(
    Theme(
        fonts = (regular = "Times New Roman", bold = "Times New Roman Bold"),
        fontsize = 18,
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
colors = Makie.wong_colors()

function angular_panel(position, filename, title)
    data = filter(row -> number(row, "turn_fraction") <= 1, table(filename))
    summary_file =
        startswith(filename, "angular_spin") ? "angular_spin_monodromy.csv" :
        "angular_monodromy.csv"
    endpoint = only(
        filter(
            row ->
                row["degree"] == "40" && row["steps_per_turn"] == "192" && row["turns"] == "1",
            table(summary_file),
        ),
    )
    axis = Axis(
        position;
        xlabel = L"\mathrm{Re}\,A",
        ylabel = L"\mathrm{Im}\,A",
        title,
        aspect = DataAspect(),
    )
    for (index, label) in enumerate(("A0", "A2"))
        start_x = number(endpoint, "start_" * label * "_re")
        start_y = number(endpoint, "start_" * label * "_im")
        scatterlines!(
            axis,
            [start_x; values(data, label * "_re")],
            [start_y; values(data, label * "_im")];
            color = colors[index],
            markersize = 2,
            label = "Tracked sheet $index",
        )
        scatter!(
            axis,
            [start_x],
            [start_y];
            color = :white,
            strokecolor = colors[index],
            strokewidth = 2,
            marker = :circle,
            markersize = 17,
        )
        scatter!(
            axis,
            [number(last(data), label * "_re")],
            [number(last(data), label * "_im")];
            color = colors[index],
            marker = :utriangle,
            markersize = 14,
        )
    end
    axis
end

function branch_figure()
    figure = Figure(size = (1240, 920))
    angular_panel(
        figure[1, 1],
        "angular_loop_L40_N192.csv",
        L"(a)\ \mathrm{Scalar}:\ s=m=0,\ \ell=0,2",
    )
    angular_axis = angular_panel(
        figure[1, 2],
        "angular_spin_loop_L40_N192.csv",
        L"(b)\ \mathrm{Kerr}:\ s=-2,\ m=2,\ \ell=2,3",
    )
    Legend(figure[2, 1:2], angular_axis; orientation = :horizontal, framevisible = false)
    axis = Axis(
        figure[3, 1];
        xlabel = L"\varepsilon=|\mathrm{Re}\,\omega|",
        ylabel = "Chordal distance of [R : R′]",
        xscale = log10,
        yscale = log10,
        xticks = ([1e-6, 1e-5, 1e-4, 1e-3], [L"10^{-6}", L"10^{-5}", L"10^{-4}", L"10^{-3}"]),
        title = L"(c)\ \omega=\pm\varepsilon-0.1i,\ r=5M",
    )
    data = filter(
        row -> number(row, "omega_im") == -0.1 && number(row, "radius") == 5,
        table("radial_cut_limits.csv"),
    )
    for (index, (mode, branch, label)) in enumerate((
        ("angular", "up", "Rup, angular λ"),
        ("fixed_4", "up", "Rup, fixed λ = 4"),
        ("angular", "in", "Rin, angular λ"),
    ))
        selected = filter(
            row ->
                row["lambda_mode"] == mode && row["branch"] == branch && row["bits"] == "53",
            data,
        )
        sort!(selected; by = row -> number(row, "epsilon"))
        scatterlines!(
            axis,
            values(selected, "epsilon"),
            values(selected, "shape_distance");
            color = colors[index],
            markersize = 8,
            label,
        )
        high = filter(
            row ->
                row["lambda_mode"] == mode && row["branch"] == branch && row["bits"] == "192",
            data,
        )
        scatter!(
            axis,
            values(high, "epsilon"),
            values(high, "shape_distance");
            color = colors[index],
            marker = :rect,
            markersize = 11,
        )
    end
    axislegend(axis; position = :lc, labelsize = 15, framevisible = false)
    precision_axis = Axis(
        figure[3, 2];
        xlabel = L"|\mathrm{Im}\,\omega|",
        ylabel = "Float64 / 192-bit state difference",
        xscale = log10,
        yscale = log10,
        title = "(d) Pure imaginary frequency: accuracy checks",
    )
    precision = table("julia_precision_comparison.csv")
    for (index, (sign, branch, label)) in enumerate((
        (1, "in", "Rin, +iσ"),
        (1, "up", "Rup, +iσ"),
        (-1, "in", "Rin, −iσ"),
        (-1, "up", "Rup, −iσ"),
    ))
        selected = filter(
            row -> number(row, "omega_im") * sign > 0 && row["branch"] == branch,
            precision,
        )
        sort!(selected; by = row -> abs(number(row, "omega_im")))
        scatterlines!(
            precision_axis,
            abs.(values(selected, "omega_im")),
            values(selected, "relative_difference_to_higher_norm");
            color = colors[index],
            marker = (:circle, :rect, :diamond, :utriangle)[index],
            markersize = 8,
            label,
        )
    end
    axislegend(precision_axis; position = :lc, labelsize = 15, framevisible = false)
    Label(figure[0, 1:2], "Branch exchange and two-sided radial limits"; fontsize = 25)
    Label(
        figure[4, 1:2],
        "Circles: angular starts; triangles: one-loop endpoints. Two loops restore the sheets. Squares in (c): 192-bit checks.";
        fontsize = 15,
    )
    save(joinpath(INPUT, "branch_diagnostics.png"), figure; px_per_unit = 1.5)
    save(joinpath(INPUT, "branch_diagnostics.svg"), figure)
end

function failure_figure()
    figure = Figure(size = (1240, 570))
    axis = Axis(
        figure[1, 1];
        xlabel = L"r/M",
        ylabel = L"|R^{\mathrm{up}}|",
        yscale = log10,
        title = L"(a)\ \omega=30i:\ \mathrm{radial\ query\ instability}",
    )
    native = filter(
        row -> number(row, "omega_im") == 30 && row["component"] == "Rup",
        table("native_detailed_comparisons.csv"),
    )
    sort!(native; by = row -> number(row, "radius"))
    for (index, backend) in enumerate(("cpp", "rust"))
        scatterlines!(
            axis,
            values(native, "radius"),
            values(native, backend * "_abs");
            color = colors[index],
            marker = index == 1 ? :circle : :rect,
            markersize = 10,
            label = backend == "cpp" ? "C++" : "Rust",
        )
    end
    reference =
        Dict(row["key"] => row["value"] for row in table("julia_large_precision_001.csv"))
    magnitude(radius) = abs(
        complex(
            parse(Float64, reference["state_$(radius)_4_re"]),
            parse(Float64, reference["state_$(radius)_4_im"]),
        ),
    )
    scatterlines!(
        axis,
        [3, 5, 10],
        magnitude.([3, 5, 10]);
        color = colors[3],
        marker = :diamond,
        markersize = 10,
        label = "192-bit, real-axis inward",
    )
    axislegend(axis; position = :rt, labelsize = 15, framevisible = false)
    angular_axis = Axis(
        figure[1, 2];
        xlabel = L"x=\cos\theta",
        ylabel = L"|S(x)|",
        yscale = log10,
        title = L"(b)\ c=100i:\ \mathrm{angular\ tail\ cancellation}",
    )
    angular = filter(
        row -> row["s"] == "-2" && row["l"] == "2" && row["m"] == "2",
        table("angular_pointwise_precision.csv"),
    )
    sort!(angular; by = row -> number(row, "x"))
    scatterlines!(
        angular_axis,
        values(angular, "x"),
        values(angular, "float64_abs_value");
        color = colors[1],
        markersize = 8,
        label = "Float64 coefficients and sum",
    )
    scatterlines!(
        angular_axis,
        values(angular, "x"),
        values(angular, "reference_abs_value");
        color = colors[3],
        marker = :diamond,
        markersize = 8,
        label = "192-bit, degree 192",
    )
    axislegend(angular_axis; position = :lb, labelsize = 15, framevisible = false)
    Label(
        figure[0, 1:2],
        "Small local residuals do not certify boundary conditions or relative tail accuracy";
        fontsize = 24,
    )
    Label(
        figure[2, 1:2],
        "At r = 5, a cache miss continues the decaying branch outward. Angular tails below coefficient noise lose relative precision.";
        fontsize = 15,
    )
    save(joinpath(INPUT, "imaginary_failure_modes.png"), figure; px_per_unit = 1.5)
    save(joinpath(INPUT, "imaginary_failure_modes.svg"), figure)
end

branch_figure()
failure_figure()
println("Saved branch and failure-mode diagnostics as PNG/SVG.")
