# Controlled diagnostic only: copy the original source into temporary modules
# and change exactly the pure-imaginary infinity-ray convention. No package
# source or CR acceptance condition is modified by this experiment.
using JiangHan
using LinearAlgebra

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUTPUT = joinpath(ROOT, "output", "imaginary_frequency")

function copied_module(directory, side)
    source = joinpath(ROOT, "src")
    target = joinpath(directory, side > 0 ? "right" : "left")
    mkpath(target)
    for name in readdir(source)
        endswith(name, ".jl") || continue
        text = read(joinpath(source, name), String)
        if name == "solver.jl"
            old = "sign(real(p.omega))"
            length(findall(old, text)) == 1 || error("infinity-ray source changed")
            new = "(iszero(real(p.omega)) ? $side : sign(real(p.omega)))"
            text = replace(text, old => new)
        end
        write(joinpath(target, name), text)
    end
    container = Module(side > 0 ? :DiagnosticRight : :DiagnosticLeft)
    Base.include(container, joinpath(target, "JiangHan.jl"))
    getfield(container, :JiangHan)
end

function csvrow(io, values)
    println(
        io,
        join(('"' * replace(string(value), '"' => "\"\"") * '"' for value in values), ','),
    )
    flush(io)
end

function ray_comparison(io, implementation, label, omega, separation, high_frequency)
    try
        mode = Base.invokelatest(
            implementation.TeukolskyMode,
            -2,
            2,
            2,
            0.7,
            omega;
            lambda = separation,
        )
        solution = Base.invokelatest(implementation.solve_radial, mode; high_frequency)
        for branch in (:in, :up)
            values = Base.invokelatest(implementation.radial, solution, branch, 5.0)
            residual = Base.invokelatest(implementation.radial_residual, solution, branch, 5.0)
            csvrow(
                io,
                (
                    imag(omega),
                    label,
                    high_frequency,
                    branch,
                    "returned",
                    "",
                    real(values[1]),
                    imag(values[1]),
                    real(values[2]),
                    imag(values[2]),
                    residual,
                    real(solution.seeds[4][1]),
                    imag(solution.seeds[4][1]),
                    solution.cr_max_acceptance_ratio,
                ),
            )
        end
    catch error
        csvrow(
            io,
            (
                imag(omega),
                label,
                high_frequency,
                "",
                "exception",
                sprint(showerror, error),
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
            ),
        )
    end
end

function main()
    mkpath(OUTPUT)
    mktempdir() do temporary
        right = copied_module(temporary, 1)
        left = copied_module(temporary, -1)
        open(joinpath(OUTPUT, "julia_ray_ab.csv"), "w") do io
            println(
                io,
                "omega_im,variant,high_frequency,branch,status,error,R_re,R_im,dR_re,dR_im,ode_residual,seed_out_re,seed_out_im,cr_ratio",
            )
            magnitudes = isempty(ARGS) ? (0.1, -0.1, 30.0, -30.0) : parse.(Float64, ARGS)
            for imaginary in magnitudes
                omega = complex(0.0, imaginary)
                separation = separation_constant(-2, 2, 2, 0.7 * omega)
                for (implementation, label, wkb) in (
                    (JiangHan, "stock", true),
                    (JiangHan, "stock", false),
                    (right, "right_ray", true),
                    (right, "right_ray", false),
                    (left, "left_ray", false),
                )
                    ray_comparison(io, implementation, label, omega, separation, wkb)
                end
                println("Completed ray A/B: omega=", omega)
                flush(stdout)
            end
        end
    end
end

main()
