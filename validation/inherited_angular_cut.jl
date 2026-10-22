# Propagate the measured angular sheet exchange into the radial equation.
# The frequency is identical at each endpoint; only the continued angular
# eigenvalue differs. This is distinct from the radial zero-frequency cut.
using JiangHan

const ROOT = normpath(joinpath(@__DIR__, ".."))
const DEFAULT_DIRECTORY = joinpath(ROOT, "output", "imaginary_frequency")

function directories(args)
    input_directory = DEFAULT_DIRECTORY
    output_directory = DEFAULT_DIRECTORY
    index = 1
    while index <= length(args)
        option = args[index]
        option in ("--input-dir", "--output-dir") || error("unknown option: $option")
        index < length(args) || error("missing directory after $option")
        directory = abspath(args[index + 1])
        if option == "--input-dir"
            input_directory = directory
        else
            output_directory = directory
        end
        index += 2
    end
    input_directory, output_directory
end

function endpoints_from_file(input_directory, filename)
    lines = readlines(joinpath(input_directory, filename))
    names = split(first(lines), ',')
    rows = [Dict(zip(names, split(line, ','))) for line in lines[2:end]]
    selected = filter(row -> row["degree"] == "40" && row["steps_per_turn"] == "192", rows)
    length(selected) == 2 || error("expected one- and two-turn angular records")
    sort!(selected; by = row -> parse(Int, row["turns"]))
    [parse(Int, row["turns"]) for row in selected] == [1, 2] || error("expected one- and two-turn angular records")
    all(row -> row["cr_all_passed"] == "true", selected) ||
        error("input angular loop did not pass its CR checks")
    c = complex(
        parse(Float64, selected[1]["start_c_re"]),
        parse(Float64, selected[1]["start_c_im"]),
    )
    eigenvalue(row, prefix) =
        complex(parse(Float64, row[prefix * "_re"]), parse(Float64, row[prefix * "_im"]))
    endpoints = [(0, eigenvalue(first(selected), "start_A0"))]
    append!(
        endpoints,
        [(parse(Int, row["turns"]), eigenvalue(row, "end_A0")) for row in selected],
    )
    c, endpoints
end

# M = 1 here. Normalizing (R, M*dR/dr) before taking its determinant removes
# independent complex amplitudes/phases and avoids large intermediate products.
function projective_gap(first_state, second_state)
    function normalized(state)
        scale = max(abs(state.R), abs(state.dR))
        scale > 0 || error("zero state has no projective direction")
        u, v = state.R / scale, state.dR / scale
        length = hypot(abs(u), abs(v))
        u / length, v / length
    end
    u, v = normalized(first_state), normalized(second_state)
    abs(u[1] * v[2] - u[2] * v[1])
end

function write_summary(output_directory, records)
    path = joinpath(output_directory, "inherited_angular_cut_summary.txt")
    open(path, "w") do io
        println(io, "Angular sheet exchange inherited by individual radial modes")
        println(io, "Six constructions; 24 states. M=1, a=0.7; fixed omega within each loop.")
        println(io, "Projective gap = |det(u,v)|/(norm(u)*norm(v)), u=(R,M*dR/dr).")
        println(io, "s,l,m,branch,r,one_turn_gap,two_turn_gap,max_ode_residual,max_cr_ratio")
        for s in (0, -2), branch in (:in, :up), radius in (3.0, 5.0)
            rows = filter(row -> row.s == s && row.branch == branch && row.r == radius, records)
            sort!(rows; by = row -> row.turns)
            initial, once, twice = rows
            println(
                io,
                join(
                    (
                        s,
                        initial.l,
                        initial.m,
                        branch,
                        radius,
                        projective_gap(initial, once),
                        projective_gap(initial, twice),
                        maximum(row.ode for row in rows),
                        maximum(row.cr for row in rows),
                    ),
                    ',',
                ),
            )
        end
        println(io, "All radial CR acceptance ratios <= 1: ", all(row -> row.cr <= 1, records))
        println(
            io,
            "Maximum normalized radial ODE residual: ",
            maximum(row.ode for row in records),
        )
        println(
            io,
            "This test reuses measured closed-loop angular endpoints; it does not restart angular continuation.",
        )
        println(io, "It is distinct from a negative-imaginary-axis radial cut at fixed lambda.")
        println(
            io,
            "It does not infer a cut in the Green function summed over all angular modes.",
        )
    end
    print(read(path, String))
end

function main(args = ARGS)
    input_directory, output_directory = directories(args)
    mkpath(output_directory)
    records = NamedTuple[]
    open(joinpath(output_directory, "inherited_angular_cut.csv"), "w") do io
        println(
            io,
            "s,l,m,turns,omega_re,omega_im,A_re,A_im,lambda_re,lambda_im,branch,r,R_re,R_im,dR_re,dR_im,ode_residual,cr_ratio",
        )
        for (filename, s, l, m) in
            (("angular_monodromy.csv", 0, 0, 0), ("angular_spin_monodromy.csv", -2, 2, 2))
            c, endpoints = endpoints_from_file(input_directory, filename)
            a = 0.7
            omega = c / a
            for (turns, A) in endpoints
                separation = A + c * c - 2m * c
                mode = TeukolskyMode(s, l, m, a, omega; lambda = separation)
                solution = solve_radial(mode; high_frequency = false)
                for branch in (:in, :up), r in (3.0, 5.0)
                    R, dR, _ = radial(solution, branch, r)
                    residual = radial_residual(solution, branch, r)
                    cr_ratio = solution.cr_max_acceptance_ratio
                    all(isfinite, (R, dR, residual, cr_ratio)) || error("nonfinite diagnostic")
                    push!(
                        records,
                        (; s, l, m, turns, branch, r, R, dR, ode = residual, cr = cr_ratio),
                    )
                    println(
                        io,
                        join(
                            (
                                s,
                                l,
                                m,
                                turns,
                                real(omega),
                                imag(omega),
                                real(A),
                                imag(A),
                                real(separation),
                                imag(separation),
                                branch,
                                r,
                                real(R),
                                imag(R),
                                real(dR),
                                imag(dR),
                                residual,
                                cr_ratio,
                            ),
                            ',',
                        ),
                    )
                    flush(io)
                end
            end
        end
    end
    length(records) == 24 || error("expected 24 radial states")
    write_summary(output_directory, records)
end

main()
