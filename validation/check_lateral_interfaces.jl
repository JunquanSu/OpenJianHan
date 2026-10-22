# Run after check_lateral_interfaces.py. Both callers load the same immutable
# library snapshots, so this separates ABI layout from the numerical kernels.
using JiangHan, DelimitedFiles, Test, Libdl
include(joinpath(@__DIR__, "..", "bindings", "julia", "JiangHanNative.jl"))
const Native = JiangHanNative
directory = joinpath(@__DIR__, "..", "output", "lateral_repair")
python_rows =
    readdlm(joinpath(directory, "python_interface_checks.csv"), ',', String; skipstart = 1)
references = readdlm(joinpath(directory, "interface_reference.csv"), ',', String; skipstart = 1)
references = vcat(
    references,
    readdlm(joinpath(directory, "interface_supplement.csv"), ',', String; skipstart = 1),
)
parse_number(value) = parse(Float64, value)

function query(sol, kind, r, rp, branch)
    if kind == "derivative"
        Native.derivatives(sol, branch, r, 4)
    elseif kind in ("unit_in", "unit_up", "state")
        state = Native.evaluate(sol, r; normalization = kind == "state" ? :paper : :unit)
        branch == :in ? state[1:3] : state[4:6]
    elseif kind == "amplitude"
        values(Native.amplitudes(sol))
    elseif kind == "connection"
        values(Native.connections(sol))
    elseif kind == "determinant"
        (Native.boundary_determinant(sol),)
    elseif kind == "wronskian"
        (Native.wronskian(sol, r),)
    elseif kind == "green"
        (Native.green_function(sol, r, rp),)
    else
        error("unknown reference kind: $kind")
    end
end

@testset "Lateral Python/Julia ABI and independent reference" begin
    open(joinpath(directory, "julia_interface_checks.csv"), "w") do output
        println(
            output,
            "backend,omega_re,omega_im,kind,r,rprime,branch,component,re,im,relative_error,python_relative_difference,python_bitwise_equal",
        )
        for backend in (:cpp, :rust)
            selected = python_rows[python_rows[:, 1] .== string(backend), :]
            python_values = Dict(
                (
                    parse_number(row[2]),
                    parse_number(row[3]),
                    row[4],
                    parse_number(row[5]),
                    parse_number(row[6]),
                    row[7],
                    parse(Int, row[8]),
                ) => complex(parse_number(row[9]), parse_number(row[10])) for
                row in eachrow(selected)
            )
            # Python records the exact snapshot hashes; choose its corresponding file.
            manifest = read(joinpath(directory, "python_interface_checks.json"), String)
            digest = match(Regex("\"$backend\": \"([a-f0-9]{64})\""), manifest).captures[1]
            library = Native.NativeLibrary(
                backend;
                path = joinpath(
                    @__DIR__,
                    "..",
                    "tmp",
                    "lateral_validation_libraries",
                    "$(backend)_$digest.$(Libdl.dlext)",
                ),
            )
            modes = unique([
                (parse_number(row[1]), parse_number(row[2])) for row in eachrow(references)
            ])
            for (wr, wi) in modes
                sol = Native.solve_native(library, -2, 2, 2, 0.7, complex(wr, wi); lambda = 4)
                try
                    batch = Native.evaluate(sol, [3., 5.])
                    @test all(
                        collect(Native.evaluate(sol, r)) == batch[:, i] for
                        (i, r) in enumerate((3., 5.))
                    )
                    cache = Dict()
                    for row in eachrow(references)
                        parse_number(row[1]) == wr && parse_number(row[2]) == wi || continue
                        kind, r, rp, branch =
                            row[3], parse_number(row[4]), parse_number(row[5]), Symbol(row[6])
                        key = (kind, r, rp, branch)
                        result = get!(cache, key) do
                            query(sol, kind, r, rp, branch)
                        end
                        actual = result[parse(Int, row[7])]
                        reference = complex(parse_number(row[8]), parse_number(row[9]))
                        python_value = python_values[(
                            wr,
                            wi,
                            kind,
                            r,
                            rp,
                            string(branch),
                            parse(Int, row[7]),
                        )]
                        same_bits =
                            reinterpret(UInt64, [actual]) == reinterpret(UInt64, [python_value])
                        caller_difference =
                            abs(actual - python_value) /
                            max(abs(python_value), floatmin(Float64))
                        error = abs(actual - reference) / max(abs(reference), floatmin(Float64))
                        @test isfinite(error) && error <= 1e-10
                        # W is assembled from the ABI determinant in each host
                        # language. Integer powers/cis can differ by a few ulps;
                        # every direct ABI result must still match bit for bit.
                        @test same_bits || (kind == "wronskian" && caller_difference <= 8eps())
                        println(
                            output,
                            join(
                                (
                                    backend,
                                    wr,
                                    wi,
                                    kind,
                                    r,
                                    rp,
                                    branch,
                                    row[7],
                                    real(actual),
                                    imag(actual),
                                    error,
                                    caller_difference,
                                    same_bits,
                                ),
                                ',',
                            ),
                        )
                    end
                finally
                    close(sol)
                end
                flush(output)
            end
        end
    end
end
