# Format Julia sources, or check their formatting without writing any files.
using JuliaFormatter
using TOML

include("space_julia_operators.jl")
using .JuliaOperatorSpacing

const PROJECT_ROOT = dirname(@__DIR__)
const DEFAULT_PATHS =
    ("src", "bindings/julia", "native", "examples", "test", "validation", "dev")
const SKIP_DIRECTORIES = Set((".git", "tmp", "output", "build", "target"))

"""Collect source files only; exclude build products and frozen scratch copies."""
function julia_sources(paths)
    files = String[]
    for path in paths
        if isfile(path)
            endswith(path, ".jl") || error("expected a Julia source file: $path")
            push!(files, abspath(path))
        elseif isdir(path)
            for (directory, subdirectories, names) in walkdir(path)
                filter!(name -> !(name in SKIP_DIRECTORIES), subdirectories)
                for name in names
                    endswith(name, ".jl") && push!(files, abspath(joinpath(directory, name)))
                end
            end
        else
            error("source path does not exist: $path")
        end
    end
    sort!(unique!(files))
end

function main(arguments = ARGS)
    check_only = "--check" in arguments
    requested = filter(argument -> argument != "--check", arguments)
    any(startswith(argument, "-") for argument in requested) &&
        error("usage: format_julia.jl [--check] [source files or directories]")
    paths =
        isempty(requested) ? [joinpath(PROJECT_ROOT, name) for name in DEFAULT_PATHS] :
        requested

    configuration = TOML.parsefile(joinpath(PROJECT_ROOT, ".JuliaFormatter.toml"))
    pop!(configuration, "style", "default") == "default" ||
        error("this runner expects the project's default JuliaFormatter style")
    pop!(configuration, "ignore", nothing)
    options = Dict(Symbol(name) => value for (name, value) in configuration)

    changed = 0
    files = julia_sources(paths)
    for path in files
        original = read(path, String)
        # The concrete-syntax spacing pass never edits strings/comments. Both
        # stages are checked together before a file can be written.
        spaced = space_binary_operators(original)
        formatted = format_text(spaced; options...)
        syntax_without_locations(Meta.parseall(original)) ==
        syntax_without_locations(Meta.parseall(formatted)) ||
            error("formatter would change Julia syntax: $path")
        if original != formatted
            changed += 1
            println(
                check_only ? "Needs formatting: " : "Formatted: ",
                relpath(path, PROJECT_ROOT),
            )
            check_only || write(path, formatted)
        end
    end

    println("Checked ", length(files), " Julia files; ", changed, " required formatting.")
    return check_only && changed > 0 ? 1 : 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main())
end
