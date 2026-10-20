# Paired Julia-only follow-up for noisy common-benchmark measurements.
#
# Run serially, with the same single-thread environment as run_comparison.sh:
#   julia --project=. native/benchmark_julia_variants.jl \
#       --baseline-src tmp/optimization_v3_baseline/src \
#       --output output/julia_variants_check.csv --samples 25
#
# Both source variants use this process's Julia runtime and dependency versions.
# This writes a separate check file and never replaces the common benchmark CSVs.

using JiangHan, Statistics, DelimitedFiles

const PROJECT_ROOT = normpath(joinpath(@__DIR__, ".."))
const TARGET_MODE_IDS = (2, 7, 8, 16, 18, 10, 20)

function parse_options(arguments)
    baseline_src = joinpath(PROJECT_ROOT, "tmp", "optimization_v3_baseline", "src")
    output = joinpath(PROJECT_ROOT, "output", "julia_variants_check.csv")
    samples = 25
    index = 1
    while index <= length(arguments)
        option = arguments[index]
        if option in ("--help", "-h")
            println(
                "Usage: julia --project=. native/benchmark_julia_variants.jl " *
                "[--baseline-src DIRECTORY_OR_JIANGHAN_FILE] " *
                "[--output CHECK_CSV] [--samples 25]",
            )
            exit()
        end
        index < length(arguments) || error("missing value for $option")
        value = arguments[index + 1]
        if option == "--baseline-src"
            baseline_src = abspath(value)
        elseif option == "--output"
            output = abspath(value)
        elseif option == "--samples"
            samples = parse(Int, value)
        else
            error("unknown option: $option")
        end
        index += 2
    end
    samples >= 2 || error("--samples must be at least 2")
    baseline_entry = isdir(baseline_src) ? joinpath(baseline_src, "JiangHan.jl") : baseline_src
    isfile(baseline_entry) || error("baseline source does not exist: $baseline_entry")
    common_results = (
        "comparison_julia.csv",
        "comparison_python.csv",
        "comparison_native_cpp.csv",
        "comparison_native_rust.csv",
        "comparison_rust_direct.csv",
        "language_comparison.csv",
    )
    basename(output) in common_results &&
        error("--output must be a separate check CSV, not a common benchmark result")
    (; baseline_entry, output, samples)
end

const OPTIONS = parse_options(ARGS)

# Loading the frozen package below a separate module lets both implementations
# coexist. Each variant retains its own mode and solution types.
module FrozenBaseline end
Base.include(FrozenBaseline, OPTIONS.baseline_entry)
const Before = FrozenBaseline.JiangHan

function scalar_checksum(radial_function::F, solution, radii) where {F}
    total = 0.0
    for radius in radii
        incoming = radial_function(solution, :in, radius)
        outgoing = radial_function(solution, :up, radius)
        for value in (incoming..., outgoing...)
            total += real(value) + imag(value)
        end
    end
    total
end

# Keep this loop and checksum identical to the frozen-source fallback in the
# common benchmark driver: two scalar calls, six fixed writes, then both sums.
function before_batch_checksum(solution, radii, out)
    for (column, radius) in enumerate(radii)
        incoming = Before.radial(solution, :in, radius)
        outgoing = Before.radial(solution, :up, radius)
        for component = 1:3
            out[component, column] = incoming[component]
            out[component + 3, column] = outgoing[component]
        end
    end
    sum(real, out) + sum(imag, out)
end

function after_batch_checksum(solution, radii, out)
    JiangHan.radial!(out, solution, radii)
    sum(real, out) + sum(imag, out)
end

# Initialization is timed on its own. Consume all six components afterward so
# the result stays observable without including a radial query in init timing.
function initialization_checksum(radial_function::F, solution, radius) where {F}
    incoming = radial_function(solution, :in, radius)
    outgoing = radial_function(solution, :up, radius)
    total = 0.0
    for value in (incoming..., outgoing...)
        total += real(value) + imag(value)
    end
    total
end

function timed_sample(operation::F, consume::G) where {F, G}
    # Collect garbage outside the measured region for both variants equally.
    # GC remains enabled inside the region, as in the common benchmark.
    GC.gc(false)
    start = time_ns()
    value = operation()
    elapsed = (time_ns() - start) / 1e9
    checksum = consume(value)
    isfinite(checksum) || error("benchmark produced a nonfinite checksum")
    elapsed, checksum
end

function measure_pair(
    before,
    after,
    samples;
    consume_before = identity,
    consume_after = identity,
)
    # Warm every operation and its result-consumption path before collecting
    # samples. Batch closures capture buffers allocated once for the mode.
    for _ = 1:3
        consume_before(before())
        consume_after(after())
    end
    before_times = Vector{Float64}(undef, samples)
    after_times = similar(before_times)
    before_checksum = 0.0
    after_checksum = 0.0
    for sample = 1:samples
        # Alternation distributes first/second position, CPU drift, and runtime
        # state across both variants instead of timing two separate long runs.
        if isodd(sample)
            old_time, old_value = timed_sample(before, consume_before)
            new_time, new_value = timed_sample(after, consume_after)
        else
            new_time, new_value = timed_sample(after, consume_after)
            old_time, old_value = timed_sample(before, consume_before)
        end
        before_times[sample] = old_time
        after_times[sample] = new_time
        before_checksum += old_value
        after_checksum += new_value
    end
    before_median = median(before_times)
    after_median = median(after_times)
    (
        before_median,
        minimum(before_times),
        maximum(before_times),
        after_median,
        minimum(after_times),
        maximum(after_times),
        before_median / after_median,
        median(before_times ./ after_times),
        before_checksum,
        after_checksum,
    )
end

function run_comparison(io, modes, samples)
    println(
        io,
        "mode_id,a,omega_re,omega_im,operation,n,samples," *
        "before_median_seconds,before_min_seconds,before_max_seconds," *
        "after_median_seconds,after_min_seconds,after_max_seconds," *
        "speedup,paired_median_speedup,before_checksum,after_checksum",
    )
    for mode_id in TARGET_MODE_IDS
        row_index = findfirst(==(mode_id), view(modes, :, 1))
        isnothing(row_index) && error("mode $mode_id is missing from modes.csv")
        _, s, l, m, a, omega_re, omega_im, lambda_re, lambda_im = modes[row_index, :]
        parameters = (Int(s), Int(l), Int(m), a, complex(omega_re, omega_im))
        lambda = complex(lambda_re, lambda_im)
        before_mode = Before.TeukolskyMode(parameters...; lambda)
        after_mode = JiangHan.TeukolskyMode(parameters...; lambda)
        create_before = () -> Before.solve_radial(before_mode)
        create_after = () -> JiangHan.solve_radial(after_mode)
        before_solution = create_before()
        after_solution = create_after()
        radii = collect(range(2(1 + after_mode.kappa), 20(1 + after_mode.kappa); length = 1000))
        before_out = Matrix{ComplexF64}(undef, 6, length(radii))
        after_out = similar(before_out)
        consume_before = solution -> initialization_checksum(Before.radial, solution, radii[1])
        consume_after = solution -> initialization_checksum(JiangHan.radial, solution, radii[1])
        operations = (
            ("init", create_before, create_after, consume_before, consume_after, 0),
            (
                "init_full",
                () -> Before.solve_radial(parameters...),
                () -> JiangHan.solve_radial(parameters...),
                consume_before,
                consume_after,
                0,
            ),
            (
                "scalar_1000",
                () -> scalar_checksum(Before.radial, before_solution, radii),
                () -> scalar_checksum(JiangHan.radial, after_solution, radii),
                identity,
                identity,
                length(radii),
            ),
            (
                "batch_1000",
                () -> before_batch_checksum(before_solution, radii, before_out),
                () -> after_batch_checksum(after_solution, radii, after_out),
                identity,
                identity,
                length(radii),
            ),
        )
        for (name, before, after, old_consumer, new_consumer, count) in operations
            timing = measure_pair(
                before,
                after,
                samples;
                consume_before = old_consumer,
                consume_after = new_consumer,
            )
            println(
                io,
                join((mode_id, a, omega_re, omega_im, name, count, samples, timing...), ','),
            )
            flush(io)
        end
        println(stderr, "Paired Julia check completed: mode $mode_id")
    end
end

modes = readdlm(joinpath(@__DIR__, "testdata", "modes.csv"), ',', Float64; skipstart = 1)
mkpath(dirname(OPTIONS.output))
open(OPTIONS.output, "w") do io
    run_comparison(io, modes, OPTIONS.samples)
end
println(stderr, "Paired check CSV: ", OPTIONS.output)
