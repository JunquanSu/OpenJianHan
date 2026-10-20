using JiangHan, Printf, Statistics
out = joinpath(@__DIR__, "..", "output");
mkpath(out)
samples = parse(Int, get(ENV, "JH_BENCH_SAMPLES", "10"))
samples >= 1 || error("JH_BENCH_SAMPLES must be positive")
spins = parse.(Float64, split(get(ENV, "JH_BENCH_SPINS", "0,0.7,0.99,0.9999"), ','))
filename = get(ENV, "JH_BENCH_OUTPUT", "benchmark.csv")
function evaluate_grid(sol, rs)
    z = 0.0 + 0im
    for r in rs
        u = radial(sol, :in, r)
        v = radial(sol, :up, r)
        # Consume all six outputs so compiler dead-code elimination cannot
        # silently turn this into a function-value-only benchmark.
        z += u[1] + u[2] + u[3] + v[1] + v[2] + v[3]
    end
    z
end
open(joinpath(out, filename), "w") do io
    println(
        io,
        "a,omega,init_seconds,evaluate_1000_seconds,patches,wkb_patches,init_bytes,evaluate_1000_bytes,checksum",
    )
    for a in spins, omega in (1e-4, 0.01, 1., 10., 100.)
        sol = solve_radial(-2, 2, 2, a, omega) # JIT warmup excluded
        rp = first(horizon_radii(sol.mode))
        rs = range(2rp, 20rp; length = 1000)
        evaluate_grid(sol, rs)
        init = [@elapsed solve_radial(-2, 2, 2, a, omega) for _ = 1:samples]
        evals = Float64[]
        checksum = 0.0 + 0im
        for _ = 1:samples
            push!(evals, @elapsed checksum += evaluate_grid(sol, rs))
        end
        ib = @allocated solve_radial(-2, 2, 2, a, omega)
        eb = @allocated evaluate_grid(sol, rs)
        @printf(
            io,
            "%.6g,%.6g,%.8e,%.8e,%d,%d,%d,%d,%.8e\n",
            a,
            omega,
            median(init),
            median(evals),
            sum(length, sol.paths),
            sol.wkb_patches,
            ib,
            eb,
            abs(checksum)
        )
        flush(io)
        println((
            a = a,
            omega = omega,
            init_ms = 1000median(init),
            eval1000_ms = 1000median(evals),
        ))
        flush(stdout)
    end
end
