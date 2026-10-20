# Regenerate fixed double-double logarithm centers using Julia's MPFR arithmetic.
using Printf

setprecision(384) do
    open(joinpath(@__DIR__, "detail", "phase_log_centers.hpp"), "w") do output
        println(output, "#pragma once\n")
        println(
            output,
            "// Included after DoubleDouble is defined, inside its private namespace.",
        )
        println(
            output,
            "// log(1+k/128), rounded into high/low Float64 words at 384-bit precision.",
        )
        println(output, "const std::array<DoubleDouble, 129> phase_log_centers{{")
        for index = 0:128
            value = log(1 + BigFloat(index) / 128)
            high = Float64(value)
            low = Float64(value - BigFloat(high))
            @printf(output, "    DoubleDouble(%a, %a)%s\n", high, low, index < 128 ? "," : "")
        end
        println(output, "}};")
    end
end
