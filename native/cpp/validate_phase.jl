# Independent 384-bit checks for optimized guard arithmetic.
# No Julia packages are required; the test library exists only in a temporary directory.
using Random, Libdl

Random.seed!(8023)
mktempdir() do directory
    library = joinpath(directory, "phase_validation." * Libdl.dlext)
    compiler = get(ENV, "CXX", "c++")
    linkage = Sys.isapple() ? "-dynamiclib" : "-shared"
    source = joinpath(@__DIR__, "test_phase.cpp")
    run(`$compiler -std=c++17 -O3 -fPIC $linkage $source -o $library`)
    handle = Libdl.dlopen(library)
    log_function = Libdl.dlsym(handle, :phase_log)
    atan_function = Libdl.dlsym(handle, :phase_atan)
    phase_function = Libdl.dlsym(handle, :phase_value)

    setprecision(384) do
        output = zeros(2)
        worst_log = BigFloat(0)
        worst_atan = BigFloat(0)
        worst_phase = BigFloat(0)
        # Cover subnormals, exact powers of two and table-selection boundaries.
        edge_values = [nextfloat(0.0), floatmin(Float64), prevfloat(1.0), 1.0, nextfloat(1.0)]
        for exponent in (-1000, 0, 1000), index = 0:127
            midpoint = ldexp(1 + (index + 0.5) / 128, exponent)
            append!(edge_values, (prevfloat(midpoint), midpoint, nextfloat(midpoint)))
        end
        for high in edge_values
            ccall(log_function, Cvoid, (Cdouble, Cdouble, Ptr{Cdouble}), high, 0.0, output)
            reference = log(BigFloat(high))
            error = abs(BigFloat(output[1]) + BigFloat(output[2]) - reference)
            worst_log = max(worst_log, error / max(1, abs(reference)))
        end
        for case = 1:2000
            high = 10.0 ^ (560rand() - 280)
            low = high * (2rand() - 1) * 1e-17
            ccall(log_function, Cvoid, (Cdouble, Cdouble, Ptr{Cdouble}), high, low, output)
            reference = log(BigFloat(high) + BigFloat(low))
            error = abs(BigFloat(output[1]) + BigFloat(output[2]) - reference)
            worst_log = max(worst_log, error / max(1, abs(reference)))

            high = 10.0 ^ (16rand() - 8)
            low = high * (2rand() - 1) * 1e-17
            ccall(atan_function, Cvoid, (Cdouble, Cdouble, Ptr{Cdouble}), high, low, output)
            reference = atan(BigFloat(high) + BigFloat(low))
            worst_atan =
                max(worst_atan, abs(BigFloat(output[1]) + BigFloat(output[2]) - reference))

            x = -10.0 ^ (10rand() - 5)
            imaginary = abs(x) * (2rand() - 1) * 1e-9
            input = [
                0.0,
                (2rand() - 1) * 1000,
                (2rand() - 1) * 2,
                (2rand() - 1) * 10000,
                (2rand() - 1) * 2,
                (2rand() - 1) * 10000,
                x,
                imaginary,
            ]
            if iseven(case)
                input[5] = input[6] = 0.0
            end
            ccall(phase_function, Cvoid, (Ptr{Cdouble}, Ptr{Cdouble}), input, output)
            sigma, rho, eta, z = [Complex{BigFloat}(input[j], input[j + 1]) for j = 1:2:8]
            reference = exp(sigma * z + rho * log(-z) + eta * log(1 - z))
            error = abs(Complex{BigFloat}(output...) - reference) / abs(reference)
            worst_phase = max(worst_phase, error)
        end
        @assert worst_log < big"1e-30"
        @assert worst_atan < big"1e-30"
        @assert worst_phase < big"1e-13"
        println(
            "2000 384-bit cases: normalized DD log error = ",
            Float64(worst_log),
            ", absolute DD atan error = ",
            Float64(worst_atan),
            ", relative complete phase error = ",
            Float64(worst_phase),
        )
    end
    Libdl.dlclose(handle)
end
