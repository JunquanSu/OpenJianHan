using Test, JiangHan, LinearAlgebra
const JH = JiangHan
rel(a, b) = maximum(abs.(a .- b)) / max(maximum(abs.(a)), maximum(abs.(b)), eps(Float64))

@testset "Inputs and polynomial arithmetic" begin
    @test_throws DomainError TeukolskyMode(-2, 2, 2, 1.0, 0.3)
    @test_throws DomainError TeukolskyMode(-2, 2, 2, 0.5, 0.0)
    @test_throws ArgumentError TeukolskyMode(-2, 1, 1, 0.5, 0.3)
    a = 0.7
    rp = 1 + sqrt(1 - a * a)
    @test_throws DomainError TeukolskyMode(-2, 2, 2, a, a / rp)
    @test series_value([1., 2., 3.], 2.) == (17., 14., 6.)
    @test JH.pmul([1., 2.], [3., 4.]) == [3., 10., 8.]
    @test JH.pdiv([1., 0., 0.], [1., -1.], 5) ≈ ones(6)
end

@testset "Guarded phases and allocation-free Float64 evaluation" begin
    for a in (0.7, 0.9999),
        ω in (10., 100.),
        x in (-0.01 + 1e-6im, -10.0 + 0im, -10.0 + 0.01im, -1e4 + 0.01im)

        p = TeukolskyMode(-2, 2, 2, a, ω)
        σ = im * p.epsilon * p.kappa
        ρ = -p.s - im * (p.epsilon + p.tau) / 2
        η = im * (p.epsilon - p.tau) / 2
        ref = setprecision(192) do
            z = Complex{BigFloat}(x)
            exp(
                Complex{BigFloat}(σ) * z +
                Complex{BigFloat}(ρ) * log(-z) +
                Complex{BigFloat}(η) * log(1 - z),
            )
        end
        @test abs(JH.phase_prefactor(σ, ρ, η, x) / ref - 1) < 2e-14
    end
    for ω in (1e-4, 0.3, 10., 100.)
        sol = solve_radial(-2, 2, 2, 0.7, ω)
        @test (@inferred radial(sol, :in, 10.)) isa NTuple{3, ComplexF64}
        # Warmed public scalar API: no per-call big-number or boxed-state work.
        radial(sol, :up, 10.)
        @test (@allocated radial(sol, :up, 10.)) < 512
        for j in (1, 4)
            index = sol.real_indices[j]
            path = sol.paths[j]
            points = reduce(
                vcat,
                ([prevfloat(b), b, nextfloat(b)] for b in index.boundaries);
                init = Float64[],
            )
            @test all(points) do x
                k = JH.indexed_patch(index, x)
                expected = findfirst(p -> abs(x - JH.center(p)) <= p.radius, path)
                if k == 0
                    isnothing(expected)
                elseif abs(x - JH.center(path[k])) <= path[k].radius
                    k == expected
                else
                    true # Expanded endpoint: public evaluator uses its fallback.
                end
            end
        end
    end
end

@testset "Mandatory Cauchy–Riemann and complex continuation checks" begin
    z = -0.7 + 0.2im
    @test cauchy_riemann_check(exp, z; radius = 0.2, derivative = exp(z)).passed
    @test (@inferred cauchy_riemann_check(exp, z; radius = 0.2, derivative = exp(z))).passed
    @test (@allocated cauchy_riemann_check(exp, z; radius = 0.2, derivative = exp(z))) < 512
    @test !cauchy_riemann_check(conj, z; radius = 0.2).passed
    @test !cauchy_riemann_check(w -> complex(abs2(w)), z; radius = 0.2).passed
    @test !cauchy_riemann_check(exp, z; radius = 0.2, derivative = 2exp(z)).passed
    for ω in (0.5, 10., 0.001)
        sol = solve_radial(-2, 2, 2, 0.7, ω)
        report = analyticity_report(sol)
        @test report.checks >= sum(length, sol.paths) + 4
        @test isfinite(report.max_residual)
        @test report.max_acceptance_ratio <= 1
        # Check a cached/global evaluator across a Taylor patch boundary.
        patch = sol.paths[1][2]
        zz = JH.center(patch)
        st = JH.basis_value(sol, 1, zz)
        @test cauchy_riemann_check(
            w -> JH.basis_value(sol, 1, w)[1],
            zz;
            radius = abs(zz) / 10,
            derivative = st[2],
        ).passed
    end
    # Analytic continuation must be path-independent in a simply connected
    # region that excludes x=0,1, in addition to satisfying local CR equations.
    p = TeukolskyMode(-2, 2, 2, 0.7, 0.5)
    x0 = -1.0 + 0im
    initial = (1.0 + 0im, 0.3 + 0.2im)
    direct, _, _, _ = JH.continue_path(p, x0, initial, -2.0 + 0.3im)
    corner, st, _, _ = JH.continue_path(p, x0, initial, -1.0 + 0.5im)
    detour, _, _, _ = JH.continue_path(p, -1.0 + 0.5im, st, -2.0 + 0.3im)
    @test rel(
        JH.patch_value(p, last(direct), -2.0 + 0.3im),
        JH.patch_value(p, last(detour), -2.0 + 0.3im),
    ) < 1e-11
    extreme = solve_radial(-2, 2, 2, 0.9999, 100.)
    @test analyticity_report(extreme).max_acceptance_ratio <= 1
end

@testset "Angular spectral solver and Jacobi derivatives" begin
    for s = -2:2, l = max(abs(s), 2):4
        mode = angular_mode(s, l, 2, 0.)
        @test mode.A ≈ l * (l + 1) - s * (s + 1) atol = 1e-12
        @test norm(mode.coefficients) ≈ 1
        @test angular_residual(mode, 0.23) < 1e-12
    end
    @test spherical(-2, 2, 2, 0.3) ≈ sqrt(5 / 32) * (1.3) ^ 2
    @test spherical(0, 0, 0, 1.) ≈ inv(sqrt(2))
    @test spherical(-2, 2, 2, -1.) == 0
    mode = angular_mode(-2, 2, 2, 0.35)
    @test mode.lambda ≈ 1.696609401635342 atol = 2e-12
    # Gauss–Legendre quadrature verifies normalization of the *function*.
    E = eigen(SymTridiagonal(zeros(90), [k / sqrt(4k * k - 1) for k = 1:89]))
    @test sum(2abs2(E.vectors[1, j]) * abs2(mode(E.values[j])) for j = 1:90) ≈ 1 atol = 2e-13
    for c in (0.35, 2.0, 0.3 - 0.2im), x in (-0.7, 0.2, 0.8)
        mode = angular_mode(-2, 3, 2, c)
        @test angular_residual(mode, x) < 2e-11
        d = angular_derivatives(mode, x, 5)
        h = 1e-5
        @test d[2] ≈ (mode(x + h) - mode(x - h)) / (2h) rtol = 2e-8
    end
    mode = angular_mode(-2, 2, 2, 0.)
    d = angular_derivatives(mode, 0.3, 6)
    @test d[2] ≈ 2sqrt(5 / 32) * 1.3 atol = 1e-13
    @test d[3] ≈ 2sqrt(5 / 32) atol = 1e-12
    @test maximum(abs.(d[4:end])) < 1e-9
end

@testset "Local bases satisfy the original radial equation" begin
    for s = -2:2
        p = TeukolskyMode(s, 2, 1, 0.7, 0.3)
        for branch in (:in, :out)
            h = horizon_series(p, branch)
            for x in (-h.radius / 2, -h.radius)
                v = series_value(h, complex(x))
                @test JH.p_residual(p, complex(x), v) < 2e-12
                r = rcoordinate(p, x)
                R, d, d2 = JH.to_radial(p, complex(x), v)
                terms = (JH.delta(p, r) * d2, 2 * (s + 1) * (r - 1) * d, -potential(p, r) * R)
                @test abs(sum(terms)) / maximum(abs.(terms)) < 2e-12
            end
            inf = infinity_series(p, branch)
            @test inf.residual < 1e-12
            @test JH.p_residual(
                p,
                complex(-2inf.radius),
                series_value(inf, complex(-2inf.radius)),
            ) < 2e-12
        end
    end
    # Ordinary expansion at a zero of P must not divide by P.
    p = TeukolskyMode(-2, 2, 2, 0.7, 0.5)
    a = ordinary_series(p, -1.0 + 0im, 0.0 + 0im, 1.0 + 0im)
    @test JH.p_residual(p, -0.9 + 0im, series_value(a, 0.1)) < 1e-12
end

@testset "Bounded infinity query truncation and combined physical phase" begin
    for a in (0.7, 0.9999), ω in (0.01, 1., 100.), branch in (:in, :out)
        p = TeukolskyMode(-2, 2, 2, a, ω)
        localbasis = infinity_series(p, branch)
        for factor in (1., 2., 10., 100.)
            x = -localbasis.radius * factor
            N = localbasis.evaluation_orders[searchsortedlast(
                localbasis.evaluation_radii,
                abs(x),
            )]
            # Directly audit the bound used to remove coefficients, including
            # both independently differentiated inverse-power derivatives.
            omitted = sum(
                abs(localbasis.coefficients[n + 1]) * abs(x) ^ (-n) * max(1, n * (n + 1))
                for n = (N + 1):(length(localbasis.coefficients) - 1);
                init = 0.,
            )
            @test omitted <= 2eps(Float64)
            ref = setprecision(192) do
                z = BigFloat(x)
                σ = Complex{BigFloat}((branch == :in ? im : -im) * p.epsilon * p.kappa)
                α = Complex{BigFloat}(
                    branch == :in ? -1 - im * p.epsilon : -2p.s - 1 + im * p.epsilon,
                )
                η = Complex{BigFloat}(im * (p.epsilon - p.tau) / 2)
                v, d, d2 = series_value(Complex{BigFloat}.(localbasis.coefficients), inv(z))
                d2 = d2 / z ^ 4 + 2d / z ^ 3
                d = -d / z ^ 2
                F = exp(σ * z + α * log(-z) + η * log1p(-inv(z)))
                L = σ + α / z + η / (z * (z - 1))
                Lp = -α / z ^ 2 - η * (2z - 1) / (z ^ 2 * (z - 1) ^ 2)
                κ = BigFloat(p.kappa)
                (
                    F * v,
                    -F * (d + L * v) / (2κ),
                    F * (d2 + 2L * d + (L * L + Lp) * v) / (4κ ^ 2),
                )
            end
            @test rel(JH.physical_infinity_value(p, localbasis, x, branch), ref) < 3e-13
        end
    end
end

@testset "Independent GSN published regression" begin
    # GeneralizedSasakiNakamura.jl README: s=-2,l=m=2,a=.7,omega=.5.
    sol = solve_radial(-2, 2, 2, 0.7, 0.5)
    amp = amplitudes(sol; normalization = :unit)
    @test amp.Binc ≈ 6.5365876612287765 - 4.9412038970871555im rtol = 3e-9
    @test amp.Bref ≈ -0.1282466191307726 - 0.440481334972911im rtol = 3e-9
    @test radial(sol, :in, 10.; normalization = :unit)[1] ≈
          77.57508416835319 - 429.40290952262677im rtol = 3e-9
    @test amp.Btrans == amp.Ctrans == 1
end

@testset "Global continuation, matching and derivatives" begin
    for s in (-2, 0, 2), ω in (0.3, 0.4 - 0.08im, -0.4)
        sol = solve_radial(s, 2, 1, 0.6, ω)
        for r in (2., 3., 5., 10.), branch in (:in, :up)
            @test radial_residual(sol, branch, r) < 2e-11
            @test wronskian_deviation(sol, r) < 2e-9
        end
    end
    a = solve_radial(-2, 2, 2, 0.7, 0.5; match_x = -0.5)
    b = solve_radial(-2, 2, 2, 0.7, 0.5; match_x = -2.)
    for branch in (:in, :up), r in (2., 3., 10., 50.)
        @test rel(radial(a, branch, r), radial(b, branch, r)) < 2e-10
    end
    @test rel(collect(values(amplitudes(a))), collect(values(amplitudes(b)))) < 2e-10
    for branch in (:in, :up)
        d = radial_derivatives(a, branch, 4., 8)
        @test all(isfinite, d)
        h = 1e-4
        @test rel(
            d[4:6],
            (
                radial_derivatives(a, branch, 4 + h, 4)[3:5] -
                radial_derivatives(a, branch, 4 - h, 4)[3:5]
            ) / (2h),
        ) < 2e-7
    end
    @test_throws DomainError radial(a, :in, 1.)
    @test_throws ArgumentError radial(a, :invalid, 3.)
end

@testset "Low-frequency hypergeometric branch" begin
    for ω in (1e-4, -0.001, 0.002 - 0.001im), branch in (:in, :out)
        p = TeukolskyMode(-2, 2, 2, 0.99, ω)
        q = low_frequency_series(p, branch)
        x = complex(-max(8., (p.l + 1) / (p.kappa * abs(p.omega))), 0.02)
        reference = series_value(q, x; adaptive = false)
        @test rel(series_value(q, x), reference) < 1e-40
        @test abs(JH.series_scalar(q, x) / reference[1] - 1) < 1e-40
    end
    for ω in (1e-4, 0.001, -0.001, 0.002 - 0.001im)
        sol = solve_radial(-2, 2, 2, 0.99, ω; infinity = :hypergeometric)
        @test sol.infinity_method == :hypergeometric
        for r in (2., 10., 200.)
            @test radial_residual(sol, :in, r) < 2e-10
            @test radial_residual(sol, :up, r) < 2e-10
            @test wronskian_deviation(sol, r) < 2e-9
        end
    end
    for a in (0.7, 0.99, 0.9999), ω in (1e-4, -0.001, 0.002 - 0.001im)
        fast = solve_radial(-2, 2, 2, a, ω)
        reference = solve_radial(-2, 2, 2, a, ω; infinity = :hypergeometric)
        @test fast.infinity_method == (isreal(ω) ? :asymptotic : :hypergeometric)
        @test analyticity_report(fast).max_acceptance_ratio <= 1
        for r in (2., 10., 200.), branch in (:in, :up)
            @test rel(radial(fast, branch, r), radial(reference, branch, r)) < 1e-9
        end
    end
    a = solve_radial(-2, 2, 2, 0.7, 0.005; infinity = :hypergeometric)
    b = solve_radial(-2, 2, 2, 0.7, 0.005; infinity = :asymptotic)
    for branch in (:in, :up), r in (2., 10., 50.)
        @test rel(radial(a, branch, r), radial(b, branch, r)) < 2e-9
    end
    # Local ODE residuals and Wronskians alone cannot detect a tiny growing-mode
    # contaminant amplified by outward propagation of the decaying solution.
    # Compare against an independently recomputed high-precision solution.
    a0 = 0.9999
    w0 = 1e-4
    low = solve_radial(-2, 2, 2, a0, w0)
    setprecision(192) do
        p = TeukolskyMode(
            -2,
            2,
            2,
            BigFloat(a0),
            Complex{BigFloat}(w0);
            angular_tol = big"1e-38",
        )
        high = solve_radial(p; tol = big"1e-30", order = 72, low_frequency_bits = 256)
        for r in (2., 10., 200.), branch in (:in, :up)
            @test abs(radial(low, branch, r)[1] / radial(high, branch, BigFloat(r))[1] - 1) <
                  1e-9
        end
    end
end

@testset "Large-frequency expansions and transition points" begin
    p = TeukolskyMode(-2, 2, 2, 0.7, 10.)
    fast = solve_radial(p)
    plain = solve_radial(p; high_frequency = false)
    @test fast.wkb_patches > 0
    for r in (2., 3., 10., 100.), branch in (:in, :up)
        @test rel(radial(fast, branch, r), radial(plain, branch, r)) < 2e-9
        @test radial_residual(fast, branch, r) < 2e-10
    end
    for root in turning_points(p).zeros
        @test abs(evalpoly(root, JH.normal_numerator(p))) < 1e-6
    end
    for branch in (:in, :out)
        w = wkb_horizon(p, branch; order = 20, degree = 40)
        h = horizon_series(p, branch; order = 50)
        x = complex(-h.radius / 2)
        @test rel(JH.horizon_wkb_value(p, w, x), series_value(h, x)) < 1e-9
    end
    # Reusing mode data and requesting values only must leave each CR sample
    # unchanged, including off-axis samples that reveal non-holomorphic code.
    data = JH.WKBModeData(p)
    for x0 in (-0.1 + 0im, -1.0 + 0.1im)
        w = JH.wkb_local(p, x0, data)
        standalone = wkb_local(p, x0)
        @test w.eta == standalone.eta
        @test w.corrections == standalone.corrections
        patch = JH.WKBPatch(w, w.radius, (0.3 + 0.2im, -0.1 + 0.4im))
        for displacement in (0.0, 0.02w.radius, 0.02im * w.radius)
            x = x0 + displacement
            @test JH.patch_scalar(p, patch, x) == JH.patch_value(p, patch, x)[1]
        end
    end
end

@testset "Preallocated paired radial evaluation" begin
    for omega in (1e-4, 1.0, 10.0, -1.0, 0.4 - 0.08im)
        sol = solve_radial(-2, 2, 2, 0.7, omega)
        radii = [200.0, 10.0, 2.0, 1.01first(horizon_radii(sol.mode)), 10.0]
        out = Matrix{ComplexF64}(undef, 6, length(radii))
        for normalization in (:paper, :unit)
            @test radial!(out, sol, radii; normalization) === out
            reference = hcat(
                [
                    [
                        radial(sol, :in, r; normalization)...,
                        radial(sol, :up, r; normalization)...,
                    ] for r in radii
                ]...,
            )
            @test out == reference
        end
        @test radial!(Matrix{ComplexF64}(undef, 6, 0), sol, Float64[]) ==
              Matrix{ComplexF64}(undef, 6, 0)
    end
    sol = solve_radial(-2, 2, 2, 0.7, 1.0)
    out = fill(ComplexF64(NaN), 6, 3)
    @test_throws DimensionMismatch radial!(out, sol, [3.0, 4.0])
    @test_throws ArgumentError radial!(out, sol, [3.0, 4.0, 5.0]; normalization = :invalid)
    for bad_radius in (NaN, Inf, first(horizon_radii(sol.mode)))
        @test_throws DomainError radial!(out, sol, [3.0, bad_radius, 5.0])
        @test out[:, 1] == [radial(sol, :in, 3.0)..., radial(sol, :up, 3.0)...]
    end
    shared = view(reinterpret(Float64, vec(out)), 1:3)
    @test_throws ArgumentError radial!(out, sol, shared)
    # A view is a supported output as long as its shape and storage are valid.
    storage = zeros(ComplexF64, 8, 3)
    @test radial!(view(storage, 2:7, :), sol, [3.0, 4.0, 5.0]) ==
          radial!(similar(out), sol, [3.0, 4.0, 5.0])
end

@testset "BigFloat and boundary normalization" begin
    setprecision(160) do
        p = TeukolskyMode(-2, 2, 2, big"0.7", big"0.5"; angular_tol = big"1e-30")
        sol = solve_radial(p; tol = big"1e-28", order = 64)
        @test wronskian_deviation(sol, big"100") < big"1e-23"
        @test radial_residual(sol, :in, big"4") < big"1e-24"
        rp = first(horizon_radii(p))
        r = rp + big"1e-10"
        leading =
            JH.delta(p, r) ^ (-p.s) * exp(-im * (p.omega - p.m * p.a / (2rp)) * tortoise(p, r))
        @test abs(radial(sol, :in, r; normalization = :unit)[1] / leading - 1) < big"1e-8"
        r = big"1e8"
        leading = r ^ (-2p.s - 1) * exp(im * p.omega * tortoise(p, r))
        @test abs(radial(sol, :up, r; normalization = :unit)[1] / leading - 1) < big"1e-6"
        radii = BigFloat[4, 10]
        out = Matrix{Complex{BigFloat}}(undef, 6, 2)
        radial!(out, sol, radii)
        @test out[:, 1] == [radial(sol, :in, radii[1])..., radial(sol, :up, radii[1])...]
    end
end

@testset "Green function and mode search" begin
    sol = solve_radial(-2, 2, 2, 0.7, 0.5)
    rp = 4.
    h = 1e-4
    derivative_jump =
        (
            -6green_function(sol, rp, rp) + 4green_function(sol, rp + h, rp) -
            green_function(sol, rp + 2h, rp) + 4green_function(sol, rp - h, rp) -
            green_function(sol, rp - 2h, rp)
        ) / (2h)
    @test derivative_jump ≈ 1 / JH.delta(sol.mode, rp) rtol = 2e-6
    q = find_mode(-2, 2, 2, 0., 0.3737 - 0.089im; tol = 1e-9)
    @test q.omega ≈ 0.3736716844180418 - 0.0889623156889357im atol = 2e-7
end

@testset "Imaginary-frequency banks retain boundary solutions" begin
    # References use 384/512 bits, different Frobenius orders and germ anchors;
    # they do not come from matching the four approximate boundary bases.
    references = (
        (
            -1e-6,
            (
                -7.909449745700112e87 - 1.3960796693653573e90im,
                -5.198190631718942e89 - 6.974620879769266e91im,
                -3.208437514259822e91 - 3.4756967294995033e93im,
            ),
        ),
        (
            1e-6,
            (
                -7.891378721344026e87 - 1.3961162106473174e90im,
                -5.189149192630166e89 - 6.9748036007885e91im,
                -3.2039250256545005e91 - 3.475787868784581e93im,
            ),
        ),
    )
    for (offset, expected) in references
        sol = solve_radial(-2, 2, 2, 0.7, offset - 30im; lambda = 4)
        @test sol isa GuardedRadialSolution
        @test all(abs(a / b - 1) < 3e-13 for (a, b) in zip(radial(sol, :in, 5.), expected))
        @test analyticity_report(sol).max_acceptance_ratio <= 1
        @test eltype(radial_derivatives(sol, :in, 5., 4)) === ComplexF64
    end
    right = solve_radial(-2, 2, 2, 0.7, 1e-6 - 0.1im; lambda = 4)
    left = solve_radial(-2, 2, 2, 0.7, -1e-6 - 0.1im; lambda = 4)
    projective(a, b) = abs(a[1] * b[2] - a[2] * b[1]) / (norm(a[1:2]) * norm(b[1:2]))
    @test projective(radial(right, :in, 5.), radial(left, :in, 5.)) < 1e-6
    @test projective(radial(right, :up, 5.), radial(left, :up, 5.)) ≈ 0.01460536083 atol = 2e-10
    @test isfinite(green_function(right, 3., 5.))
    @test isfinite(boundary_determinant(right))
    output = zeros(ComplexF64, 6, 3)
    @test radial!(output, right, [10., 3., 5.]) === output
    @test output[4:6, 3] == collect(radial(right, :up, 5.))
    @test_throws DomainError radial(right, :in, 1.)
    @test_throws ArgumentError solve_radial(-2, 2, 2, 0.7, 1e-6 - 0.1im; guard = :invalid)
    @test_throws ConvergenceError JH.lateral_convert(Float64, (big"1e-320" + 0im,))
    @test !JH.lateral_component_agreement((1., 1e-30), (1., 2e-30), 1e-13)
end

@testset "Extreme bank coefficients and exponent range" begin
    # Independent C++ 1024/1536-bit real matching and Julia three-precision
    # complex matching agree on these nonzero, widely separated coefficients.
    sol = solve_radial(-2, 2, 2, 0.7, 1e-8 - 100im; lambda = 4)
    co = connection_coefficients(sol)
    @test co.infinity_in ≈ -3.7992276588895084 + 0.040173272764707627im rtol = 3e-13
    @test co.horizon_in ≈ -8.570247579181822e-79 - 3.471250657856447e-78im rtol = 3e-13
    @test all(isfinite, radial(sol, :in, 5.))
    @test all(isfinite, radial(sol, :up, 5.))
    @test_throws ConvergenceError radial(sol, :in, 10.)
    @test_throws ConvergenceError radial(sol, :up, 10.)
    @test isfinite(wronskian(sol, 10.))
    @test wronskian(sol, 3.) == wronskian(sol, 5.)
    @test isfinite(green_function(sol, 3., 3.))
    @test_throws DomainError radial(sol, :in, 1 + sol.mode.kappa)
end
