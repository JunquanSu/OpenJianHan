using JiangHan

setprecision(192) do
    mode = TeukolskyMode(
        -2,
        2,
        2,
        big"0.99",
        Complex{BigFloat}(big"0.4", -big"0.08");
        angular_tol = big"1e-38",
    )
    solution = solve_radial(mode; tol = big"1e-32", order = 72, low_frequency_bits = 256)
    for r in (big"2", big"20", big"200")
        println((
            r = r,
            residual = radial_residual(solution, :up, r),
            W_error = wronskian_deviation(solution, r),
            W_condition = wronskian_condition(solution, r),
        ))
    end
end
