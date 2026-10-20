using JiangHan

solution = solve_radial(-2, 2, 2, 0.7, 0.5)
println("lambda = ", solution.mode.lambda)
println("Unit-transmission amplitudes: ", amplitudes(solution; normalization = :unit))
println("(Rin, Rin', Rin'') at r=10: ", radial(solution, :in, 10.; normalization = :unit))
println("Rup derivatives through order six: ", radial_derivatives(solution, :up, 10., 6))
println("Residual: ", radial_residual(solution, :in, 10.))
println("Wronskian deviation: ", wronskian_deviation(solution, 10.))
println("Cauchy–Riemann checks: ", analyticity_report(solution))
angular = angular_mode(-2, 2, 2, 0.7 * 0.5)
println("S(cos(theta)=0.3) = ", angular(0.3))
println("Angular derivatives: ", angular_derivatives(angular, 0.3, 3))
println("Green kernel G(5,8) = ", green_function(solution, 5., 8.))
