// Minimal standalone C++ use of the same C ABI called by Python and Julia.
#include "../include/jianghan.h"

#include <array>
#include <complex>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace {

void check_status(int status) {
    if (status != 0) {
        throw std::runtime_error(jh_last_error());
    }
}

} // namespace

int main() {
    try {
        constexpr int spin = -2;
        constexpr int ell = 2;
        constexpr int azimuthal_mode = 2;
        constexpr double rotation = 0.7;
        constexpr double frequency = 0.5;

        std::array<double, 2> lambda{};
        check_status(jh_separation_constant(spin, ell, azimuthal_mode, rotation * frequency, 0.0,
                                            2.3e-14, lambda.data()));

        // The handle must be destroyed by the library that created it.
        using SolverHandle = std::unique_ptr<void, decltype(&jh_destroy)>;
        SolverHandle solver(jh_create(spin, ell, azimuthal_mode, rotation, frequency, 0.0,
                                      lambda[0], lambda[1], 1e-13, 40),
                            &jh_destroy);
        if (!solver) {
            throw std::runtime_error(jh_last_error());
        }

        std::array<double, 3> radii{3.0, 10.0, 30.0};
        std::array<double, 36> values{};
        constexpr int unit_transmission = 1;
        check_status(jh_eval_batch(solver.get(), radii.data(), radii.size(), unit_transmission,
                                   values.data()));

        // Each row has 12 doubles: six complex values, real/imaginary interleaved.
        // The complex values are Rin, Rin', Rin'', Rup, Rup', Rup''.
        for (size_t i = 0; i < radii.size(); ++i) {
            const double *row = values.data() + 12 * i;
            std::complex<double> rin(row[0], row[1]);
            std::complex<double> rup(row[6], row[7]);
            std::cout << "r=" << radii[i] << " Rin=" << rin << " Rup=" << rup << '\n';
        }

        // The kernel combines the two solutions before narrowing the Green
        // value. This also handles a finite result whose separate factors
        // would overflow or underflow the public Float64 state interface.
        std::array<double, 2> green{};
        check_status(jh_green_function(solver.get(), 10.0, 10.0, green.data()));
        std::cout << "G(10,10)=" << std::complex<double>(green[0], green[1]) << '\n';

        std::array<double, 6> diagnostics{};
        check_status(jh_diagnostics(solver.get(), diagnostics.data()));
        std::cout << "Accepted CR checks: " << diagnostics[0]
                  << "; maximum acceptance ratio: " << diagnostics[2] << '\n';
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
