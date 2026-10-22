// Standalone diagnostic: retain an independently larger arithmetic budget
// when testing the extreme lateral modes beyond the regular ±30i sweep.
#include "../native/cpp/detail/wide_lateral_solver.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>

int main(int argc, char **argv) {
    try {
        double real = argc > 1 ? std::stod(argv[1]) : 1e-8;
        double imag = argc > 2 ? std::stod(argv[2]) : -100;
        TeukolskyMode mode(-2, 2, 2, .7, Complex(real, imag), 4.);
        const auto start = std::chrono::steady_clock::now();
        WideLateralSolver<1024> primary(mode, 1.15, 0);
        std::cout << "primary_ready,"
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
                  << std::endl;
        WideLateralSolver<1536> check(mode, 1.15 * 1.05, 8);
        std::cout << "verification_ready,"
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
                  << std::endl;
        auto compare = [](const auto &a, const auto &b, const char *kind, double r) {
            for (size_t j = 0; j < a.size(); ++j) {
                std::cout << kind << ',' << r << ',' << j << ',' << a[j].real() << ','
                          << a[j].imag() << ','
                          << std::abs(a[j] - b[j]) / std::max(std::abs(b[j]), minimum_normal)
                          << std::endl;
            }
        };
        std::cout << std::setprecision(17);
        compare(primary.connections(), check.connections(), "connection", 0);
        compare(primary.amplitudes(false), check.amplitudes(false), "amplitude", 0);
        for (double r : {3., 5., 10.}) {
            for (int branch = 0; branch < 2; ++branch) {
                try {
                    compare(primary.evaluate(branch, r, false), check.evaluate(branch, r, false),
                            branch ? "up" : "in", r);
                } catch (const std::exception &error) {
                    std::cout << "error," << r << ',' << branch << ',' << error.what() << std::endl;
                }
            }
        }
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
