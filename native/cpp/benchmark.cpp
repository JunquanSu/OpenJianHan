#include "../include/jianghan.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}

double median(std::vector<double> x) {
    std::sort(x.begin(), x.end());
    size_t n = x.size();
    return (x[(n - 1) / 2] + x[n / 2]) / 2;
}

volatile double sink = 0;

int main(int argc, char **argv) {
    int samples = argc > 1 ? std::atoi(argv[1]) : 10;
    if (samples < 1) {
        return 2;
    }
    std::ifstream input(argc > 2 ? argv[2] : "native/testdata/modes.csv");
    std::string line;
    std::getline(input, line);
    std::cout << "backend,id,a,omega_re,omega_im,init_seconds,scalar_1000_seconds,batch_1000_"
                 "seconds,cr_checks,taylor_patches,wkb_patches,checksum\n"
              << std::setprecision(17);
    while (std::getline(input, line)) {
        std::stringstream stream(line);
        std::string field;
        std::vector<double> v;
        while (std::getline(stream, field, ',')) {
            v.push_back(std::stod(field));
        }
        if (v.size() != 9) {
            return 3;
        }
        // CSV order: id, s, l, m, a, omega_re, omega_im, lambda_re, lambda_im.
        // Lambda is supplied explicitly so this timer measures radial setup.
        auto create = [&]() {
            void *h =
                jh_create(int(v[1]), int(v[2]), int(v[3]), v[4], v[5], v[6], v[7], v[8], 1e-13, 40);
            if (!h) {
                std::cerr << v[0] << ": " << jh_last_error() << '\n';
                std::exit(4);
            }
            return h;
        };
        void *h = create();
        double rp = 1 + std::sqrt((1 - v[4]) * (1 + v[4]));
        std::vector<double> r(1000), out(12000);
        for (int k = 0; k < 1000; ++k) {
            r[k] = 2 * rp + 18 * rp * k / 999.;
        }
        auto evaluate = [&](bool batch) {
            double sum = 0;
            if (batch) {
                if (jh_eval_batch(h, r.data(), r.size(), 0, out.data())) {
                    std::cerr << jh_last_error() << '\n';
                    std::exit(5);
                }
            } else {
                for (int k = 0; k < 1000; ++k) {
                    if (jh_eval(h, r[k], 0, out.data() + 12 * k)) {
                        std::cerr << jh_last_error() << '\n';
                        std::exit(6);
                    }
                }
            }
            // Consume every real/imaginary component of all six outputs. Timing
            // only R while ignoring derivatives permits dead-code elimination.
            for (double x : out) {
                sum += x;
            }
            if (!std::isfinite(sum)) {
                std::cerr << "nonfinite checksum\n";
                std::exit(7);
            }
            sink = sum;
            return sum;
        };
        // Warm both calling paths before recording medians. Every initialization
        // sample creates a fresh handle; no boundary seeds or CR checks are reused.
        evaluate(false);
        evaluate(true);
        std::vector<double> init, scalar, batch;
        double checksum = 0;
        for (int j = 0; j < samples; ++j) {
            auto t = Clock::now();
            void *p = create();
            init.push_back(elapsed(t));
            jh_destroy(p);
            t = Clock::now();
            checksum = evaluate(false);
            scalar.push_back(elapsed(t));
            t = Clock::now();
            checksum = evaluate(true);
            batch.push_back(elapsed(t));
        }
        double diag[6];
        jh_diagnostics(h, diag);
        std::cout << "cpp," << v[0] << ',' << v[4] << ',' << v[5] << ',' << v[6] << ','
                  << median(init) << ',' << median(scalar) << ',' << median(batch) << ',' << diag[0]
                  << ',' << diag[3] << ',' << diag[4] << ',' << checksum << '\n';
        jh_destroy(h);
    }
}
