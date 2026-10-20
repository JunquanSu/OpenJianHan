// Test-only access to private guard arithmetic; never linked into the public library.
#include "detail/guarded_phase.hpp"

extern "C" void phase_log(double h, double l, double *out) {
    auto v = log_double_double(DoubleDouble(h, l));
    out[0] = v.high;
    out[1] = v.low;
}

extern "C" void phase_atan(double h, double l, double *out) {
    auto v = atan_positive_double_double(DoubleDouble(h, l));
    out[0] = v.high;
    out[1] = v.low;
}

extern "C" void phase_value(const double *in, double *out) {
    auto v =
        guarded_phase_prefactor({in[0], in[1]}, {in[2], in[3]}, {in[4], in[5]}, {in[6], in[7]});
    out[0] = v.real();
    out[1] = v.imag();
}
