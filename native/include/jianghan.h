#ifndef JIANGHAN_H
#define JIANGHAN_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Independent C++ and Rust implementations export the same ABI.
   Complex numbers are always [real, imaginary]; no C++/Rust types cross ABI.
   lambda is supplied explicitly to separate angular and radial work.
   Errors: create returns NULL; other functions return nonzero.
   jh_last_error() remains valid until the next call on the same thread.
   Handles must be destroyed by the library that created them. */
void *jh_create(int s, int l, int m, double a, double omega_re,
                double omega_im, double lambda_re, double lambda_im,
                double tolerance, int order);
void jh_destroy(void *handle);
const char *jh_last_error(void);
/* out[12]: Rin,Rin',Rin'',Rup,Rup',Rup'', each complex interleaved.
   unit=0: paper leading P coefficient 1; unit=1: transmission amplitude 1. */
int jh_eval(const void *handle, double r, int unit, double *out);
/* Same output, contiguous rows of 12 doubles. No per-point FFI calls. */
int jh_eval_batch(const void *handle, const double *r, size_t n,
                  int unit, double *out);
/* out[12]: Binc,Bref,Btrans,Cinc,Cref,Ctrans. */
int jh_amplitudes(const void *handle, int unit, double *out);
/* out[6]: CR checks, maximum CR residual, maximum acceptance ratio,
   number of Taylor patches, number of WKB patches, CR tolerance.
   All accepted continuation patches and boundary seeds MUST pass independent
   real/imaginary-direction CR and derivative checks. */
int jh_diagnostics(const void *handle, double *out);
/* Optional higher derivatives: branch=0 (in), 1 (up); 2*(n+1) doubles. */
int jh_derivatives(const void *handle, int branch, double r, int n,
                   int unit, double *out);
/* Native angular solve; out[2] is lambda=A+c*c-2*m*c. */
int jh_separation_constant(int s, int l, int m, double c_re, double c_im,
                           double tolerance, double *out);
/* Four P-basis connections: infinity_in, infinity_out, horizon_in, horizon_out. */
int jh_connections(const void *handle, double *out);
/* Cancellation condition number of each matching determinant, same order. */
int jh_connection_condition(const void *handle, double *out);
/* Modified-boundary determinant. rho_h=rho_inf=0 gives standard QNM condition. */
int jh_boundary_determinant(const void *handle, double rho_h_re, double rho_h_im,
                            double rho_inf_re, double rho_inf_im, double *out);
/* Version and supported algorithms; immutable string. */
const char *jh_version(void);
#ifdef __cplusplus
}
#endif
#endif
