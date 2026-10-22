#ifndef JIANGHAN_H
#define JIANGHAN_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
/*
 * Independent C++ and Rust implementations export the same ABI.
 *
 * Coordinates: G=c=M=1; r is the physical Boyer-Lindquist radius, r > r_+.
 * Complex values: adjacent [real, imaginary] doubles; no language-specific
 * complex types cross the boundary.
 *
 * Ownership: jh_create returns an owned opaque handle. Destroy it exactly once
 * with the same library. Queries borrow it; they do not take ownership.
 * Concurrent read-only queries need separate output buffers and must not race
 * jh_destroy. Raw callers are responsible for valid pointers and buffer sizes.
 *
 * Errors: jh_create returns NULL; status-returning functions return 0 on success
 * and nonzero on failure. Read jh_last_error immediately on the same thread.
 * The message remains valid until the next call on that thread. A failed query
 * may have partially filled its output; discard that output.
 */

/* Construction and ownership.
 * lambda is explicit so callers can separate angular and radial initialization.
 * tolerance controls local acceptance; it is not a global relative error bound.
 * Every accepted boundary seed and continuation patch must pass CR checks.
 */
void *jh_create(int s, int l, int m, double a, double omega_re, double omega_im, double lambda_re,
                double lambda_im, double tolerance, int order);
void jh_destroy(void *handle);
const char *jh_last_error(void);

/* Radial evaluation.
 * out[12]: Rin, Rin', Rin'', Rup, Rup', Rup'', complex interleaved.
 * All derivatives are with respect to physical r.
 * unit=0: paper leading P coefficient 1; unit=1: transmission amplitude 1.
 */
int jh_eval(const void *handle, double r, int unit, double *out);
/* Same output, n contiguous rows of 12 doubles. No per-point FFI calls.
 * r points to n input radii; out points to 12*n writable doubles.
 * The input and output ranges must not overlap.
 */
int jh_eval_batch(const void *handle, const double *r, size_t n, int unit, double *out);
/* Matching, amplitudes and diagnostics.
 * out[12]: Binc, Bref, Btrans, Cinc, Cref, Ctrans, complex interleaved.
 */
int jh_amplitudes(const void *handle, int unit, double *out);
/* out[6]: CR checks, maximum CR residual, maximum acceptance ratio,
   number of Taylor patches, number of WKB patches, CR tolerance.
   All accepted continuation patches and boundary seeds MUST pass independent
   real/imaginary-direction CR and derivative checks. */
int jh_diagnostics(const void *handle, double *out);
/* Higher derivatives in r: orders 0 through n, with 0 <= n <= 100.
 * branch=0 (in), 1 (up); out contains 2*(n+1) doubles.
 */
int jh_derivatives(const void *handle, int branch, double r, int n, int unit, double *out);
/* Native angular solve at c=a*omega; out[2] is lambda=A+c*c-2*m*c. */
int jh_separation_constant(int s, int l, int m, double c_re, double c_im, double tolerance,
                           double *out);
/* out[8]: four complex P-basis connections in this order:
 * infinity_in, infinity_out, horizon_in, horizon_out.
 */
int jh_connections(const void *handle, double *out);
/* out[4]: real cancellation estimates for matching determinants, same order.
 * A large estimate warns that a tiny reflected amplitude may be unresolved.
 */
int jh_connection_condition(const void *handle, double *out);
/* out[2]: complex modified-boundary determinant.
 * rho_h=rho_inf=0 gives the standard QNM condition.
 */
int jh_boundary_determinant(const void *handle, double rho_h_re, double rho_h_im, double rho_inf_re,
                            double rho_inf_im, double *out);
/* out[2]: complex radial Green function, Delta(rprime)^s*Rin(min)*Rup(max)/W.
 * The guarded kernels combine their full-range internal states before narrowing;
 * representable Green functions need not require representable individual R's.
 * This additive symbol is optional when loading older libraries.
 */
int jh_green_function(const void *handle, double r, double rprime, double *out);
/* Version and supported algorithms; borrowed immutable process-lifetime string. */
const char *jh_version(void);
#ifdef __cplusplus
}
#endif
#endif
