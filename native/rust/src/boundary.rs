//! Frobenius horizon seeds and optimally truncated inverse-power infinity seeds.
//! Full series are retained for construction checks; query prefixes only shorten evaluation.

use crate::complex::{real, C, EPS, I, O, Z};
use crate::mode::RadialMode;
use crate::polynomial::{scalar_series, series, State};
use crate::precision::{phase, DoubleDouble, WideComplex};

/// P(x)=exp(sigma*x)(-x)^rho times a polynomial in x or 1/x.
///
/// Horizon `radius` is an outer validity bound; infinity `radius` is an inner
/// validity bound. Prefix lengths are query-only optimizations. Construction
/// residuals and CR checks always evaluate the full stored polynomial.
#[derive(Clone)]
pub(crate) struct BoundarySeries {
    infinity: bool,
    outgoing: bool,
    a: Vec<C>,
    rho: C,
    sigma: C,
    pub(crate) radius: f64,
    prefix: [usize; 18],
}

impl BoundarySeries {
    /// Full P basis and x derivatives, including the exponential/power phase.
    pub(crate) fn value(&self, x: C) -> State {
        let [v, mut d, mut d2] = series(&self.a, if self.infinity { O / x } else { x });
        if self.infinity {
            d2 = d2 / x.powu(4) + d * 2. / x.powu(3);
            d = -d / (x * x);
        }
        let f = phase(self.sigma, self.rho, Z, x);
        let ld = self.sigma + self.rho / x;
        [
            f * v,
            f * (d + ld * v),
            f * (d2 + ld * d * 2. + (ld * ld - self.rho / (x * x)) * v),
        ]
    }

    /// Value-only evaluation for independent CR sampling; no unused derivatives.
    pub(crate) fn scalar(&self, x: C) -> C {
        phase(self.sigma, self.rho, Z, x)
            * scalar_series(&self.a, if self.infinity { O / x } else { x })
    }

    pub(crate) fn physical(&self, p: &RadialMode, x: C) -> State {
        if self.infinity && x.im == 0. && x.re < 0. {
            return self.physical_infinity(p, x.re, &mut InfinityPhaseContext::new(x.re));
        }
        let [v, mut d, mut d2] = series(&self.a, if self.infinity { O / x } else { x });
        if self.infinity {
            d2 = d2 / x.powu(4) + d * 2. / x.powu(3);
            d = -d / (x * x);
        }
        let aa = self.rho - p.s - I * (p.epsilon + p.tau) / 2.;
        let bb = I * (p.epsilon - p.tau) / 2.;
        let sig = self.sigma + I * p.epsilon * p.kappa;
        let f = phase(sig, aa, bb, x);
        let l = sig + aa / x - bb / (O - x);
        let lp = -aa / (x * x) - bb / ((O - x) * (O - x));
        [
            f * v,
            -f * (d + l * v) / (2. * p.kappa),
            f * (d2 + l * d * 2. + (l * l + lp) * v) / (4. * p.kappa * p.kappa),
        ]
    }

    fn physical_infinity(
        &self,
        p: &RadialMode,
        xr: f64,
        phase: &mut InfinityPhaseContext,
    ) -> State {
        let bin = (((-xr) / self.radius).log2().floor().max(0.) as usize).min(17);
        let [v, dy, ddy] = series(&self.a[..self.prefix[bin]], real(1. / xr));
        let d = -dy / (xr * xr);
        let d2 = ddy / xr.powi(4) + dy * (2. / xr.powi(3));
        let sig = if self.outgoing {
            -I * p.epsilon * p.kappa
        } else {
            I * p.epsilon * p.kappa
        };
        let alpha = if self.outgoing {
            real(-2. * p.s - 1.) + I * p.epsilon
        } else {
            -O - I * p.epsilon
        };
        let eta = I * (p.epsilon - p.tau) / 2.;
        let f = phase.evaluate(sig, alpha, eta);
        let l = sig + alpha / xr + eta / (xr * (xr - 1.));
        let lp = -alpha / (xr * xr) - eta * ((2. * xr - 1.) / (xr * xr * (xr - 1.).powi(2)));
        [
            f * v,
            -f * (d + l * v) / (2. * p.kappa),
            f * (d2 + l * d * 2. + (l * l + lp) * v) / (4. * p.kappa * p.kappa),
        ]
    }
}

/// Logarithms shared only within one physical query, never across modes or x.
/// Combining T(x) with the infinity P phase replaces cancelling logarithms by
/// log1p(-1/x). Each wave retains its own guard decision and exact phase formula.
struct InfinityPhaseContext {
    x: f64,
    log_x: f64,
    log_correction: f64,
    wide_logs: Option<(DoubleDouble, DoubleDouble)>,
}

impl InfinityPhaseContext {
    fn new(x: f64) -> Self {
        Self {
            x,
            log_x: (-x).ln(),
            log_correction: (-1. / x).ln_1p(),
            wide_logs: None,
        }
    }

    fn evaluate(&mut self, sig: C, alpha: C, eta: C) -> C {
        let aa = sig * self.x;
        let bb = alpha * self.log_x;
        let cc = eta * self.log_correction;
        if aa.abs().max(bb.abs()).max(cc.abs()) > 128. {
            let (lx, lm) = *self.wide_logs.get_or_insert_with(|| {
                (
                    DoubleDouble::from(-self.x).ln(),
                    (DoubleDouble::from(1.) - DoubleDouble::from(1.) / DoubleDouble::from(self.x))
                        .ln(),
                )
            });
            WideComplex(
                DoubleDouble::from(sig.re) * DoubleDouble::from(self.x)
                    + DoubleDouble::from(alpha.re) * lx
                    + DoubleDouble::from(eta.re) * lm,
                DoubleDouble::from(sig.im) * DoubleDouble::from(self.x)
                    + DoubleDouble::from(alpha.im) * lx
                    + DoubleDouble::from(eta.im) * lm,
            )
            .exp()
        } else {
            (aa + bb + cc).exp()
        }
    }
}

/// Both infinity waves at a real exterior point, sharing their logarithms.
/// Their polynomials and physical second derivatives remain independent.
pub(crate) fn physical_infinity_pair(
    incoming: &BoundarySeries,
    outgoing: &BoundarySeries,
    p: &RadialMode,
    x: f64,
) -> [State; 2] {
    let mut phase = InfinityPhaseContext::new(x);
    [
        incoming.physical_infinity(p, x, &mut phase),
        outgoing.physical_infinity(p, x, &mut phase),
    ]
}

/// Unit-leading-coefficient Frobenius seed; `out=false` selects horizon ingoing.
pub(crate) fn horizon(
    p: &RadialMode,
    out: bool,
    n: usize,
    tol: f64,
) -> Result<BoundarySeries, String> {
    let rho = if out { O - p.b[0] } else { Z };
    let mut a = vec![Z; n + 1];
    a[0] = O;
    for j in 1..=n {
        let u = rho + (j - 1) as f64;
        let mut v = (-u * (u - O) + p.b[1] * u + p.c[0]) * a[j - 1];
        if j >= 2 {
            v = v + (p.b[2] * (u - O) + p.c[1]) * a[j - 2];
        }
        let den = (rho + j as f64) * (rho + (j - 1) as f64 + p.b[0]);
        if den.abs() == 0. {
            return Err("resonant horizon recurrence".into());
        }
        a[j] = -v / den;
    }
    let mut rad: f64 = 0.6;
    for j in n - 3..=n {
        if a[j].abs() > 0. {
            rad = rad.min((tol / a[j].abs()).powf(1. / j as f64));
        }
    }
    Ok(BoundarySeries {
        infinity: false,
        outgoing: out,
        a,
        rho,
        sigma: Z,
        radius: 0.8 * rad,
        prefix: [n + 1; 18],
    })
}

/// Choose the inverse-power truncation and validate its own transformed ODE.
///
/// Low frequencies start farther away and continue inward. Starting close to
/// the horizon and marching an outgoing infinity solution outward can amplify
/// a tiny contaminating solution.
pub(crate) fn infinity(p: &RadialMode, out: bool, tol: f64) -> Result<BoundarySeries, String> {
    let sigma = if out {
        -I * p.epsilon * (2. * p.kappa)
    } else {
        Z
    };
    let rho = if out {
        I * p.epsilon - p.s + I * p.tau - 1.
    } else {
        -I * p.epsilon + p.s + I * p.tau - 1.
    };
    let b2 = p.b[2] - sigma * 2.;
    let b1 = p.b[1] + sigma * 2. - rho * 2.;
    let b0 = p.b[0] + rho * 2.;
    let c0 = sigma * rho * 2. - rho * (rho - O) + p.b[0] * sigma + p.b[1] * rho + p.c[0];
    let cm = rho * (rho - O + p.b[0]);
    let mut a = vec![Z; 181];
    a[0] = O;
    for j in 1..=180 {
        let mut v = (real(-(((j - 1) * j) as f64)) - b1 * (j - 1) as f64 + c0) * a[j - 1];
        if j >= 2 {
            v = v + (real(((j - 2) * (j - 1)) as f64) - b0 * (j - 2) as f64 + cm) * a[j - 2];
        }
        a[j] = v / (b2 * j as f64);
    }
    let (mut best, mut n) = (f64::INFINITY, 12);
    let log_tolerance = tol.ln();
    for j in 12..=180 {
        let mag = a[j].abs();
        if !mag.is_finite() {
            break;
        }
        if mag > 0. {
            let r = ((mag.ln() - log_tolerance) / j as f64).exp();
            if r < best {
                best = r;
                n = j;
            }
        }
    }
    if !best.is_finite() {
        return Err("no finite infinity truncation".into());
    }
    a.truncate(n + 1);
    let mut radius = (1.15 * best).max(2.);
    let mut accepted = false;
    for _ in 0..100 {
        let x = real(-radius);
        let [y, dy, dy2] = series(&a, O / x);
        let d2 = dy2 / x.powu(4) + dy * 2. / x.powu(3);
        let d = -dy / (x * x);
        let ts = [
            x * (O - x) * d2,
            (b0 + b1 * x + b2 * x * x) * d,
            (c0 + cm / x) * y,
        ];
        let err = (ts[0] + ts[1] + ts[2]).abs()
            / ts.iter().map(|z| z.abs()).fold(f64::MIN_POSITIVE, f64::max);
        if err < tol.max(50. * EPS) {
            accepted = true;
            break;
        }
        radius *= 1.1;
    }
    if !accepted {
        return Err("infinity residual did not converge".into());
    }
    let mut prefix = [a.len(); 18];
    let magnitudes: Vec<f64> = a.iter().map(|z| z.abs()).collect();
    for bin in 0..18 {
        let r = radius * 2f64.powi(bin as i32);
        let mut tail = 0.;
        let mut count = a.len();
        for j in (1..a.len()).rev() {
            let next = tail + magnitudes[j] * r.powi(-(j as i32)) * (j * (j + 1)) as f64;
            if next > EPS {
                break;
            }
            tail = next;
            count = j;
        }
        prefix[bin] = count;
    }
    Ok(BoundarySeries {
        infinity: true,
        outgoing: out,
        a,
        rho,
        sigma,
        radius,
        prefix,
    })
}
