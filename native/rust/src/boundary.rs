//! Frobenius horizon seeds and optimally truncated inverse-power infinity seeds.
//! Full series are retained for construction checks; query prefixes only shorten evaluation.

use crate::complex::{real, C, EPS, I, O, Z};
use crate::mode::RadialMode;
use crate::multiprecision::HorizonGerm;
use crate::polynomial::{scalar_series, series, State};
use crate::precision::{log_phase, phase, DoubleDouble, WideComplex};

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
    wide: Option<Vec<WideComplex>>,
    multiprecision: Option<HorizonGerm>,
    rho: C,
    sigma: C,
    pub(crate) radius: f64,
    prefix: [usize; 18],
}

impl BoundarySeries {
    /// Unused Float64 storage in a solution owned by the MPFR path. Its public
    /// methods dispatch to GuardedLateral before accessing these entries. NaNs
    /// make an accidental future use fail closed instead of posing as a basis.
    pub(crate) fn inactive() -> Self {
        let unavailable = C::new(f64::NAN, f64::NAN);
        Self {
            infinity: false,
            outgoing: false,
            a: vec![unavailable],
            wide: None,
            multiprecision: None,
            rho: unavailable,
            sigma: unavailable,
            radius: f64::NAN,
            prefix: [1; 18],
        }
    }

    pub(crate) fn logarithmic_prefactor(&self, x: C) -> WideComplex {
        log_phase(self.sigma, self.rho, Z, x)
    }

    /// Divide by one fixed complex scale before exponentiation. Derivatives are
    /// still of the same function, so independent CR sampling remains valid.
    pub(crate) fn scaled_value(&self, x: C, scale: WideComplex) -> State {
        let [v, mut d, mut d2] = series(&self.a, if self.infinity { O / x } else { x });
        if self.infinity {
            d2 = d2 / x.powu(4) + d * 2. / x.powu(3);
            d = -d / (x * x);
        }
        let f = (self.logarithmic_prefactor(x) - scale).exp();
        let ld = self.sigma + self.rho / x;
        [
            f * v,
            f * (d + ld * v),
            f * (d2 + ld * d * 2. + (ld * ld - self.rho / (x * x)) * v),
        ]
    }

    pub(crate) fn scaled_scalar(&self, x: C, scale: WideComplex) -> C {
        (self.logarithmic_prefactor(x) - scale).exp()
            * scalar_series(&self.a, if self.infinity { O / x } else { x })
    }

    /// Full P basis and x derivatives, including the exponential/power phase.
    pub(crate) fn value(&self, x: C) -> State {
        if let Some(germ) = &self.multiprecision {
            return germ.value(x).map(|z| z.narrow());
        }
        let [v, mut d, mut d2] = match &self.wide {
            Some(a) => wide_series(a, x).map(WideComplex::narrow),
            None => series(&self.a, if self.infinity { O / x } else { x }),
        };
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
        if let Some(germ) = &self.multiprecision {
            return germ.value(x)[0].narrow();
        }
        if let Some(a) = &self.wide {
            let z = WideComplex::from(x);
            let value = a.iter().rev().fold(WideComplex::from(Z), |v, c| v * z + *c);
            return phase(self.sigma, self.rho, Z, x) * value.narrow();
        }
        phase(self.sigma, self.rho, Z, x)
            * scalar_series(&self.a, if self.infinity { O / x } else { x })
    }

    pub(crate) fn physical(&self, p: &RadialMode, x: C) -> State {
        if let Some(germ) = &self.multiprecision {
            return p.radial(x, germ.value(x).map(|z| z.narrow()));
        }
        if self.infinity && x.im == 0. && x.re < 0. {
            return self.physical_infinity(p, x.re, &mut InfinityPhaseContext::new(x.re));
        }
        let [v, mut d, mut d2] = match &self.wide {
            Some(a) => wide_series(a, x).map(WideComplex::narrow),
            None => series(&self.a, if self.infinity { O / x } else { x }),
        };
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

fn wide_series(a: &[WideComplex], x: C) -> [WideComplex; 3] {
    let zero = WideComplex::from(Z);
    let mut state = [zero; 3];
    let z = WideComplex::from(x);
    let two = WideComplex::from(real(2.));
    for c in a.iter().rev() {
        state[2] = state[2] * z + state[1] * two;
        state[1] = state[1] * z + state[0];
        state[0] = state[0] * z + *c;
    }
    state
}

/// Construct the unique regular horizon germ directly near the outer edge of
/// its convergence disc. In the lower half-plane, starting close to x=0 and
/// propagating outward amplifies the other Frobenius power x^rho. Increasing
/// the ordinary continuation order cannot repair that initial-value problem.
///
/// Double-double recurrence/summation resolves cancellation in the germ. Tail
/// and summation-condition bounds, consecutive truncations, and independent CR
/// are separate checks; an unresolved germ is an error, never an ODE-only pass.
pub(crate) fn horizon_regular_wide(p: &RadialMode, tol: f64) -> Result<BoundarySeries, String> {
    if p.omega.im.abs() > 40. {
        return horizon_regular_mpfr(p, tol);
    }
    let wide = WideComplex::from;
    let e = wide(p.epsilon);
    let k = wide(real(p.kappa));
    let t = (e - wide(real(p.m as f64 * p.a))) / k;
    let i = wide(I);
    let one = wide(O);
    let b = [
        wide(real(1. - p.s)) - i * (e + t),
        (one - i * e * k - i * t) * wide(real(-2.)),
        -i * e * k * wide(real(2.)),
    ];
    let c = [
        wide(p.lambda) - e * e
            + i * e * k * wide(real(1. - 2. * p.s))
            + wide(real(p.s * (p.s + 1.)))
            + t * (i + t),
        e * k * wide(real(2.)) * (-i + i * wide(real(p.s)) + e - t),
    ];
    let radius: f64 = 0.85;
    let x = real(-radius);
    let mut a = vec![one];
    let mut previous = [Z; 3];
    // Before n crosses the second Frobenius index, a tiny tail can be only a
    // temporary trough: later recurrence coefficients may grow enormously.
    let minimum_order = (2. * (O - p.b[0]).abs()).ceil() as usize + 64;
    for n in 1..=2048 {
        let u = wide(real((n - 1) as f64));
        let mut v = (-u * (u - one) + b[1] * u + c[0]) * a[n - 1];
        if n >= 2 {
            v = v + (b[2] * (u - one) + c[1]) * a[n - 2];
        }
        let den = wide(real(n as f64)) * (u + b[0]);
        if den.narrow().abs() == 0. {
            return Err("resonant regular horizon germ".into());
        }
        a.push(-v / den);
        if !a[n].narrow().finite() {
            return Err("regular horizon germ coefficients exceed dynamic range".into());
        }
        if n < minimum_order || n % 32 != 0 {
            continue;
        }
        let state = wide_series(&a, x).map(WideComplex::narrow);
        let magnitude = state.iter().map(|z| z.abs()).fold(0., f64::max);
        let mut power = 1.;
        let mut bound = 0.;
        let mut tail = 0.;
        for (j, coefficient) in a.iter().enumerate() {
            let term = coefficient.narrow().abs()
                * power
                * (1f64)
                    .max(j as f64 / radius)
                    .max((j * j.saturating_sub(1)) as f64 / (radius * radius));
            bound += term;
            if j + 16 > n {
                tail += term;
            }
            power *= radius;
        }
        let difference = (0..3)
            .map(|j| (state[j] - previous[j]).abs())
            .fold(0., f64::max);
        previous = state;
        if magnitude > 0. && tail < tol * magnitude && difference < tol * magnitude {
            // A conservative two-word roundoff budget; tail convergence alone
            // cannot accept catastrophic cancellation of huge coefficients.
            if 64. * n as f64 * EPS * EPS * bound > tol * magnitude {
                return Err("regular horizon germ needs more than double-double precision".into());
            }
            return Ok(BoundarySeries {
                infinity: false,
                outgoing: false,
                a: a.iter().map(|z| z.narrow()).collect(),
                wide: Some(a),
                multiprecision: None,
                rho: Z,
                sigma: Z,
                radius,
                prefix: [n + 1; 18],
            });
        }
    }
    Err("regular horizon germ failed to converge at x=-0.85".into())
}

fn horizon_regular_mpfr(p: &RadialMode, tol: f64) -> Result<BoundarySeries, String> {
    if !crate::multiprecision::thread_safe_runtime() {
        return Err("MPFR runtime must provide thread-local state".into());
    }
    let radius = 0.85;
    let order = 2048usize.max((4. * (O - p.b[0]).abs()).ceil() as usize);
    if order > 8192 {
        return Err("horizon germ exceeds validated multiprecision order budget".into());
    }
    let low = HorizonGerm::new(p, 256, order);
    let high = HorizonGerm::new(p, 384, order);
    let a = low.value(real(-radius));
    let b = high.value(real(-radius));
    let shorter = crate::multiprecision::series(&high.coefficients[..order - 127], real(-radius));
    for j in 0..3 {
        if a[j].sub(&b[j]).div(&b[j]).abs() > tol || shorter[j].sub(&b[j]).div(&b[j]).abs() > tol {
            return Err("horizon germ did not agree across MPFR precisions and orders".into());
        }
    }
    Ok(BoundarySeries {
        infinity: false,
        outgoing: false,
        a: Vec::new(),
        wide: None,
        multiprecision: Some(high),
        rho: Z,
        sigma: Z,
        radius,
        prefix: [0; 18],
    })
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
        wide: None,
        multiprecision: None,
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
        wide: None,
        multiprecision: None,
        rho,
        sigma,
        radius,
        prefix,
    })
}
