//! Adaptive continuation of one P basis using Taylor or accepted WKB patches.
//! Every committed patch must pass independent CR checks; WKB also passes truncation and ODE checks.

use crate::analyticity::{cr_check, cr_polynomial, CrReport};
use crate::complex::{C, EPS, I, O, Z};
use crate::mode::RadialMode;
use crate::polynomial::{scalar_series, series, State};
use crate::wkb::WkbExpansion;

/// An accepted local disc. Taylor stores coefficients in `a`; WKB stores its
/// expansion and the weights matching the propagated value and derivative.
#[derive(Clone)]
pub(crate) struct Patch {
    pub(crate) x: C,
    pub(crate) r: f64,
    a: Vec<C>,
    pub(crate) wkb: Option<WkbExpansion>,
    weights: [C; 2],
}

impl Patch {
    pub(crate) fn value(&self, p: &RadialMode, x: C) -> State {
        match &self.wkb {
            None => series(&self.a, x - self.x),
            Some(w) => p.normal_to_p(x, w.weighted(x, self.weights, false)),
        }
    }

    pub(crate) fn physical(&self, p: &RadialMode, x: C) -> State {
        match &self.wkb {
            None => p.radial(x, series(&self.a, x - self.x)),
            Some(w) => p.normal_to_radial(x, w.weighted(x, self.weights, false)),
        }
    }
}

/// Propagate one P basis to `target`, returning accepted discs and diagnostics.
///
/// `tol` is the local truncation target. CR retains its own fixed tolerance and
/// roundoff budget. A rejected candidate is never inserted into the path.
pub(crate) fn continue_path(
    p: &RadialMode,
    x: C,
    y: State,
    target: C,
    tol: f64,
    n: usize,
) -> Result<(Vec<Patch>, State, CrReport), String> {
    continue_impl(p, x, y, target, tol, n, true)
}

/// Stable-direction lateral queries use Taylor without matching a WKB pair.
/// The same independent CR stencil and local truncation target are retained.
pub(crate) fn continue_taylor(
    p: &RadialMode,
    x: C,
    y: State,
    target: C,
    tol: f64,
    n: usize,
) -> Result<(Vec<Patch>, State, CrReport), String> {
    continue_impl(p, x, y, target, tol, n, false)
}

fn continue_impl(
    p: &RadialMode,
    mut x: C,
    mut y: State,
    target: C,
    tol: f64,
    n: usize,
    wkb: bool,
) -> Result<(Vec<Patch>, State, CrReport), String> {
    if !y.iter().all(|z| z.finite()) || y.iter().all(|z| z.abs() == 0.) {
        return Err("zero or nonfinite continuation seed; scaled representation required".into());
    }
    let mut path = Vec::new();
    let mut report = CrReport::default();
    for _ in 0..20000 {
        let distance = (target - x).abs();
        if distance <= 8. * EPS * target.abs().max(1.) {
            return Ok((path, y, report));
        }
        let mut h = (target - x) / distance * distance.min(0.4 * x.abs().min((O - x).abs()));
        // Try WKB only when the prospective step spans enough oscillation.
        // The turning-point distance can reduce h before the acceptance tests.
        if wkb && p.omega.abs() >= 5. && (p.normal_potential(x).sqrt() * h).abs() > 8. {
            let w = WkbExpansion::new(p, x);
            h = h / h.abs() * h.abs().min(w.radius);
            let aa = p.normal_to_p(x, w.weighted(x, [O, Z], false));
            let bb = p.normal_to_p(x, w.weighted(x, [Z, O], false));
            let det = determinant(aa, bb);
            let weights = [
                (y[0] * bb[1] - y[1] * bb[0]) / det,
                (aa[0] * y[1] - aa[1] * y[0]) / det,
            ];
            let trial = p.normal_to_p(x + h, w.weighted(x + h, weights, false));
            let low = p.normal_to_p(x + h, w.weighted(x + h, weights, true));
            let err = (0..3).map(|j| (trial[j] - low[j]).abs()).fold(0., f64::max)
                / trial
                    .iter()
                    .chain(low.iter())
                    .map(|z| z.abs())
                    .fold(f64::MIN_POSITIVE, f64::max);
            let residual = |xx: C, st: State| {
                let ts = [
                    xx * (O - xx) * st[2],
                    scalar_series(&p.b, xx) * st[1],
                    scalar_series(&p.c, xx) * st[0],
                ];
                (ts[0] + ts[1] + ts[2]).abs()
                    / ts.iter().map(|z| z.abs()).fold(f64::MIN_POSITIVE, f64::max)
            };
            // Comparing two truncations alone is insufficient: check the ODE
            // at both the midpoint and endpoint, then sample CR off the path.
            if err.is_finite()
                && err < tol
                && residual(x + h, trial) < 10. * tol
                && residual(
                    x + h / 2.,
                    p.normal_to_p(x + h / 2., w.weighted(x + h / 2., weights, false)),
                ) < 10. * tol
            {
                let mid = x + h / 2.;
                let off = (h.abs() / 16.)
                    .min(1. / (1. + (p.epsilon * p.kappa).abs() + p.tau.abs() / mid.abs()));
                let z = mid + I * h / h.abs() * off;
                let state = p.normal_to_p(z, w.weighted(z, weights, false));
                if let Some(cr) = cr_check(
                    |t| p.normal_to_p_scalar(t, w.scalar(t, weights)),
                    z,
                    h.abs() / 4.,
                    state[1],
                ) {
                    report.merge(cr);
                    path.push(Patch {
                        x,
                        r: h.abs(),
                        a: Vec::new(),
                        wkb: Some(w),
                        weights,
                    });
                    x = x + h;
                    y = trial;
                    continue;
                }
            }
        }
        // WKB rejection falls through to the ordinary-point Taylor recurrence.
        // Coefficients are reusable while h is halved, so retries need no new
        // recurrence and do not alter the current accepted state.
        let a = p.ordinary(x, y[0], y[1], n);
        let mut found = None;
        for _ in 0..100 {
            let trial = series(&a, h);
            let scale = trial[0]
                .abs()
                .max((h * trial[1]).abs())
                .max(y[0].abs())
                .max(EPS * y[1].abs());
            // Reuse consecutive powers, retaining powu's multiplication order.
            // The same four terms still bound the independently computed trial.
            let mut power = h.powu(n - 3);
            let mut tail = 0.;
            for j in n - 3..=n {
                tail += (a[j] * power).abs() * j as f64;
                power = power * h;
            }
            if tail.is_finite() && tail <= tol * scale && trial.iter().all(|z| z.finite()) {
                let mid = x + h / 2.;
                let off = (h.abs() / 16.)
                    .min(1. / (1. + (p.epsilon * p.kappa).abs() + p.tau.abs() / mid.abs()));
                let z = mid + I * h / h.abs() * off;
                let state = series(&a, z - x);
                if let Some(cr) = cr_polynomial(&a, x, z, h.abs() / 4., state) {
                    found = Some((trial, cr));
                    break;
                }
            }
            h = h / 2.;
            if h.abs() <= EPS * x.abs().max(1.) {
                return Err(format!("Taylor/CR step underflow at {},{}", x.re, x.im));
            }
        }
        let (trial, cr) = found.ok_or("Taylor/CR tolerance failure")?;
        report.merge(cr);
        path.push(Patch {
            x,
            r: h.abs(),
            a,
            wkb: None,
            weights: [Z, Z],
        });
        x = x + h;
        y = trial;
    }
    Err("continuation exceeded 20000 patches".into())
}

pub(crate) fn determinant(a: State, b: State) -> C {
    a[0] * b[1] - a[1] * b[0]
}
