//! Stable directions and explicit amplitude scales for complex-frequency queries.
//! A local ODE/CR test does not detect a contaminating homogeneous solution;
//! boundary choice and propagation direction are separate numerical obligations.

use crate::analyticity::cr_check;
use crate::boundary::BoundarySeries;
use crate::complex::{real, C, EPS, O};
use crate::continuation::continue_taylor;
use crate::mode::RadialMode;
use crate::polynomial::State;
use crate::precision::WideComplex;

pub(crate) fn near_axis(omega: C) -> bool {
    omega.re != 0.
        && omega.im != 0.
        && (omega.re.abs() <= omega.im.abs() / 4. || omega.abs() < 0.01)
}

/// Balance the complete leading ratio, including the Coulomb power. A pure
/// oscillatory exponential ray alone is badly unbalanced for imaginary omega.
/// Keep the lateral half-plane fixed so no spatial logarithm cut is crossed.
pub(crate) fn balanced_seed(p: &RadialMode, radius: f64) -> Result<C, String> {
    let ray = -real(radius)
        * (-crate::complex::I * (p.omega.re.signum() * p.omega.im.atan2(p.omega.re.abs()))).exp();
    let v = radius.copysign(ray.im);
    let mut u = ray.re;
    let sigma = -crate::complex::I * p.epsilon * (2. * p.kappa);
    let power = crate::complex::I * p.epsilon * 2. - 2. * p.s;
    for _ in 0..80 {
        let x = C::new(u, v);
        let mismatch = (sigma * x + power * (-x).ln()).re;
        let derivative = (sigma + power / x).re;
        if !derivative.is_finite() || derivative == 0. {
            return Err("cannot balance infinity seed".into());
        }
        let step = (mismatch / derivative).clamp(-radius, radius);
        u -= step;
        if step.abs() <= 32. * EPS * u.abs().max(1.) {
            return Ok(C::new(u, v));
        }
    }
    Err("infinity seed balance failed to converge".into())
}

/// Recessive outgoing infinity solution in the upper frequency half-plane.
/// Moving inward damps the independent growing wave; moving outward from a
/// nearby matching point would exponentially magnify its roundoff admixture.
pub(crate) fn inward_outgoing(
    p: &RadialMode,
    boundary: &BoundarySeries,
    target: C,
    tol: f64,
    order: usize,
) -> Result<State, String> {
    if p.omega.im <= 0. || target.im != 0. || target.re >= 0. {
        return Err("inward outgoing query requires upper-half-plane exterior mode".into());
    }
    if -target.re >= boundary.radius {
        return Ok(boundary.physical(p, target));
    }
    let x = real(-1.2 * boundary.radius);
    let scale = boundary.logarithmic_prefactor(x);
    let state = boundary.scaled_value(x, scale);
    cr_check(
        |z| boundary.scaled_scalar(z, scale),
        x,
        x.abs().min((O - x).abs()) / 2.,
        state[1],
    )
    .ok_or("scaled infinity seed failed independent Cauchy-Riemann check")?;
    propagate_scaled(p, x, state, scale, target, tol, order)
}

/// The lower-half-plane regular germ must define Rin at every query. Matching
/// through a contaminated infinity-in basis would replace its normalization.
pub(crate) fn outward_regular(
    p: &RadialMode,
    boundary: &BoundarySeries,
    target: C,
    tol: f64,
    order: usize,
) -> Result<State, String> {
    if target.abs() <= boundary.radius {
        return Ok(boundary.physical(p, target));
    }
    let x = real(-boundary.radius);
    let state = boundary.value(x);
    let reference = state.iter().map(|z| z.abs()).fold(0., f64::max);
    if !reference.is_finite() || reference == 0. {
        return Err("regular horizon seed requires extended dynamic range".into());
    }
    cr_check(
        |z| boundary.scalar(z) / reference,
        x,
        x.abs() / 2.,
        state[1] / reference,
    )
    .ok_or("regular horizon seed failed independent Cauchy-Riemann check")?;
    propagate_scaled(p, x, state, WideComplex::from(real(0.)), target, tol, order)
}

fn propagate_scaled(
    p: &RadialMode,
    mut x: C,
    mut state: State,
    mut scale: WideComplex,
    target: C,
    tol: f64,
    order: usize,
) -> Result<State, String> {
    // Constant rescaling leaves the equation and CR unchanged. Rescale between
    // finite segments so neither P nor its derivatives silently underflow.
    for _ in 0..20000 {
        let size = state.iter().map(|z| z.abs()).fold(0., f64::max);
        if !size.is_finite() || size == 0. {
            return Err("scaled infinity continuation lost its nonzero state".into());
        }
        state = state.map(|z| z / size);
        scale = scale + WideComplex::from(real(size.ln()));
        let distance = (target - x).abs();
        if distance <= 8. * EPS * target.abs().max(1.) {
            let result = p.radial_scaled(target, state, scale);
            if result.iter().all(|z| z.finite()) && result.iter().any(|z| z.abs() > 0.) {
                return Ok(result);
            }
            return Err("physical outgoing result exceeds Float64 dynamic range".into());
        }
        let step = distance.min(0.2 * x.abs().min((O - x).abs()));
        let next = x + (target - x) / distance * step;
        let (_, value, _) = continue_taylor(p, x, state, next, tol, order)?;
        x = next;
        state = value;
    }
    Err("scaled infinity continuation exceeded segment limit".into())
}
