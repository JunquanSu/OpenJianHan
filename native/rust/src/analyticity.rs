//! Independent real/imaginary Cauchy--Riemann and derivative acceptance tests.
//! These local numerical tests are necessary checks, not a proof of global analyticity.

use crate::complex::{C, EPS, I, O};
use crate::polynomial::State;

#[derive(Clone, Copy, Debug, Default)]
/// Aggregate of accepted checks only; `ratio<=1` means within the error budget.
pub(crate) struct CrReport {
    pub(crate) count: usize,
    pub(crate) residual: f64,
    pub(crate) ratio: f64,
}

impl CrReport {
    pub(crate) fn merge(&mut self, b: Self) {
        self.count += b.count;
        self.residual = self.residual.max(b.residual);
        self.ratio = self.ratio.max(b.ratio);
    }
}

fn spacing(x: f64) -> f64 {
    let a = x.abs();
    if a == 0. {
        f64::from_bits(1)
    } else {
        f64::from_bits(a.to_bits() + 1) - a
    }
}

/// Sample f along two independent directions around z.
///
/// Richardson extrapolation of five-point stencils estimates f_x and f_y.
/// Holomorphy requires f_x+i*f_y=0, and both must agree with the separately
/// supplied analytic derivative. `None` rejects the candidate; callers shrink
/// or replace it rather than loosening the tolerance.
pub(crate) fn cr_check<F: Fn(C) -> C>(f: F, z: C, radius: f64, der: C) -> Option<CrReport> {
    let radius = radius.min(z.abs()).min((O - z).abs()) / 4.;
    let f0 = f(z);
    let mut scale = radius;
    if der.abs() > 0. && f0.abs() > 0. {
        scale = scale.min((f0 / der).abs());
    }
    let mut h = (radius / 8.).min(EPS.powf(1. / 7.) * scale);
    // A common representable displacement avoids false CR violations when a
    // large coordinate rounds z+h differently along the two axes.
    let sp = spacing(z.re).max(spacing(z.im));
    h = 4. * sp * (h / (4. * sp)).round();
    if h <= 8. * EPS * z.abs().max(f64::MIN_POSITIVE) {
        return None;
    }
    let stencil = |dir: C| -> (C, f64) {
        let fp = f(z + dir * h);
        let fm = f(z - dir * h);
        let fpp = f(z + dir * (2. * h));
        let fmm = f(z - dir * (2. * h));
        let fph = f(z + dir * (h / 2.));
        let fmh = f(z - dir * (h / 2.));
        let coarse = ((fp - fm) * 8. - (fpp - fmm)) / (12. * h);
        let fine = ((fph - fmh) * 8. - (fp - fm)) / (6. * h);
        (
            (fine * 16. - coarse) / 15.,
            [fp, fm, fpp, fmm, fph, fmh, f0]
                .iter()
                .map(|z| z.abs())
                .fold(0., f64::max),
        )
    };
    let (dx, sx) = stencil(O);
    let (dy, sy) = stencil(I);
    let residual = (dx + I * dy).abs();
    let mag = dx.abs().max(dy.abs()).max(der.abs()).max(f64::MIN_POSITIVE);
    let mismatch = (dx - der).abs().max((dy - I * der).abs());
    // The explicit roundoff term scales with |f|/h. It is part of the reported
    // acceptance ratio and is not an adjustable retry tolerance.
    let budget = 500. * EPS.powf(0.8) * mag + 64. * EPS * sx.max(sy) / h;
    let ratio = residual.max(mismatch) / budget;
    if !ratio.is_finite() || ratio > 1. {
        None
    } else {
        Some(CrReport {
            count: 1,
            residual: residual / mag,
            ratio,
        })
    }
}
// The same twelve independent complex samples as cr_check, evaluated together
// so LLVM can vectorize the polynomial arithmetic across sample locations.
// No coefficient identity is substituted for the Cauchy--Riemann stencils.
pub(crate) fn cr_polynomial(
    a: &[C],
    center: C,
    z: C,
    radius: f64,
    state: State,
) -> Option<CrReport> {
    let radius = radius.min(z.abs()).min((O - z).abs()) / 4.;
    let f0 = state[0];
    let der = state[1];
    let mut scale = radius;
    if der.abs() > 0. && f0.abs() > 0. {
        scale = scale.min((f0 / der).abs());
    }
    let sp = spacing(z.re).max(spacing(z.im));
    let h0 = (radius / 8.).min(EPS.powf(1. / 7.) * scale);
    let h = 4. * sp * (h0 / (4. * sp)).round();
    if h <= 8. * EPS * z.abs().max(f64::MIN_POSITIVE) {
        return None;
    }
    let mut re = [0.; 12];
    let mut im = [0.; 12];
    let mut yr = [0.; 12];
    let mut yi = [0.; 12];
    for (dir, start) in [(O, 0), (I, 6)] {
        for (k, offset) in [1., -1., 2., -2., 0.5, -0.5].iter().enumerate() {
            let t = z + dir * (h * offset) - center;
            re[start + k] = t.re;
            im[start + k] = t.im;
        }
    }
    for &c in a.iter().rev() {
        for j in 0..12 {
            let nr = yr[j] * re[j] - yi[j] * im[j] + c.re;
            yi[j] = yr[j] * im[j] + yi[j] * re[j] + c.im;
            yr[j] = nr;
        }
    }
    let get = |j: usize| C::new(yr[j], yi[j]);
    let stencil = |j: usize| {
        let fp = get(j);
        let fm = get(j + 1);
        let fpp = get(j + 2);
        let fmm = get(j + 3);
        let fph = get(j + 4);
        let fmh = get(j + 5);
        let coarse = ((fp - fm) * 8. - (fpp - fmm)) / (12. * h);
        let fine = ((fph - fmh) * 8. - (fp - fm)) / (6. * h);
        (fine * 16. - coarse) / 15.
    };
    let dx = stencil(0);
    let dy = stencil(6);
    let residual = (dx + I * dy).abs();
    let mag = dx.abs().max(dy.abs()).max(der.abs()).max(f64::MIN_POSITIVE);
    let mismatch = (dx - der).abs().max((dy - I * der).abs());
    let mut value_scale = f0.abs();
    for j in 0..12 {
        value_scale = value_scale.max(get(j).abs());
    }
    let budget = 500. * EPS.powf(0.8) * mag + 64. * EPS * value_scale / h;
    let ratio = residual.max(mismatch) / budget;
    if !ratio.is_finite() || ratio > 1. {
        None
    } else {
        Some(CrReport {
            count: 1,
            residual: residual / mag,
            ratio,
        })
    }
}
