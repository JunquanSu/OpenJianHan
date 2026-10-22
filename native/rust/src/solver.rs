//! Construction, matching, caching, and physical evaluation of the global solution.
//! The four basis slots are horizon-in, horizon-out, infinity-in, infinity-out.

use crate::analyticity::{cr_check, CrReport};
use crate::boundary::{horizon, infinity, physical_infinity_pair, BoundarySeries};
use crate::complex::{real, C, EPS, I, O, Z};
use crate::continuation::{continue_path, continue_taylor, determinant, Patch};
use crate::mode::RadialMode;
use crate::polynomial::{combine, ode_series, poly_mul, poly_shift, State};
use crate::precision::phase;

/// Real-axis sweep index preserving the first-covering-disc rule.
///
/// Separate endpoint and open-interval entries preserve overlap precedence.
/// Complex discs are projected onto the real query axis with outward rounding.
/// The chosen disc is checked again to reject conservative interval edges.
struct RealPatchIndex {
    bounds: Vec<f64>,
    points: Vec<usize>,
    intervals: Vec<usize>,
}

impl RealPatchIndex {
    fn new(path: &[Patch]) -> Self {
        let mut out = Self {
            bounds: Vec::new(),
            points: Vec::new(),
            intervals: Vec::new(),
        };
        let mut events = Vec::with_capacity(2 * path.len());
        for (j, p) in path.iter().enumerate() {
            let half_width = if p.x.im == 0. {
                p.r
            } else {
                // A real query belongs to the circle when
                // (x-center.re)^2 <= radius^2-center.im^2. Enlarge radius
                // and each nonnegative arithmetic result before projecting.
                // This also covers rounding in the final hypot membership test.
                let radius = p.r.next_up();
                let height = p.x.im.abs();
                if height > radius {
                    continue;
                }
                let product = (radius - height).next_up() * (radius + height).next_up();
                product.next_up().sqrt().next_up()
            };
            events.push(((p.x.re - half_width).next_down(), j, true));
            events.push(((p.x.re + half_width).next_up(), j, false));
        }
        events.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut active = std::collections::BTreeSet::new();
        let mut j = 0;
        while j < events.len() {
            let mut k = j;
            while k + 1 < events.len() && events[k + 1].0 == events[j].0 {
                k += 1;
            }
            for event in &events[j..=k] {
                if event.2 {
                    active.insert(event.1);
                }
            }
            out.bounds.push(events[j].0);
            out.points
                .push(active.first().copied().unwrap_or(usize::MAX));
            for event in &events[j..=k] {
                if !event.2 {
                    active.remove(&event.1);
                }
            }
            out.intervals
                .push(active.first().copied().unwrap_or(usize::MAX));
            j = k + 1;
        }
        out
    }

    fn get(&self, x: f64) -> usize {
        let k = self.bounds.partition_point(|&b| b <= x);
        if k == 0 {
            usize::MAX
        } else if self.bounds[k - 1] == x {
            self.points[k - 1]
        } else {
            self.intervals[k - 1]
        }
    }
}

/// Immutable homogeneous radial solution, scattering data, and accepted caches.
///
/// Construction owns all data. Evaluation borrows it and may build temporary
/// fallback patches without changing the stored solution. Safe Rust drops the
/// allocation automatically; C callers instead own a `jh_create` handle.
pub struct Solution {
    guarded: Option<Box<crate::lateral_mp::GuardedLateral>>,
    mode: RadialMode,
    boundary_series: [BoundarySeries; 4],
    paths: [Vec<Patch>; 4],
    boundary_seeds: [(C, State); 4],
    connections: [C; 4],
    connection_conditions: [f64; 4],
    tolerance: f64,
    order: usize,
    cr: CrReport,
    match_x: f64,
    real_indices: [RealPatchIndex; 2],
}

impl Solution {
    pub(crate) fn connections(&self) -> Result<[C; 4], String> {
        if let Some(guarded) = &self.guarded {
            guarded.checked_connections()
        } else {
            Ok(self.connections)
        }
    }

    pub(crate) fn connection_condition(&self) -> [f64; 4] {
        self.connection_conditions
    }

    /// Construct both physical solutions from four local P bases.
    ///
    /// `lambda` must use lambda=A+(a*omega)^2-2*m*a*omega. Use
    /// [`crate::separation_constant`] to compute it. `tol` controls local error
    /// targets; construction also enforces mandatory independent CR checks.
    /// All quantities use M=G=c=1 and require subextremal |a|<1.
    pub fn create(
        s: i32,
        l: i32,
        m: i32,
        a: f64,
        w: C,
        lambda: C,
        tol: f64,
        order: usize,
    ) -> Result<Self, String> {
        if !tol.is_finite() || tol < 10. * EPS || tol >= 1. || order < 12 || order > 256 {
            return Err("requires 10eps <= tolerance < 1 and 12 <= order <= 256".into());
        }
        let p = RadialMode::new(s, l, m, a, w, lambda)?;
        let lateral = crate::lateral::near_axis(w);
        let match_x = if lateral { -0.5 } else { -1. };
        let matching = real(match_x);
        let lt = (tol / 100.).max(10. * EPS);
        if lateral {
            let guarded = Box::new(crate::lateral_mp::GuardedLateral::new(&p, tol)?);
            let connections = guarded.connections();
            let connection_conditions = guarded.conditions();
            let cr = guarded.diagnostics();
            // The complete guarded solver owns its boundary data. Building
            // unused Float64 seeds here could reject a valid wide-range mode.
            let locals = std::array::from_fn(|_| BoundarySeries::inactive());
            let paths: [Vec<Patch>; 4] = std::array::from_fn(|_| Vec::new());
            return Ok(Self {
                guarded: Some(guarded),
                mode: p,
                boundary_series: locals,
                paths,
                boundary_seeds: [(Z, [Z; 3]); 4],
                connections,
                connection_conditions,
                tolerance: tol,
                order,
                cr,
                match_x,
                real_indices: [RealPatchIndex::new(&[]), RealPatchIndex::new(&[])],
            });
        }
        // The complete MPFR solver above owns the protected complex modes.
        // Other modes retain the original local Frobenius initialization; a
        // large-radius DD germ can itself be ill-conditioned near extremality.
        let locals = [
            horizon(&p, false, order, lt)?,
            horizon(&p, true, order, lt)?,
            infinity(&p, false, lt)?,
            infinity(&p, true, lt)?,
        ];
        let mut paths: [Vec<Patch>; 4] = std::array::from_fn(|_| Vec::new());
        let mut seeds = [(Z, [Z; 3]); 4];
        let mut states = [[Z; 3]; 4];
        let mut cr = CrReport::default();
        // Initialize each boundary within its validated series domain. Complex
        // frequencies use an infinity ray where the waves remain oscillatory.
        for j in 0..4 {
            let mut x = real(-locals[j].radius);
            if j >= 2 && w.im != 0. {
                if lateral {
                    x = crate::lateral::balanced_seed(&p, locals[j].radius)?;
                } else {
                    let angle = w.im.atan2(w.re.abs());
                    x = x * (-I * (w.re.signum() * angle)).exp();
                }
            }
            let mut v = locals[j].value(x);
            let mut check = None;
            for _ in 0..25 {
                check = cr_check(
                    |z| locals[j].scalar(z),
                    x,
                    x.abs().min((O - x).abs()) / 2.,
                    v[1],
                );
                if check.is_some() {
                    break;
                }
                x = x * if j < 2 { 0.8 } else { 1.2 };
                v = locals[j].value(x);
            }
            cr.merge(check.ok_or_else(|| format!("boundary {} failed Cauchy-Riemann check", j))?);
            if !v.iter().all(|z| z.finite()) {
                return Err("boundary overflow".into());
            }
            seeds[j] = (x, v);
            let (path, state, report) = if w.im.abs() > w.re.abs() {
                continue_taylor(&p, x, v, matching, lt, order)?
            } else {
                continue_path(&p, x, v, matching, lt, order)?
            };
            paths[j] = path;
            states[j] = state;
            cr.merge(report);
        }
        // Match at x=-1 using analytic weighted-Wronskian denominators.
        // Keep the order/signs here aligned with the normalization conventions:
        // Wh=-(s+i(epsilon+tau)), Wi=-2i*epsilon*kappa.
        let factor = phase(
            I * p.epsilon * (2. * p.kappa),
            real(1. - p.s) - I * p.tau - I * p.epsilon,
            real(p.s + 1.) - I * p.tau + I * p.epsilon,
            matching,
        );
        let wh = -(real(p.s) + I * (p.epsilon + p.tau));
        let wi = -I * p.epsilon * (2. * p.kappa);
        let co = [
            factor * determinant(states[0], states[3]) / wi,
            -factor * determinant(states[0], states[2]) / wi,
            factor * determinant(states[3], states[1]) / wh,
            -factor * determinant(states[3], states[0]) / wh,
        ];
        let cond = |a: State, b: State| {
            ((a[0] * b[1]).abs() + (a[1] * b[0]).abs())
                / determinant(a, b).abs().max(f64::MIN_POSITIVE)
        };
        let condition = [
            cond(states[0], states[3]),
            cond(states[0], states[2]),
            cond(states[3], states[1]),
            cond(states[3], states[0]),
        ];
        if !co.iter().all(|z| z.finite()) {
            return Err("nonfinite matching coefficients".into());
        }
        // Cache Rin outward and Rup inward across the overlap. Evaluating these
        // as nearly cancelling matched combinations can lose low-frequency
        // accuracy even when each individual local basis is accurate.
        let far = seeds[2].0.re.min(seeds[3].0.re).min(match_x);
        let near = seeds[0].0.re.max(seeds[1].0.re).max(match_x);
        for (j, dest) in [(0, far), (3, near)] {
            let (path, _, report) = if w.im.abs() > w.re.abs() {
                continue_taylor(&p, matching, states[j], real(dest), lt, order)?
            } else {
                continue_path(&p, matching, states[j], real(dest), lt, order)?
            };
            paths[j].extend(path);
            cr.merge(report);
        }
        // Physical queries use only the propagated Rin/Rup paths. The other
        // two bases are used by matching/fallback and need no real-axis index.
        let indices = [
            RealPatchIndex::new(&paths[0]),
            RealPatchIndex::new(&paths[3]),
        ];
        Ok(Self {
            guarded: None,
            mode: p,
            boundary_series: locals,
            paths,
            boundary_seeds: seeds,
            connections: co,
            connection_conditions: condition,
            tolerance: tol,
            order,
            cr,
            match_x,
            real_indices: indices,
        })
    }

    /// One leading-coefficient P basis, using its boundary series or a cache.
    fn basis(&self, j: usize, x: C) -> Result<State, String> {
        let loc = &self.boundary_series[j];
        if (j < 2 && x.abs() <= loc.radius) || (j >= 2 && x.abs() >= loc.radius) {
            return Ok(loc.value(x));
        }
        for patch in &self.paths[j] {
            if (x - patch.x).abs() <= patch.r * (1. + 8. * EPS) {
                return Ok(patch.value(&self.mode, x));
            }
        }
        // A real query may lie beside a complex-ray cache. Continue from the
        // nearest available anchor using the same CR policy. These temporary
        // patches are not stored, so construction diagnostics remain immutable.
        let (mut anchor, mut state) = self.boundary_seeds[j];
        let mut dist = (anchor - x).abs();
        for patch in &self.paths[j] {
            let d = (patch.x - x).abs();
            if d < dist {
                anchor = patch.x;
                state = patch.value(&self.mode, anchor);
                dist = d;
            }
        }
        let (_, out, _) = continue_path(
            &self.mode,
            anchor,
            state,
            x,
            (self.tolerance / 100.).max(10. * EPS),
            self.order,
        )?;
        Ok(out)
    }

    fn pvalue(&self, branch: usize, x: C) -> Result<State, String> {
        let j = if branch == 0 { 0 } else { 3 };
        for patch in &self.paths[j] {
            if (x - patch.x).abs() <= patch.r {
                return Ok(patch.value(&self.mode, x));
            }
        }
        if (branch == 0 && x.re >= self.match_x) || (branch == 1 && x.re <= self.match_x) {
            return self.basis(j, x);
        }
        let (a, b, c, d) = if branch == 0 {
            (
                self.basis(2, x)?,
                self.basis(3, x)?,
                self.connections[0],
                self.connections[1],
            )
        } else {
            (
                self.basis(0, x)?,
                self.basis(1, x)?,
                self.connections[2],
                self.connections[3],
            )
        };
        let v = combine(a, b, c, d);
        if (c * a[0]).abs() + (d * b[0]).abs() > 50. * v[0].abs() {
            self.basis(j, x)
        } else {
            Ok(v)
        }
    }

    /// Locate a physical solution's first covering disc once per query.
    fn physical_patch(&self, branch: usize, x: C) -> Option<&Patch> {
        let path = &self.paths[if branch == 0 { 0 } else { 3 }];
        let index = &self.real_indices[branch];
        if index.bounds.is_empty() {
            path.iter().find(|patch| (x - patch.x).abs() <= patch.r)
        } else {
            let k = index.get(x.re);
            if k == usize::MAX {
                None
            } else {
                let patch = &path[k];
                if (x - patch.x).abs() <= patch.r {
                    Some(patch)
                } else {
                    // An outward-rounded interval can select a disc just
                    // outside its circle while another disc covers the point.
                    path.iter().find(|patch| (x - patch.x).abs() <= patch.r)
                }
            }
        }
    }

    /// `[Rin, Rin', Rin'', Rup, Rup', Rup'']`, with derivatives in physical r.
    ///
    /// `unit=false` retains the paper's leading-P-coefficient normalization.
    /// `unit=true` divides each physical solution by its transmission amplitude.
    /// Evaluation requires a finite exterior point r>rplus.
    pub fn evaluate(&self, r: f64, unit: bool) -> Result<[C; 6], String> {
        if !r.is_finite() || r <= 1. + self.mode.kappa {
            return Err("evaluation requires finite r > rplus".into());
        }
        if let Some(guarded) = &self.guarded {
            return guarded.evaluate(r, unit);
        }
        let x = real((1. + self.mode.kappa - r) / (2. * self.mode.kappa));
        let cached = [self.physical_patch(0, x), self.physical_patch(1, x)];
        let physical = |branch: usize| -> Result<State, String> {
            let j = if branch == 0 { 0 } else { 3 };
            if let Some(patch) = cached[branch] {
                return Ok(patch.physical(&self.mode, x));
            }
            if branch == 1 && self.mode.omega.im > 0. {
                return crate::lateral::inward_outgoing(
                    &self.mode,
                    &self.boundary_series[3],
                    x,
                    (self.tolerance / 100.).max(10. * EPS),
                    self.order,
                );
            }
            if (branch == 0 && x.re >= self.match_x && x.abs() <= self.boundary_series[0].radius)
                || (branch == 1
                    && x.re <= self.match_x
                    && x.abs() >= self.boundary_series[3].radius)
            {
                return Ok(self.boundary_series[j].physical(&self.mode, x));
            }
            Ok(self.mode.radial(x, self.pvalue(branch, x)?))
        };
        let match_infinity = cached[0].is_none()
            && x.re <= self.match_x
            && -x.re
                >= self.boundary_series[2]
                    .radius
                    .max(self.boundary_series[3].radius);
        // An accepted Rup patch retains precedence over its boundary series.
        // Only share the boundary phase work when both waves need that series.
        let pair = (match_infinity && cached[1].is_none()).then(|| {
            physical_infinity_pair(
                &self.boundary_series[2],
                &self.boundary_series[3],
                &self.mode,
                x.re,
            )
        });
        let mut b = match pair {
            Some(pair) => pair[1],
            None => physical(1)?,
        };
        let mut a = if crate::lateral::near_axis(self.mode.omega) && self.mode.omega.im < 0. {
            crate::lateral::outward_regular(
                &self.mode,
                &self.boundary_series[0],
                x,
                (self.tolerance / 100.).max(10. * EPS),
                self.order,
            )?
        } else if match_infinity {
            let incoming = match pair {
                Some(pair) => pair[0],
                None => self.boundary_series[2].physical(&self.mode, x),
            };
            let trial = combine(incoming, b, self.connections[0], self.connections[1]);
            if (self.connections[0] * incoming[0]).abs() + (self.connections[1] * b[0]).abs()
                > 50. * trial[0].abs()
            {
                physical(0)?
            } else {
                trial
            }
        } else {
            physical(0)?
        };
        if unit {
            for z in &mut a {
                *z = *z / self.mode.norm[0];
            }
            for z in &mut b {
                *z = *z / self.mode.norm[3];
            }
        }
        let out = [a[0], a[1], a[2], b[0], b[1], b[2]];
        if out.iter().all(|z| z.finite()) {
            Ok(out)
        } else {
            Err("radial evaluation overflow".into())
        }
    }

    /// `[Binc, Bref, Btrans, Cinc, Cref, Ctrans]` in the selected normalization.
    pub fn amplitudes(&self, unit: bool) -> [C; 6] {
        if let Some(guarded) = &self.guarded {
            return guarded
                .checked_amplitudes(unit)
                .unwrap_or([C::new(f64::NAN, f64::NAN); 6]);
        }
        let n = self.mode.norm;
        let mut a = [
            self.connections[0] * n[2],
            self.connections[1] * n[3],
            n[0],
            self.connections[3] * n[1],
            self.connections[2] * n[0],
            n[3],
        ];
        if unit {
            for j in 0..2 {
                a[j] = a[j] / n[0];
            }
            for j in 3..5 {
                a[j] = a[j] / n[3];
            }
            a[2] = O;
            a[5] = O;
        }
        a
    }

    /// Scattering amplitudes with explicit lateral convergence/range errors.
    /// Prefer this method for complex frequencies; the legacy array-only
    /// `amplitudes` method represents an unresolved result by NaNs.
    pub fn checked_amplitudes(&self, unit: bool) -> Result<[C; 6], String> {
        if let Some(guarded) = &self.guarded {
            guarded.checked_amplitudes(unit)
        } else {
            Ok(self.amplitudes(unit))
        }
    }

    /// Construction CR count, max residual, max acceptance ratio, Taylor count,
    /// WKB count, and CR tolerance. Query-time fallback checks are not accumulated.
    pub fn diagnostics(&self) -> [f64; 6] {
        let all = self.paths.iter().flatten();
        let nw = all.clone().filter(|p| p.wkb.is_some()).count();
        [
            self.cr.count as f64,
            self.cr.residual,
            self.cr.ratio,
            if self.guarded.is_some() {
                self.cr.count.saturating_sub(8) as f64
            } else {
                (all.count() - nw) as f64
            },
            nw as f64,
            500. * EPS.powf(0.8),
        ]
    }

    /// Weighted matching determinant with physical-unit boundary reflections.
    ///
    /// `rho_h=rho_i=0` gives the standard quasinormal-mode condition.
    pub fn boundary_determinant(&self, rho_h: C, rho_i: C) -> Result<C, String> {
        if !rho_h.finite() || !rho_i.finite() {
            return Err("reflection coefficients must be finite".into());
        }
        if let Some(guarded) = &self.guarded {
            return guarded.boundary_determinant(rho_h, rho_i);
        }
        let a = self.basis(0, -O)?;
        let b = self.basis(1, -O)?;
        let c = self.basis(2, -O)?;
        let d = self.basis(3, -O)?;
        let left = combine(a, b, O / self.mode.norm[0], rho_h / self.mode.norm[1]);
        let right = combine(d, c, O / self.mode.norm[3], rho_i / self.mode.norm[2]);
        let p = &self.mode;
        let factor = phase(
            I * p.epsilon * (2. * p.kappa),
            real(1. - p.s) - I * p.tau - I * p.epsilon,
            real(p.s + 1.) - I * p.tau + I * p.epsilon,
            -O,
        );
        Ok(factor * determinant(left, right))
    }

    /// Radial Green kernel for L_r G(r,r')=delta(r-r'), including Delta(r')^s.
    ///
    /// The guarded path combines wide-range factors before converting the
    /// completed kernel to Float64. Its individual radial factors need not fit.
    pub fn green_function(&self, r: f64, source_radius: f64) -> Result<C, String> {
        let horizon = 1. + self.mode.kappa;
        if !r.is_finite() || !source_radius.is_finite() || r <= horizon || source_radius <= horizon
        {
            return Err("Green-function radii must be finite and outside the horizon".into());
        }
        if let Some(guarded) = &self.guarded {
            return guarded.green_function(r, source_radius);
        }
        let incoming = self.evaluate(r.min(source_radius), false)?[0];
        let outgoing = self.evaluate(r.max(source_radius), false)?[3];
        let amplitudes = self.checked_amplitudes(false)?;
        let wronskian = I * self.mode.omega * 2. * amplitudes[0] * amplitudes[5];
        if wronskian.abs() == 0. || !wronskian.finite() {
            return Err("Green-function Wronskian is zero or nonfinite".into());
        }
        let delta = source_radius * source_radius - 2. * source_radius + self.mode.a.powi(2);
        let value = incoming * outgoing * delta.powf(self.mode.s) / wronskian;
        if !value.finite() {
            return Err("Green function exceeds Float64 output range".into());
        }
        Ok(value)
    }

    /// Physical radial derivatives through order n (inclusive), for in=0/up=1.
    ///
    /// Orders 0..2 come from the differentiated local expansion. Higher orders
    /// use the polynomial radial ODE recurrence at the requested physical r.
    pub fn derivatives(
        &self,
        branch: usize,
        r: f64,
        n: usize,
        unit: bool,
    ) -> Result<Vec<C>, String> {
        if branch > 1 || n > 128 {
            return Err("requires branch 0/1 and derivative order <=128".into());
        }
        let v = self.evaluate(r, unit)?;
        let st = &v[3 * branch..3 * branch + 3];
        if n <= 2 {
            return Ok(st[..=n].to_vec());
        }
        let p = &self.mode;
        let d = [real(p.a * p.a), real(-2.), O];
        let k = [p.omega * (p.a * p.a) - p.m as f64 * p.a, Z, p.omega];
        let a = poly_mul(&d, &d);
        let b = poly_mul(&[real(-1.), O], &d)
            .iter()
            .map(|z| *z * (2. * (p.s + 1.)))
            .collect::<Vec<_>>();
        let mut c = poly_mul(&k, &k);
        let ld = poly_mul(&[p.lambda, -I * p.omega * (4. * p.s)], &d);
        let rk = poly_mul(&[real(-1.), O], &k);
        for j in 0..ld.len() {
            c[j] = c[j] - ld[j];
        }
        for j in 0..rk.len() {
            c[j] = c[j] - I * rk[j] * (2. * p.s);
        }
        let mut out = ode_series(
            &poly_shift(&a, real(r)),
            &poly_shift(&b, real(r)),
            &poly_shift(&c, real(r)),
            st[0],
            st[1],
            n,
        );
        let mut fac = 1.;
        for j in 1..=n {
            fac *= j as f64;
            out[j] = out[j] * fac;
        }
        if out.iter().all(|z| z.finite()) {
            Ok(out)
        } else {
            Err("higher derivative overflow".into())
        }
    }
}

#[cfg(test)]
mod index_tests {
    use super::*;

    #[test]
    fn mixed_discs_match_linear_search_at_edges_and_tangencies() {
        let mut solution =
            Solution::create(-2, 2, 2, 0.7, real(0.5), real(1.696609401635342), 1e-13, 40).unwrap();
        let template = solution.paths[0][0].clone();
        let discs = [
            (C::new(-3., 0.), 1.),
            (C::new(-4., 0.3), 0.5),
            (C::new(-2., 0.5), 0.5),
            (C::new(-1.5, 0.5f64.next_down()), 0.5),
            (C::new(-1.25, 0.5f64.next_up()), 0.5),
            (C::new(-4., -0.3), 0.6),
        ];
        solution.paths[0] = discs
            .iter()
            .map(|&(x, r)| {
                let mut patch = template.clone();
                patch.x = x;
                patch.r = r;
                patch
            })
            .collect();
        solution.real_indices[0] = RealPatchIndex::new(&solution.paths[0]);
        let mut points: Vec<f64> = (0..10001).map(|j| -5. + j as f64 * 0.0004).collect();
        for &(center, radius) in &discs {
            let half_width =
                ((radius - center.im.abs()).max(0.) * (radius + center.im.abs())).sqrt();
            for edge in [center.re, center.re - half_width, center.re + half_width] {
                points.extend([edge.next_down(), edge, edge.next_up()]);
            }
        }
        for &bound in &solution.real_indices[0].bounds {
            points.extend([bound.next_down(), bound, bound.next_up()]);
        }
        for x in points {
            let expected = solution.paths[0]
                .iter()
                .position(|patch| (real(x) - patch.x).abs() <= patch.r);
            let actual = solution.physical_patch(0, real(x)).map(|patch| {
                solution.paths[0]
                    .iter()
                    .position(|candidate| std::ptr::eq(candidate, patch))
                    .unwrap()
            });
            assert_eq!(actual, expected, "real query x={x}");
        }
    }
}
