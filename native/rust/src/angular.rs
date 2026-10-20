//! Adaptive Jacobi spectral eigenproblem for the angular separation constant.
//! Matrices are column-major for LAPACK; complex modes track overlap from c=0.

use crate::complex::{real, C, EPS, O, Z};
use std::ffi::c_char;

#[cfg_attr(target_os = "macos", link(name = "Accelerate", kind = "framework"))]
#[cfg_attr(not(target_os = "macos"), link(name = "lapack"))]
// LP64 Fortran LAPACK interface: i32 dimensions and column-major arrays.
// Workspaces are queried before allocation. Complex scalar layout is #[repr(C)].
extern "C" {
    fn dsbevx_(
        job: *const c_char,
        range: *const c_char,
        uplo: *const c_char,
        n: *const i32,
        kd: *const i32,
        ab: *mut f64,
        ldab: *const i32,
        q: *mut f64,
        ldq: *const i32,
        vl: *const f64,
        vu: *const f64,
        il: *const i32,
        iu: *const i32,
        abstol: *const f64,
        m: *mut i32,
        w: *mut f64,
        z: *mut f64,
        ldz: *const i32,
        work: *mut f64,
        iwork: *mut i32,
        ifail: *mut i32,
        info: *mut i32,
    );
    fn dsyevr_(
        job: *const c_char,
        range: *const c_char,
        uplo: *const c_char,
        n: *const i32,
        a: *mut f64,
        lda: *const i32,
        vl: *const f64,
        vu: *const f64,
        il: *const i32,
        iu: *const i32,
        abstol: *const f64,
        m: *mut i32,
        w: *mut f64,
        z: *mut f64,
        ldz: *const i32,
        isuppz: *mut i32,
        work: *mut f64,
        lwork: *const i32,
        iwork: *mut i32,
        liwork: *const i32,
        info: *mut i32,
    );
    fn zgeev_(
        jobvl: *const c_char,
        jobvr: *const c_char,
        n: *const i32,
        a: *mut C,
        lda: *const i32,
        w: *mut C,
        vl: *mut C,
        ldvl: *const i32,
        vr: *mut C,
        ldvr: *const i32,
        work: *mut C,
        lwork: *const i32,
        rwork: *mut f64,
        info: *mut i32,
    );
}

/// H=diag(j(j+1)-s(s+1))+2*s*c*X-c²*X² in the normalized Jacobi basis.
///
/// The extra off-diagonal element contributes to the last retained diagonal of
/// X² even though the associated basis function is outside the truncation.
fn angular_bands(s: i32, m: i32, c: C, lmax: i32) -> [Vec<C>; 3] {
    let j0 = s.abs().max(m.abs());
    let n = (lmax - j0 + 1) as usize;
    let mut diag = vec![0.; n + 1];
    let mut off = vec![0.; n];
    for i in 0..=n {
        let j = (j0 + i as i32) as f64;
        diag[i] = if j == 0. {
            0.
        } else {
            -(m * s) as f64 / (j * (j + 1.))
        };
        if i < n {
            let k = j + 1.;
            off[i] = ((k * k - (m * m) as f64) * (k * k - (s * s) as f64)
                / (k * k * (4. * k * k - 1.)))
                .sqrt();
        }
    }
    let mut bands = [vec![Z; n], vec![Z; n - 1], vec![Z; n - 2]];
    for i in 0..n {
        let j = (j0 + i as i32) as f64;
        let d = diag[i];
        let lower = if i == 0 { 0. } else { off[i - 1] * off[i - 1] };
        bands[0][i] = real(j * (j + 1.) - (s * (s + 1)) as f64) + c * (2. * s as f64 * d)
            - c * c * (d * d + lower + off[i] * off[i]);
        if i + 1 < n {
            bands[1][i] = (c * (2. * s as f64) - c * c * (d + diag[i + 1])) * off[i];
        }
        if i + 2 < n {
            bands[2][i] = -c * c * (off[i] * off[i + 1]);
        }
    }
    bands
}

fn angular_matrix(s: i32, m: i32, c: C, lmax: i32) -> Vec<C> {
    let bands = angular_bands(s, m, c, lmax);
    let n = bands[0].len();
    let mut h = vec![Z; n * n];
    for (offset, band) in bands.iter().enumerate() {
        for (i, &value) in band.iter().enumerate() {
            h[i + (i + offset) * n] = value;
            h[i + offset + i * n] = value;
        }
    }
    h
}

/// Selected real eigenpair using the five nonzero matrix diagonals.
///
/// DSBEVX has fixed workspace sizes and retains the full eigenvector needed by
/// the existing spectral-tail test. A direct residual checks the original
/// bands before acceptance; failure falls back to the dense LAPACK driver.
fn banded_real_pair(s: i32, l: i32, m: i32, c: C, lmax: i32) -> Option<(C, Vec<C>)> {
    let bands = angular_bands(s, m, c, lmax);
    let n = bands[0].len();
    let nn = n as i32;
    let index = l - s.abs().max(m.abs()) + 1;
    let mut ab = vec![0.; 3 * n];
    for (offset, band) in bands.iter().enumerate() {
        for (i, &value) in band.iter().enumerate() {
            ab[2 - offset + 3 * (i + offset)] = value.re;
        }
    }
    let mut rotation = vec![0.; n * n];
    let mut vals = vec![0.; n];
    let mut vector = vec![0.; n];
    let mut work = vec![0.; 7 * n];
    let mut integer_work = vec![0; 5 * n];
    let mut failed = vec![0; n];
    let (mut count, mut info) = (0, 0);
    // All buffers follow LAPACK's LP64 DSBEVX sizes. With RANGE='I' and
    // IL=IU, at most one length-n eigenvector is written into `vector`.
    unsafe {
        dsbevx_(
            b"V".as_ptr() as *const c_char,
            b"I".as_ptr() as *const c_char,
            b"U".as_ptr() as *const c_char,
            &nn,
            &2,
            ab.as_mut_ptr(),
            &3,
            rotation.as_mut_ptr(),
            &nn,
            &0.,
            &0.,
            &index,
            &index,
            &0.,
            &mut count,
            vals.as_mut_ptr(),
            vector.as_mut_ptr(),
            &nn,
            work.as_mut_ptr(),
            integer_work.as_mut_ptr(),
            failed.as_mut_ptr(),
            &mut info,
        );
    }
    if info != 0 || count != 1 || !vals[0].is_finite() {
        return None;
    }
    let mut norm_squared = 0.;
    let mut residual_squared = 0.;
    let mut matrix_norm = 0f64;
    for i in 0..n {
        let mut product = bands[0][i].re * vector[i];
        let mut row_norm = bands[0][i].re.abs();
        for offset in 1..=2 {
            if i >= offset {
                product += bands[offset][i - offset].re * vector[i - offset];
                row_norm += bands[offset][i - offset].re.abs();
            }
            if i + offset < n {
                product += bands[offset][i].re * vector[i + offset];
                row_norm += bands[offset][i].re.abs();
            }
        }
        matrix_norm = matrix_norm.max(row_norm);
        norm_squared += vector[i] * vector[i];
        residual_squared += (product - vals[0] * vector[i]).powi(2);
    }
    let residual = residual_squared.sqrt()
        / (matrix_norm.max(vals[0].abs()).max(f64::MIN_POSITIVE) * norm_squared.sqrt());
    if !norm_squared.is_finite()
        || norm_squared <= 0.
        || !residual.is_finite()
        || residual > 128. * EPS
    {
        return None;
    }
    Some((real(vals[0]), vector.into_iter().map(real).collect()))
}

fn angular_pair(s: i32, l: i32, m: i32, c: C, lmax: i32) -> Result<(C, Vec<C>), String> {
    let j0 = s.abs().max(m.abs());
    let nn = lmax - j0 + 1;
    let n = nn as usize;
    let index = l - j0 + 1;
    if c.im == 0. {
        if let Some(pair) = banded_real_pair(s, l, m, c, lmax) {
            return Ok(pair);
        }
        let mut a: Vec<f64> = angular_matrix(s, m, c, lmax).iter().map(|z| z.re).collect();
        let (mut count, mut info) = (0, 0);
        let mut vals = vec![0.; n];
        let mut vecs = vec![0.; n];
        let mut support = vec![0; 2];
        let (mut work, mut iw) = (vec![0.], vec![0]);
        let query = -1;
        unsafe {
            dsyevr_(
                b"V".as_ptr() as *const c_char,
                b"I".as_ptr() as *const c_char,
                b"U".as_ptr() as *const c_char,
                &nn,
                a.as_mut_ptr(),
                &nn,
                &0.,
                &0.,
                &index,
                &index,
                &0.,
                &mut count,
                vals.as_mut_ptr(),
                vecs.as_mut_ptr(),
                &nn,
                support.as_mut_ptr(),
                work.as_mut_ptr(),
                &query,
                iw.as_mut_ptr(),
                &query,
                &mut info,
            );
        }
        if info != 0 {
            return Err(format!("LAPACK dsyevr workspace failure {info}"));
        }
        let lw = work[0] as i32;
        let liw = iw[0];
        work.resize(lw as usize, 0.);
        iw.resize(liw as usize, 0);
        unsafe {
            dsyevr_(
                b"V".as_ptr() as *const c_char,
                b"I".as_ptr() as *const c_char,
                b"U".as_ptr() as *const c_char,
                &nn,
                a.as_mut_ptr(),
                &nn,
                &0.,
                &0.,
                &index,
                &index,
                &0.,
                &mut count,
                vals.as_mut_ptr(),
                vecs.as_mut_ptr(),
                &nn,
                support.as_mut_ptr(),
                work.as_mut_ptr(),
                &lw,
                iw.as_mut_ptr(),
                &liw,
                &mut info,
            );
        }
        if info != 0 || count != 1 {
            return Err(format!("LAPACK dsyevr eigenpair failure {info}"));
        }
        Ok((real(vals[0]), vecs.into_iter().map(real).collect()))
    } else {
        let mut prior = vec![Z; n];
        prior[(index - 1) as usize] = O;
        let steps = (4. * c.abs()).ceil().max(1.) as usize;
        let mut val = Z;
        for step in 1..=steps {
            let mut a = angular_matrix(s, m, c * (step as f64 / steps as f64), lmax);
            let mut vals = vec![Z; n];
            let mut vectors = vec![Z; n * n];
            let mut vl = vec![Z];
            let mut work = vec![Z];
            let mut rw = vec![0.; 2 * n];
            let mut info = 0;
            let query = -1;
            unsafe {
                zgeev_(
                    b"N".as_ptr() as *const c_char,
                    b"V".as_ptr() as *const c_char,
                    &nn,
                    a.as_mut_ptr(),
                    &nn,
                    vals.as_mut_ptr(),
                    vl.as_mut_ptr(),
                    &1,
                    vectors.as_mut_ptr(),
                    &nn,
                    work.as_mut_ptr(),
                    &query,
                    rw.as_mut_ptr(),
                    &mut info,
                );
            }
            if info != 0 {
                return Err(format!("LAPACK zgeev workspace failure {info}"));
            }
            let lw = work[0].re as i32;
            work.resize(lw as usize, Z);
            unsafe {
                zgeev_(
                    b"N".as_ptr() as *const c_char,
                    b"V".as_ptr() as *const c_char,
                    &nn,
                    a.as_mut_ptr(),
                    &nn,
                    vals.as_mut_ptr(),
                    vl.as_mut_ptr(),
                    &1,
                    vectors.as_mut_ptr(),
                    &nn,
                    work.as_mut_ptr(),
                    &lw,
                    rw.as_mut_ptr(),
                    &mut info,
                );
            }
            if info != 0 {
                return Err(format!("LAPACK zgeev eigenpair failure {info}"));
            }
            let (mut best, mut which) = (0., 0);
            for j in 0..n {
                let mut overlap = Z;
                for i in 0..n {
                    let z = vectors[i + j * n];
                    overlap = overlap + C::new(z.re, -z.im) * prior[i];
                }
                if overlap.abs() > best {
                    best = overlap.abs();
                    which = j;
                }
            }
            prior.copy_from_slice(&vectors[which * n..(which + 1) * n]);
            val = vals[which];
        }
        Ok((val, prior))
    }
}

/// Compute lambda=A+c²-2*m*c for c=a*omega.
///
/// Real c uses the ordered Sturm–Liouville eigenvalue of a banded matrix. Complex c tracks the
/// spherical mode by eigenvector overlap along a straight continuation in c.
/// Both the coefficient tail and successive truncations must meet `tol`.
pub fn separation_constant(s: i32, l: i32, m: i32, c: C, tol: f64) -> Result<C, String> {
    if l < s.abs().max(m.abs()) || !c.finite() || !tol.is_finite() || tol <= 0. {
        return Err("invalid angular indices, c or tolerance".into());
    }
    if c.re == 0. && c.im == 0. {
        return Ok(real(
            (l as f64) * (l as f64 + 1.) - (s as f64) * (s as f64 + 1.),
        ));
    }
    let mut lmax = (l + 12).max(s.abs().max(m.abs()) + (2. * c.abs()).ceil() as i32 + 12);
    let mut previous: Option<C> = None;
    while lmax <= 512 {
        let (a, v) = angular_pair(s, l, m, c, lmax)?;
        let tail = v
            .iter()
            .rev()
            .take(4)
            .map(|z| z.abs().powi(2))
            .sum::<f64>()
            .sqrt();
        if let Some(old) = previous {
            if tail < tol && (a - old).abs() / a.abs().max(1.) < tol {
                return Ok(a + c * c - c * (2. * m as f64));
            }
        }
        previous = Some(a);
        lmax += 8;
    }
    Err("angular spectral truncation exceeded degree 512".into())
}
