//! C ABI adapter: ownership, raw buffers, error reporting, and panic boundaries.
//! Numerical work lives in safe Rust modules; no Rust-owned vector crosses this ABI.
//!
//! All output complex numbers use `[re, im]` pairs. Return code 0 means success;
//! on failure, read `jh_last_error` before another failing call on this thread.
//! An output buffer can be partially written on failure and must then be ignored.
//! Null pointers are checked where documented; non-null pointer validity and
//! buffer lengths remain the caller's responsibility.

use crate::{separation_constant, Solution, C};
use std::cell::RefCell;
use std::ffi::{c_char, c_void, CString};

thread_local! {static ERROR: RefCell<CString> = RefCell::new(CString::new("").unwrap());}

fn set_last_error(s: String) {
    ERROR.with(|x| *x.borrow_mut() = CString::new(s.replace('\0', " ")).unwrap());
}

/// Prevent an unwinding Rust panic from crossing the C ABI.
fn with_ffi_error_boundary<F: FnOnce() -> Result<(), String>>(f: F) -> i32 {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(Ok(())) => 0,
        Ok(Err(s)) => {
            set_last_error(s);
            1
        }
        Err(_) => {
            set_last_error("Rust panic caught at FFI boundary".into());
            2
        }
    }
}

/// Borrow for the duration of one FFI call; the reference never escapes it.
///
/// # Safety
/// A non-null handle must be a live Box allocated by this library's jh_create.
/// The caller must keep it alive, without concurrent destruction, for `'a`.
unsafe fn borrow_solution<'a>(handle: *const c_void) -> Result<&'a Solution, String> {
    if handle.is_null() {
        Err("null solution handle".into())
    } else {
        Ok(&*(handle as *const Solution))
    }
}

/// # Safety
/// Non-null `out` must be aligned and writable for `2*v.len()` doubles, without
/// overlapping the input slice. Null is reported as an ordinary ABI error.
unsafe fn write_complex_buffer(out: *mut f64, v: &[C]) -> Result<(), String> {
    if out.is_null() {
        return Err("null output pointer".into());
    }
    if !v.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
        return Err("requested result exceeds Float64 output range".into());
    }
    for (j, z) in v.iter().enumerate() {
        *out.add(2 * j) = z.re;
        *out.add(2 * j + 1) = z.im;
    }
    Ok(())
}

/// Allocate an owned opaque solution handle, or return null and set last_error.
///
/// Free a successful result exactly once with this library's jh_destroy.
#[no_mangle]
pub extern "C" fn jh_create(
    s: i32,
    l: i32,
    m: i32,
    a: f64,
    omega_re: f64,
    omega_im: f64,
    lambda_re: f64,
    lambda_im: f64,
    tolerance: f64,
    n: i32,
) -> *mut c_void {
    let result = std::panic::catch_unwind(|| {
        Solution::create(
            s,
            l,
            m,
            a,
            C::new(omega_re, omega_im),
            C::new(lambda_re, lambda_im),
            tolerance,
            n.max(0) as usize,
        )
    });
    match result {
        Ok(Ok(sol)) => Box::into_raw(Box::new(sol)) as *mut c_void,
        Ok(Err(s)) => {
            set_last_error(s);
            std::ptr::null_mut()
        }
        Err(_) => {
            set_last_error("Rust panic caught during create".into());
            std::ptr::null_mut()
        }
    }
}

/// Release a handle; a null handle is a no-op.
///
/// # Safety
/// Non-null must come from this library's jh_create and not already be freed.
/// No evaluation or other borrow may run concurrently with destruction.
#[no_mangle]
pub unsafe extern "C" fn jh_destroy(handle: *mut c_void) {
    if !handle.is_null() {
        drop(Box::from_raw(handle as *mut Solution));
    }
}

/// Borrow thread-local UTF-8 error text. Do not free or modify this string.
///
/// Copy it before another failing call on the same thread or before thread exit.
#[no_mangle]
pub extern "C" fn jh_last_error() -> *const c_char {
    ERROR.with(|x| x.borrow().as_ptr())
}

/// Write Rin/Rin'/Rin''/Rup/Rup'/Rup'' as twelve interleaved doubles.
///
/// # Safety
/// The non-null handle must be live and `out` must hold twelve writable doubles.
/// No other thread may destroy the handle or write the same output buffer.
#[no_mangle]
pub unsafe extern "C" fn jh_eval(handle: *const c_void, r: f64, unit: i32, out: *mut f64) -> i32 {
    with_ffi_error_boundary(|| {
        if unit != 0 && unit != 1 {
            return Err("unit must be 0 or 1".into());
        }
        write_complex_buffer(out, &borrow_solution(handle)?.evaluate(r, unit == 1)?)
    })
}

/// Evaluate n radii into n consecutive rows of twelve doubles.
///
/// # Safety
/// The handle must be live. For n>0, `r` must hold n readable doubles and `out`
/// must hold 12*n writable doubles; these buffers must not overlap. With n=0,
/// both buffer pointers may be null. Do not destroy the handle concurrently.
#[no_mangle]
pub unsafe extern "C" fn jh_eval_batch(
    handle: *const c_void,
    r: *const f64,
    n: usize,
    unit: i32,
    out: *mut f64,
) -> i32 {
    with_ffi_error_boundary(|| {
        if (r.is_null() || out.is_null()) && n > 0 {
            return Err("null batch pointer".into());
        }
        if unit != 0 && unit != 1 {
            return Err("unit must be 0 or 1".into());
        }
        let sol = borrow_solution(handle)?;
        for j in 0..n {
            write_complex_buffer(out.add(12 * j), &sol.evaluate(*r.add(j), unit == 1)?)?;
        }
        Ok(())
    })
}

/// Write six scattering amplitudes as twelve interleaved doubles.
///
/// # Safety
/// The handle must be live and `out` must hold twelve writable doubles.
#[no_mangle]
pub unsafe extern "C" fn jh_amplitudes(handle: *const c_void, unit: i32, out: *mut f64) -> i32 {
    with_ffi_error_boundary(|| {
        if unit != 0 && unit != 1 {
            return Err("unit must be 0 or 1".into());
        }
        write_complex_buffer(
            out,
            &borrow_solution(handle)?.checked_amplitudes(unit == 1)?,
        )
    })
}

/// Write the six construction diagnostics described by Solution::diagnostics.
///
/// # Safety
/// The handle must be live and `out` must hold six writable doubles.
#[no_mangle]
pub unsafe extern "C" fn jh_diagnostics(handle: *const c_void, out: *mut f64) -> i32 {
    with_ffi_error_boundary(|| {
        if out.is_null() {
            return Err("null diagnostics pointer".into());
        }
        for (j, v) in borrow_solution(handle)?.diagnostics().iter().enumerate() {
            *out.add(j) = *v;
        }
        Ok(())
    })
}

/// Write derivatives 0..n of branch 0 (in) or 1 (up), with respect to r.
///
/// # Safety
/// The handle must be live and `out` must hold 2*(n+1) writable doubles for a
/// valid nonnegative n. Invalid numerical arguments return an error code.
#[no_mangle]
pub unsafe extern "C" fn jh_derivatives(
    handle: *const c_void,
    branch: i32,
    r: f64,
    n: i32,
    unit: i32,
    out: *mut f64,
) -> i32 {
    with_ffi_error_boundary(|| {
        if n < 0 || branch < 0 || unit < 0 || unit > 1 {
            return Err("invalid derivatives arguments".into());
        }
        write_complex_buffer(
            out,
            &borrow_solution(handle)?.derivatives(branch as usize, r, n as usize, unit == 1)?,
        )
    })
}

/// Write four P-basis matching coefficients as eight interleaved doubles.
///
/// # Safety
/// The handle must be live and `out` must hold eight writable doubles.
#[no_mangle]
pub unsafe extern "C" fn jh_connections(handle: *const c_void, out: *mut f64) -> i32 {
    with_ffi_error_boundary(|| write_complex_buffer(out, &borrow_solution(handle)?.connections()?))
}

/// Write the four matching cancellation condition numbers.
///
/// # Safety
/// The handle must be live and `out` must hold four writable doubles.
#[no_mangle]
pub unsafe extern "C" fn jh_connection_condition(handle: *const c_void, out: *mut f64) -> i32 {
    with_ffi_error_boundary(|| {
        if out.is_null() {
            return Err("null condition pointer".into());
        }
        for (j, v) in borrow_solution(handle)?
            .connection_condition()
            .iter()
            .enumerate()
        {
            *out.add(j) = *v;
        }
        Ok(())
    })
}

/// Write the modified-boundary determinant as one complex value.
///
/// # Safety
/// The handle must be live and `out` must hold two writable doubles.
#[no_mangle]
pub unsafe extern "C" fn jh_boundary_determinant(
    handle: *const c_void,
    rho_h_re: f64,
    rho_h_im: f64,
    rho_inf_re: f64,
    rho_inf_im: f64,
    out: *mut f64,
) -> i32 {
    with_ffi_error_boundary(|| {
        write_complex_buffer(
            out,
            &[borrow_solution(handle)?.boundary_determinant(
                C::new(rho_h_re, rho_h_im),
                C::new(rho_inf_re, rho_inf_im),
            )?],
        )
    })
}

/// Write the radial Green kernel, retaining wide internal range when needed.
///
/// # Safety
/// The handle must be live and `out` must hold two writable doubles. Neither
/// destruction nor any mutation of the output buffer may overlap this call.
#[no_mangle]
pub unsafe extern "C" fn jh_green_function(
    handle: *const c_void,
    r: f64,
    source_radius: f64,
    out: *mut f64,
) -> i32 {
    with_ffi_error_boundary(|| {
        write_complex_buffer(
            out,
            &[borrow_solution(handle)?.green_function(r, source_radius)?],
        )
    })
}

/// Write the native angular separation constant as one complex value.
///
/// # Safety
/// `out` must hold two writable doubles, or be null to request an error return.
#[no_mangle]
pub unsafe extern "C" fn jh_separation_constant(
    s: i32,
    l: i32,
    m: i32,
    c_re: f64,
    c_im: f64,
    tolerance: f64,
    out: *mut f64,
) -> i32 {
    with_ffi_error_boundary(|| {
        write_complex_buffer(
            out,
            &[separation_constant(s, l, m, C::new(c_re, c_im), tolerance)?],
        )
    })
}

/// Borrow immutable static version text; never free or modify it.
#[no_mangle]
pub extern "C" fn jh_version() -> *const c_char {
    b"JiangHan Rust 0.1.0; independent angular/Frobenius/asymptotic/Taylor/WKB; mandatory CR\0"
        .as_ptr() as *const c_char
}
