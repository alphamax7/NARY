//! C ABI for the Python package: `python/nary/_rust.py` loads this crate as a cdylib
//! with `ctypes` and calls these functions.
//!
//! Every factoring function writes `[a, b, width, tested]` into `out` (four `u64`s) and
//! returns 1 when a factor was found, 0 otherwise (prime, `n < 4`, or no factor).

use std::ffi::c_void;

use crate::lattice;
use crate::{lehman as lehman_rs, ladder as ladder_rs, ladder_stream as stream_rs, ladder_wheel as wheel_rs};
use crate::Factor;

/// Write a `Factor` (or the zero sentinel) into `out`; returns 1 for `Some`, 0 for `None`.
///
/// # Safety
/// `out` must point to four writable `u64`s.
unsafe fn write_factor(out: *mut u64, f: Option<Factor>) -> i32 {
    if out.is_null() {
        return 0;
    }
    match f {
        Some(f) => {
            *out = f.a;
            *out.add(1) = f.b;
            *out.add(2) = f.width as u64;
            *out.add(3) = f.tested;
            1
        }
        None => {
            *out = 0;
            *out.add(1) = 0;
            *out.add(2) = 0;
            *out.add(3) = 0;
            0
        }
    }
}

/// `ladder(n)`: the smallest factor pair, or 0.
///
/// # Safety
/// `out` must point to four writable `u64`s.
#[no_mangle]
pub unsafe extern "C" fn nary_ladder(n: u64, out: *mut u64) -> i32 {
    write_factor(out, ladder_rs(n))
}

/// `ladder_stream(n)`: the same walk with O(1) memory.
///
/// # Safety
/// `out` must point to four writable `u64`s.
#[no_mangle]
pub unsafe extern "C" fn nary_ladder_stream(n: u64, out: *mut u64) -> i32 {
    write_factor(out, stream_rs(n))
}

/// `ladder_wheel(n, wheel)`: the wheel walk (wheel must be a multiple of 30).
///
/// # Safety
/// `out` must point to four writable `u64`s.
#[no_mangle]
pub unsafe extern "C" fn nary_ladder_wheel(n: u64, wheel: u64, out: *mut u64) -> i32 {
    write_factor(out, wheel_rs(n, wheel))
}

/// `lehman(n)`: deterministic `O(n^(1/3))` factoring.
///
/// # Safety
/// `out` must point to four writable `u64`s.
#[no_mangle]
pub unsafe extern "C" fn nary_lehman(n: u64, out: *mut u64) -> i32 {
    write_factor(out, lehman_rs(n))
}

/// `ladder_cut(n)`: the rung `ceil(d/2)` walk finished by Coppersmith.
///
/// # Safety
/// `out` must point to four writable `u64`s.
#[no_mangle]
pub unsafe extern "C" fn nary_ladder_cut(n: u64, out: *mut u64) -> i32 {
    write_factor(out, lattice::ladder_cut(n))
}

/// `isqrt(n)`: floor of the square root.
#[no_mangle]
pub extern "C" fn nary_isqrt(n: u64) -> u64 {
    crate::isqrt(n)
}

/// `rung_size(width)`: `4 * 10^(width - 1)`, the number of nodes on a rung.
#[no_mangle]
pub extern "C" fn nary_rung_size(width: u32) -> u64 {
    crate::rung_size(width)
}

/// `choose_m(n, x_bound)`: the smallest lattice size whose root bound covers `x_bound`.
#[no_mangle]
pub extern "C" fn nary_choose_m(n: u64, x_bound: u64) -> u64 {
    lattice::choose_m(n, x_bound) as u64
}


/// Progress callback for the `_progress` variants: `ctx` is opaque; `width` is the rung
/// (or the cut rung), `tested` the nodes tested so far in it and `total` its size.
pub type ProgressCb = extern "C" fn(ctx: *mut c_void, width: u64, tested: u64, total: u64);

/// `ladder(n)` with a progress callback.
///
/// # Safety
/// `out` must point to four writable `u64`s and `cb` must be a valid function pointer.
#[no_mangle]
pub unsafe extern "C" fn nary_ladder_progress(
    n: u64,
    out: *mut u64,
    cb: ProgressCb,
    ctx: *mut c_void,
) -> i32 {
    write_factor(out, crate::ladder_with(n, |w, t, tot| cb(ctx, w as u64, t, tot)))
}

/// `ladder_cut(n)` with a progress callback.
///
/// # Safety
/// `out` must point to four writable `u64`s and `cb` must be a valid function pointer.
#[no_mangle]
pub unsafe extern "C" fn nary_ladder_cut_progress(
    n: u64,
    out: *mut u64,
    cb: ProgressCb,
    ctx: *mut c_void,
) -> i32 {
    write_factor(
        out,
        lattice::ladder_cut_with(n, |w, t, tot| cb(ctx, w as u64, t, tot)),
    )
}
