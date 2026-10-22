//! Independent Jiang--Han radial solver and native angular separation constant.
//!
//! Start with [`Solution::create`], then [`Solution::evaluate`]. The shared C ABI
//! is declared in `native/include/jianghan.h`; Python and Julia wrap that ABI.
//! Numerical conventions and module navigation are documented in this crate's README.

mod analyticity;
mod angular;
mod boundary;
mod complex;
mod continuation;
mod ffi;
mod lateral;
mod lateral_mp;
mod mode;
mod multiprecision;
mod polynomial;
mod precision;
mod solver;
mod wkb;

pub use angular::separation_constant;
pub use complex::C;
pub use ffi::*;
pub use solver::Solution;

#[cfg(test)]
mod tests;
