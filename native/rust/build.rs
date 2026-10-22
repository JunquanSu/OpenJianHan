//! Find a scalar MPFR runtime; no Julia or C++ solver is linked or called.
use std::path::{Path, PathBuf};

fn has_mpfr(path: &Path) -> bool {
    ["libmpfr.dylib", "libmpfr.so", "libmpfr.a"]
        .iter()
        .any(|name| path.join(name).exists())
}

fn main() {
    println!("cargo:rerun-if-env-changed=JH_MPFR_DIR");
    let mut candidates = Vec::<PathBuf>::new();
    if let Some(path) = std::env::var_os("JH_MPFR_DIR") {
        candidates.push(path.into());
    }
    candidates.extend(
        [
            "/opt/homebrew/lib",
            "/usr/local/lib",
            "/usr/lib",
            "/usr/lib/x86_64-linux-gnu",
            "/usr/lib/aarch64-linux-gnu",
        ]
        .map(PathBuf::from),
    );
    if let Some(home) = std::env::var_os("HOME") {
        if let Ok(entries) = std::fs::read_dir(PathBuf::from(home).join(".julia/juliaup")) {
            let mut bundled: Vec<_> = entries
                .flatten()
                .map(|e| e.path().join("lib/julia"))
                .collect();
            bundled.sort();
            candidates.extend(bundled);
        }
    }
    if let Some(path) = candidates.into_iter().find(|path| has_mpfr(path)) {
        println!("cargo:rustc-link-search=native={}", path.display());
        println!("cargo:rustc-link-arg=-Wl,-rpath,{}", path.display());
    }
    println!("cargo:rustc-link-lib=mpfr");
}
