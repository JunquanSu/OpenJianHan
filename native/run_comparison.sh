#!/bin/sh
# Run serially: parallel benchmark jobs would contaminate language comparisons.
set -eu
JH_ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$JH_ROOT"
JH_PYTHON_BIN=${JH_PYTHON_BIN:-python3}
JH_JULIA_BIN=${JH_JULIA_BIN:-julia}
JH_SAMPLES=${JH_SAMPLES:-15}
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
case "$(uname -s)" in Darwin) JH_SUFFIX=dylib;; *) JH_SUFFIX=so;; esac
mkdir -p output
native/build/benchmark_driver "native/build/libjianghan_cpp.$JH_SUFFIX" cpp \
    native/testdata/modes.csv "$JH_SAMPLES" > output/comparison_native_cpp.csv
native/build/benchmark_driver "native/build/libjianghan_rust.$JH_SUFFIX" rust \
    native/testdata/modes.csv "$JH_SAMPLES" > output/comparison_native_rust.csv
# The direct Rust executable currently uses its own fixed 10-sample contract.
native/build/jianghan-rust-benchmark native/testdata/modes.csv > output/comparison_rust_direct.csv
"$JH_PYTHON_BIN" native/benchmark_python.py "$JH_SAMPLES" > output/comparison_python.csv
"$JH_JULIA_BIN" --project=. native/benchmark_julia.jl "$JH_SAMPLES" > output/comparison_julia.csv
"$JH_PYTHON_BIN" native/summarize_comparison.py
JH_JULIA_BIN="$JH_JULIA_BIN" "$JH_PYTHON_BIN" native/capture_environment.py --samples "$JH_SAMPLES"
