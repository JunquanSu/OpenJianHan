#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."

build_type="${1:-release}"
case "$build_type" in
    release)
        build_directory="native/build"
        optimization_flags="-O3 -DNDEBUG"
        ;;
    debug)
        build_directory="native/build/debug"
        optimization_flags="-O0 -g -fno-omit-frame-pointer"
        ;;
    *)
        echo "Usage: sh native/cpp/build.sh [release|debug]" >&2
        exit 2
        ;;
esac
mkdir -p "$build_directory"

CXX="${CXX:-/usr/bin/clang++}"
case "$(uname -s)" in
    Darwin)
        library_flag="-dynamiclib"
        suffix="dylib"
        lapack_flags="-framework Accelerate"
        ;;
    *)
        library_flag="-shared"
        suffix="so"
        lapack_flags="-llapack -lblas"
        ;;
esac

# These two variables intentionally contain multiple compiler/linker arguments.
# Debug artifacts have their own directory and never replace release binaries.
"$CXX" -std=c++17 $optimization_flags -fPIC $library_flag \
    native/cpp/jianghan.cpp $lapack_flags \
    -o "$build_directory/libjianghan_cpp.$suffix"

"$CXX" -std=c++17 $optimization_flags native/cpp/benchmark.cpp \
    -L"$build_directory" -ljianghan_cpp -Wl,-rpath,"$(pwd)/$build_directory" \
    -o "$build_directory/benchmark_cpp"

"$CXX" -std=c++17 $optimization_flags native/cpp/test.cpp \
    -L"$build_directory" -ljianghan_cpp $lapack_flags -Wl,-rpath,"$(pwd)/$build_directory" \
    -o "$build_directory/test_cpp"

"$CXX" -std=c++17 $optimization_flags native/cpp/example.cpp \
    -L"$build_directory" -ljianghan_cpp -Wl,-rpath,"$(pwd)/$build_directory" \
    -o "$build_directory/example_cpp"
