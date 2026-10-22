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
if [ -z "${BOOST_INCLUDEDIR:-}" ]; then
    for candidate in /usr/include /opt/homebrew/include "$HOME/anaconda3/include"; do
        if [ -f "$candidate/boost/multiprecision/cpp_complex.hpp" ]; then
            BOOST_INCLUDEDIR="$candidate"
            break
        fi
    done
fi
if [ -z "${BOOST_INCLUDEDIR:-}" ]; then
    echo "Boost headers required: install Boost or set BOOST_INCLUDEDIR." >&2
    exit 2
fi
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

# Build the library beside its destination, then replace it atomically. Processes
# already using the previous library keep their mapped image intact.
library_path="$build_directory/libjianghan_cpp.$suffix"
temporary_library="$(mktemp "$build_directory/.libjianghan_cpp.XXXXXX")"
trap 'rm -f "$temporary_library"' 0
trap 'exit 1' HUP INT TERM
set --
if [ "$suffix" = dylib ]; then
    # Do not embed the temporary filename in consumers of this dylib.
    set -- "-Wl,-install_name,$library_path"
fi

# These variables intentionally contain multiple compiler/linker arguments.
# Debug artifacts have their own directory and never replace release binaries.
"$CXX" -std=c++17 $optimization_flags -I"$BOOST_INCLUDEDIR" -fPIC $library_flag \
    native/cpp/jianghan.cpp $lapack_flags "$@" -o "$temporary_library"
mv -f "$temporary_library" "$library_path"

"$CXX" -std=c++17 $optimization_flags native/cpp/benchmark.cpp \
    -L"$build_directory" -ljianghan_cpp -Wl,-rpath,"$(pwd)/$build_directory" \
    -o "$build_directory/benchmark_cpp"

"$CXX" -std=c++17 $optimization_flags -I"$BOOST_INCLUDEDIR" native/cpp/test.cpp \
    -L"$build_directory" -ljianghan_cpp $lapack_flags -Wl,-rpath,"$(pwd)/$build_directory" \
    -o "$build_directory/test_cpp"

"$CXX" -std=c++17 $optimization_flags native/cpp/example.cpp \
    -L"$build_directory" -ljianghan_cpp -Wl,-rpath,"$(pwd)/$build_directory" \
    -o "$build_directory/example_cpp"
