#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
mkdir -p native/build
CXX="${CXX:-/usr/bin/clang++}"
case "$(uname -s)" in
  Darwin) library_flag="-dynamiclib"; suffix="dylib"; lapack="-framework Accelerate" ;;
  *) library_flag="-shared"; suffix="so"; lapack="-llapack -lblas" ;;
esac
# Intentional word splitting for platform linker arguments.
"$CXX" -std=c++17 -O3 -DNDEBUG -fPIC $library_flag \
  native/cpp/jianghan.cpp $lapack -o "native/build/libjianghan_cpp.$suffix"
"$CXX" -std=c++17 -O3 -DNDEBUG native/cpp/benchmark.cpp \
  -Lnative/build -ljianghan_cpp -Wl,-rpath,"$(pwd)/native/build" \
  -o native/build/benchmark_cpp
"$CXX" -std=c++17 -O3 native/cpp/test.cpp $lapack -o native/build/test_cpp
