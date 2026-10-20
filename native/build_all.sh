#!/bin/sh
set -eu
JH_ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$JH_ROOT"
sh native/cpp/build.sh
sh native/rust/build.sh
JH_CXX=${CXX:-c++}
case "$(uname -s)" in
    Darwin) "$JH_CXX" -O3 -std=c++17 native/benchmark_driver.cpp -o native/build/benchmark_driver ;;
    *) "$JH_CXX" -O3 -std=c++17 native/benchmark_driver.cpp -ldl -o native/build/benchmark_driver ;;
esac
