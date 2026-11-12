#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

CXX_BIN="${CXX:-g++}"
LIBSTDCPP="$("$CXX_BIN" -print-file-name=libstdc++.so)"
LIBDIR="$(dirname "$LIBSTDCPP")"

"$CXX_BIN" ${CXXFLAGS:-} -O3 -DNDEBUG -std=c++17 -fopenmp -march=native \
  -static-libstdc++ -static-libgcc -Wl,-rpath,"$LIBDIR" search.cpp -o searcher
