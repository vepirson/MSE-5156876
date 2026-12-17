#!/usr/bin/env bash
# Build the three programs: src/subq_engine.cpp, src/brute_pairs.cpp, src/quadratic_engine.cpp -> bin/.
# The campaigns of record used -march=native (the default here). Set ARCH=x86-64-v2 (or any -march value) for a
# portable binary, the output does not depend on it. Prints the compiler and the SHA-256 of sources and binaries.
set -euo pipefail
cd "$(dirname "$0")/.."
ARCH="${ARCH:-native}"
mkdir -p bin
g++ -O3 -march="$ARCH" -pthread -o bin/subq_engine src/subq_engine.cpp
g++ -O3 -march="$ARCH" -o bin/brute_pairs src/brute_pairs.cpp
g++ -O3 -march="$ARCH" -fopenmp -o bin/quadratic_engine src/quadratic_engine.cpp
echo "compiler: $(g++ --version | head -n 1)"
sha256sum src/subq_engine.cpp src/brute_pairs.cpp src/quadratic_engine.cpp bin/subq_engine bin/brute_pairs bin/quadratic_engine
echo "built bin/subq_engine bin/brute_pairs bin/quadratic_engine"
