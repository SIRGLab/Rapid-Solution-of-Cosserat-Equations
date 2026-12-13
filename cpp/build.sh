#!/usr/bin/env bash
# Build without CMake. Uses $CXX, else c++/clang++, else the pip "ziglang" compiler.
set -euo pipefail
cd "$(dirname "$0")"
if [[ -n "${CXX:-}" ]]; then
  CC=($CXX)
elif command -v c++ >/dev/null; then
  CC=(c++)
elif command -v clang++ >/dev/null; then
  CC=(clang++)
elif python3 -c "import ziglang" 2>/dev/null; then
  CC=(python3 -m ziglang c++)
elif [[ -x ../.venv/bin/python ]] && ../.venv/bin/python -c "import ziglang" 2>/dev/null; then
  CC=(../.venv/bin/python -m ziglang c++)
else
  echo "no C++ compiler found (set CXX, or: pip install ziglang)" >&2
  exit 1
fi
mkdir -p build
FLAGS=(-std=c++17 -O3 -Wall -Wextra -Iinclude)
SRC=(src/rod.cpp src/solvers.cpp)
"${CC[@]}" "${FLAGS[@]}" "${SRC[@]}" src/simulate.cpp -o build/cosserat_simulate -pthread
"${CC[@]}" "${FLAGS[@]}" "${SRC[@]}" tests/test_core.cpp -o build/cosserat_tests
echo "built cpp/build/cosserat_simulate and cpp/build/cosserat_tests"
