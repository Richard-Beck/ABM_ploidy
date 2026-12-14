#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ ! -f json.hpp ]]; then
  curl -fsSL https://raw.githubusercontent.com/nlohmann/json/v3.11.1/single_include/nlohmann/json.hpp -o json.hpp
fi
echo '9279dc616aac67efce68967f118051b50236612b90572e059783d368bd78687e  json.hpp' | sha256sum -c -
nvcc -O3 -std=c++17 -arch="${CUDA_ARCH:-sm_80}" -Xcompiler=-fopenmp rd_gpu.cu main.cpp -o fig5d
