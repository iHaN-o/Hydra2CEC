#!/usr/bin/env bash

set -euo pipefail

ROOT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
if command -v nproc >/dev/null 2>&1; then
    DEFAULT_JOBS=$(nproc)
else
    DEFAULT_JOBS=1
fi
JOBS=${JOBS:-$DEFAULT_JOBS}

(
    cd "$ROOT_DIR/third_party/kissat-sc24"
    ./configure --quiet
    make -j"$JOBS"
)

cmake -S "$ROOT_DIR" -B "$ROOT_DIR/build"
cmake --build "$ROOT_DIR/build" -j"$JOBS"

echo "Built $ROOT_DIR/build/Hydra2CEC"
