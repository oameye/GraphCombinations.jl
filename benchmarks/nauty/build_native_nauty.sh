#!/usr/bin/env bash
# Build nauty with the flags of its own configure (-O4 -mpopcnt -march=native) as one shared
# library, for the native columns of nauty_comparison.jl. The nauty_jll binary is a generic
# build without popcnt. Usage: build_native_nauty.sh <output directory>
set -euo pipefail
out=$(realpath "${1:?output directory}")
version=2_8_9
mkdir -p "$out/src"
curl -sSfL "https://users.cecs.anu.edu.au/~bdm/nauty/nauty$version.tar.gz" | tar -xz -C "$out/src"
cd "$out/src/nauty$version"
./configure > /dev/null 2>&1
gcc -w -O3 -mpopcnt -march=native -fPIC -shared -DWORDSIZE=64 -DMAXN=0 -o "$out/libnautyTL.so" \
    nauty.c nautil.c naugraph.c schreier.c naurng.c nausparse.c traces.c
echo "export NAUTY_LIB=$out/libnautyTL.so"
