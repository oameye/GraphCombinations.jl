#!/usr/bin/env bash
# Reproducible native build script for pinned external graph isomorphism / automorphism solvers:
#   - nauty 2.9.3  -> libnauty_shared.so  (densenauty, sparsenauty, Traces)
#   - bliss 0.77   -> libbliss_wrap.so    (bliss::Graph, bliss::Digraph)
#   - dejavu 2.1   -> libdejavu_wrap.so   (dejavu::solver)
#   - sassy        -> libsassy_wrap.so    (sassy + Traces / nauty / bliss)
#
# Usage:
#   ./build_solvers.sh [output_dir]
#
# Default output_dir: <script_dir>/native_libs

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="$(realpath -m "${1:-$SCRIPT_DIR/native_libs}")"
SRC_DIR="${SOLVER_SRC_CACHE:-$SCRIPT_DIR/src_cache}"
WRAP_DIR="$SCRIPT_DIR/c_wrappers"

CC="${CC:-gcc}"
CXX="${CXX:-g++}"
ARCH_FLAGS="${ARCH_FLAGS:--march=native}"
ARCH_FLAGS_ARR=()
read -r -a ARCH_FLAGS_ARR <<< "$ARCH_FLAGS"
COMMON_FLAGS=(-O3 -fPIC -fno-semantic-interposition -shared "${ARCH_FLAGS_ARR[@]+"${ARCH_FLAGS_ARR[@]}"}")

NAUTY_VERSION="2_9_3"
NAUTY_URL="https://users.cecs.anu.edu.au/~bdm/nauty/nauty${NAUTY_VERSION}.tar.gz"
BLISS_REPO="https://github.com/scipopt/bliss.git"
BLISS_COMMIT="95f4e55d3cd2af50738798fa5bf3f9ab699e63a8" # v0.77
DEJAVU_REPO="https://github.com/markusa4/dejavu.git"
DEJAVU_COMMIT="89365be6a1c080f5795a4d8e7bfd5b8133cdaaef" # v2.1
SASSY_REPO="https://github.com/markusa4/sassy.git"
SASSY_COMMIT="c5f18a370e7ecd78a0c274b46efeae687b175ba5"

mkdir -p "$OUT_DIR" "$SRC_DIR"

fetch_git_pinned() {
    local repo="$1"
    local commit="$2"
    local dest="$3"
    if [[ ! -d "$dest/.git" ]]; then
        git clone --quiet "$repo" "$dest"
    fi
    git -C "$dest" fetch --quiet --tags origin || true
    git -C "$dest" checkout --quiet "$commit"
}

echo "==> [1/4] Building nauty 2.9.3 -> $OUT_DIR/libnauty_shared.so"
NAUTY_DIR="$SRC_DIR/nauty${NAUTY_VERSION}"
if [[ ! -d "$NAUTY_DIR" ]]; then
    curl -sSfL "$NAUTY_URL" | tar -xz -C "$SRC_DIR"
fi
if [[ ! -f "$NAUTY_DIR/.configured" ]]; then
    (cd "$NAUTY_DIR" && ./configure > /dev/null 2>&1)
    touch "$NAUTY_DIR/.configured"
fi
"$CC" -w "${COMMON_FLAGS[@]}" -DWORDSIZE=64 -DMAXN=0 -mpopcnt \
    -I"$NAUTY_DIR" \
    "$NAUTY_DIR/nauty.c" \
    "$NAUTY_DIR/nautil.c" \
    "$NAUTY_DIR/naugraph.c" \
    "$NAUTY_DIR/schreier.c" \
    "$NAUTY_DIR/naurng.c" \
    "$NAUTY_DIR/nausparse.c" \
    "$NAUTY_DIR/nautinv.c" \
    "$NAUTY_DIR/traces.c" \
    "$WRAP_DIR/nauty_wrapper.c" \
    -o "$OUT_DIR/libnauty_shared.so"

echo "==> [2/4] Building bliss 0.77 -> $OUT_DIR/libbliss_wrap.so"
BLISS_DIR="$SRC_DIR/bliss"
fetch_git_pinned "$BLISS_REPO" "$BLISS_COMMIT" "$BLISS_DIR"
"$CXX" "${COMMON_FLAGS[@]}" -DNDEBUG \
    -I"$BLISS_DIR/include" \
    "$BLISS_DIR/src/abstractgraph.cc" \
    "$BLISS_DIR/src/defs.cc" \
    "$BLISS_DIR/src/digraph.cc" \
    "$BLISS_DIR/src/graph.cc" \
    "$BLISS_DIR/src/orbit.cc" \
    "$BLISS_DIR/src/partition.cc" \
    "$BLISS_DIR/src/uintseqhash.cc" \
    "$BLISS_DIR/src/utils.cc" \
    "$WRAP_DIR/bliss_wrapper.cpp" \
    -o "$OUT_DIR/libbliss_wrap.so"

echo "==> [3/4] Building dejavu 2.1 -> $OUT_DIR/libdejavu_wrap.so"
DEJAVU_DIR="$SRC_DIR/dejavu"
fetch_git_pinned "$DEJAVU_REPO" "$DEJAVU_COMMIT" "$DEJAVU_DIR"
"$CXX" "${COMMON_FLAGS[@]}" -std=c++17 -DNDEBUG \
    -I"$DEJAVU_DIR" \
    "$WRAP_DIR/dejavu_wrapper.cpp" \
    -o "$OUT_DIR/libdejavu_wrap.so"

echo "==> [4/4] Building sassy -> $OUT_DIR/libsassy_wrap.so"
SASSY_DIR="$SRC_DIR/sassy"
fetch_git_pinned "$SASSY_REPO" "$SASSY_COMMIT" "$SASSY_DIR"
"$CXX" "${COMMON_FLAGS[@]}" -std=c++17 -DNDEBUG -DWORDSIZE=64 -DMAXN=0 \
    -I"$SASSY_DIR" \
    -I"$NAUTY_DIR" \
    -I"$BLISS_DIR/include" \
    "$WRAP_DIR/sassy_wrapper.cpp" \
    -L"$OUT_DIR" -Wl,-rpath,'$ORIGIN' \
    -lnauty_shared -lbliss_wrap \
    -o "$OUT_DIR/libsassy_wrap.so"

echo ""
echo "Built native solver libraries in: $OUT_DIR"
ls -lh "$OUT_DIR"/lib*.so
echo ""
echo "Export if using a non-default directory:"
echo "  export SOLVER_LIB_DIR=$OUT_DIR"
