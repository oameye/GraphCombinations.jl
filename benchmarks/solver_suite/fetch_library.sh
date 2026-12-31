#!/usr/bin/env bash
# Download the graph library of the nauty and Traces authors (about 1 GB unpacked), one
# subdirectory per graph family, for `compare.jl --library=DIR`.
#
# Usage: fetch_library.sh DIR
set -euo pipefail

DIR="${1:?usage: fetch_library.sh DIR}"
URL="https://pallini.di.uniroma1.it/library"
ARCHIVES=(
    conauto_dim/{chh,tnn,usr}
    here_dim/{combinatorial,f-lex,hypercubes,ran10,ran2,ranreg,ransq,rantree,tran}
    misc/dim/Aff25
    saucy_dim/{dac,internet,ispd,states}
    undirected_dim/{ag,cfi,cmz,grid-w,grid,had-sw,had,kef,k,latin-sw,latin,lattice,mz-aug2,mz-aug}
    undirected_dim/{mz,paley,pg,pp,rnd-3-reg,sat_cfi,sts-sw,sts,triang}
)
for archive in "${ARCHIVES[@]}"; do
    family="$(sed 's#_dim##; s#/dim/#/#; s#/#-#' <<<"$archive")"
    mkdir -p "$DIR/$family"
    curl -sSfL --retry 3 "$URL/$archive.zip" -o "$DIR/$family.zip"
    unzip -q -o -j "$DIR/$family.zip" -d "$DIR/$family"
    rm "$DIR/$family.zip"
done
