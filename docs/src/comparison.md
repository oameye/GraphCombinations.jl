# Comparison with nauty, Traces, bliss, and dejavu

nauty and Traces [McKay2014](@cite), bliss, and dejavu are the reference C/C++ solvers for canonical labeling and automorphism groups. This page compares the canonicalization kernels of GraphCombinations.jl against all five native routines (`densenauty`, `sparsenauty`, `Traces`, `bliss`, and `dejavu`) on the same colored graphs.

## Methodology

!!! note "Fairness contract"
    A comparison against C/C++ solvers is only as good as the binaries it runs. We therefore compile every reference solver natively from source on the benchmark machine, not from generic binaries.

    * **Native builds.** nauty 2.8.9 (`densenauty`, `sparsenauty`, `Traces`), bliss, and dejavu 2.1 are compiled natively from source (`-O3` with AVX2/`popcnt` on the compute node).
    * **Every routine.** Each graph runs through `densenauty`, `sparsenauty`, `Traces` (undirected), `bliss`, and `dejavu` (undirected automorphism group) with preallocated buffers. The canonicalizer reference time (`best canon`) is the fastest of `densenauty`, `sparsenauty`, `Traces`, and `bliss`; `best all 5` also includes `dejavu`.
    * **Same task.** Every solver receives the same colored graph, and the harness verifies exact `log10(|Aut|)` agreement across all six solvers (`0` mismatches) and `0 B` warmed allocations in GraphCombinations.jl.
    * **Same machine.** Times are minimum times of repeated calls, measured back-to-back on a single Intel Xeon E5-2680 v3 node (`scc126`, Haswell, single-threaded).

Further caveats:

* `dejavu` computes the automorphism group without producing a canonical labeling; it is included as a modern symmetry-solver reference alongside the four canonicalizers.
* Ratios shift between CPU microarchitectures, so read them as indicators rather than universal constants.

## Results

Across a 65-graph suite spanning small symmetric graphs (`<= 64` vertices), medium structured graphs (`65..128` vertices), large regular and algebraic graphs (`144..512` vertices), sparse cycles (`n = 31..10000`), binary trees (`n = 255..4095`), grids and tori (`15x15` to `50x50`), random sparse graphs (`n = 200..10000`), CFI graphs (up to `cfi-rigid-p20`), and Miyazaki graphs (up to `mz-30`):

| Reference solver | Geometric mean (`GC / ref`) | Graphs faster | Worst ratio |
|---|---:|---:|---:|
| `densenauty` (53 graphs, `n < 1000`) | **0.14x** (7.1x faster) | 53 / 53 | 0.68x |
| `sparsenauty` (64 graphs) | **0.29x** (3.4x faster) | 64 / 64 | 0.99x |
| `Traces` (60 undirected graphs) | **0.35x** (2.9x faster) | 60 / 60 | 0.94x |
| `bliss` (65 graphs) | **0.12x** (8.3x faster) | 65 / 65 | 0.61x |
| `dejavu` (60 undirected graphs, Aut only) | **0.27x** (3.7x faster) | 60 / 60 | 0.94x |
| Fastest canonicalizer per graph (`best canon`) | **0.51x** (1.96x faster) | 65 / 65 | 0.99x |
| Fastest of all five solvers (`best all 5`) | **0.52x** (1.92x faster) | 65 / 65 | 0.99x |

Representative family ratios (time of `canonicalize!` divided by the fastest native canonicalizer and by `dejavu`; below 1 means GraphCombinations is faster):

| Graph family | `GC / best canon` | `GC / dejavu` |
|---|---:|---:|
| Small symmetric (`petersen`, `paley-13`, `rook-4`, `shrikhande`, `Q_5`, `hadamard-16`) | 0.49x to 0.65x | 0.09x to 0.44x |
| KeldyshContraction.jl diagrams (median) | 0.03x | - |
| Simple cycles (`cycle-31` to `cycle-10000`) and disjoint directed cycles (`C12x2+C6x9`) | 0.05x to 0.23x | 0.02x to 0.03x |
| Binary trees (`bintree-255`, `bintree-1023`, `bintree-4095`) | 0.29x to 0.31x | 0.17x to 0.21x |
| Medium structured (`hadamard-20`, `rook-9`, `pg2-7`, `johnson-10-3`, `Q_7`, `hadamard-32`) | 0.28x to 0.50x | 0.24x to 0.34x |
| Projective planes (`pg2-5`, `pg2-7`, `pg2-11`) | 0.30x to 0.62x | 0.28x to 0.59x |
| Grids and tori (`15x15`, `16x16`, `20x20`, `50x50`) | 0.64x to 0.78x | 0.28x to 0.48x |
| Sparse random (`random-di-200`, `random-di-1000`, `random-sp-1000` to `random-sp-10000`) | 0.60x to 0.97x | 0.77x to 0.94x |
| CFI (`cfi-k4` to `cfi-rigid-p20`) and Miyazaki (`mz-4` to `mz-30`) | 0.35x to 0.93x | 0.12x to 0.61x |
| Large regular and algebraic (`rook-12`, `rook-16`, `johnson-11-3`, `johnson-13-3`, `paley-197`, `paley-313`, `Q_8`, `Q_9`, `hadamard-64`) | 0.39x to 0.99x | 0.35x to 0.94x |

Across all 65 graphs in the suite, GraphCombinations is faster than every individual native C/C++ solver (65 / 65 wins against the virtual best of all five solvers, `0.51x` geometric mean against the fastest canonicalizer, `0.52x` against all five). Dedicated `UInt64`, `UInt128`, and 4-word (`256`-bit) bitset kernels with direct CSR loading handle simple graphs up to 256 vertices; a compact 2-queue sparse refinement kernel with `O(n)` structural tree/cycle canonicalization, monotone partition tie-breaking, and incremental Schreier-Sims targeted walks with lazy sifting handles larger and high-symmetry graphs with `0 B` warmed allocations and compact `O(n + m)` cold workspaces (`1.4 MB` at `n = 2000`, `6.5 MB` at `n = 10000`).

## Reproducing

The nauty harness lives in `benchmarks/nauty`, with its own environment. `build_native_nauty.sh` downloads and builds nauty natively; with `NAUTY_LIB` set to the library it prints, `nauty_comparison.jl` times every GraphCombinations route and every nauty routine on the hard corpus and checks the group orders:

```bash
benchmarks/nauty/build_native_nauty.sh /tmp/nauty
export NAUTY_LIB=/tmp/nauty/libnautyTL.so
julia --project=benchmarks/nauty benchmarks/nauty/nauty_comparison.jl
```
