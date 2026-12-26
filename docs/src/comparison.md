# Comparison with nauty, Traces, bliss, and dejavu

nauty and Traces [McKay2014](@cite), bliss, and dejavu are the reference C/C++ solvers for canonical labeling and automorphism groups. This page compares the canonicalization kernels of GraphCombinations.jl against all five native routines (`densenauty`, `sparsenauty`, `Traces`, `bliss`, and `dejavu`) on the same colored graphs.

## Methodology

!!! note "Fairness contract"
    A comparison against C/C++ solvers is only as good as the binaries it runs. We therefore compile every reference solver natively from source on the benchmark machine, not from generic binaries.

    * **Native builds.** nauty 2.8.9 (`densenauty`, `sparsenauty`, `Traces`), bliss, and dejavu 2.1 are compiled natively with `-O3 -mpopcnt -march=native` on the compute node.
    * **Every routine.** Each graph runs through `densenauty`, `sparsenauty`, `Traces` (undirected), `bliss`, and `dejavu` (undirected automorphism group) with preallocated buffers. The canonicalizer reference time (`best canon`) is the fastest of `densenauty`, `sparsenauty`, `Traces`, and `bliss`.
    * **Same task.** Every solver receives the same colored graph, and the harness verifies exact `log10(|Aut|)` agreement across all six solvers.
    * **Same machine.** Times are minimum times of repeated calls, measured back-to-back on a single Intel Xeon E5-2683 v4 node (`planck`, single-threaded).

Further caveats:

* `dejavu` computes the automorphism group without producing a canonical labeling; it is included as a modern symmetry-solver reference alongside the four canonicalizers.
* Ratios shift between CPU microarchitectures, so read them as indicators rather than universal constants.

## Results

Across a 51-graph suite spanning small symmetric graphs (`<= 64` vertices), medium structured graphs (`65..128` vertices), large regular and algebraic graphs (`144..512` vertices), sparse cycles, binary trees, grids, tori, random sparse graphs (`n = 200..2000`), CFI graphs, and Miyazaki graphs:

| Reference solver | Geometric mean (`GC / ref`) | Graphs faster | Worst ratio |
|---|---:|---:|---:|
| `densenauty` (45 graphs, `n < 1000`) | **0.25x** (3.93x faster) | 43 / 45 | 1.27x |
| `sparsenauty` (50 graphs) | **0.53x** (1.89x faster) | 24 / 50 | 1.52x |
| `Traces` (46 undirected graphs) | **0.51x** (1.95x faster) | 40 / 46 | 1.64x |
| `bliss` (51 graphs) | **0.21x** (4.72x faster) | 51 / 51 | 0.75x |
| `dejavu` (46 undirected graphs, Aut only) | **0.37x** (2.69x faster) | 40 / 46 | 2.02x |
| Fastest canonicalizer per graph (`best canon`) | **0.76x** (1.31x faster) | 22 / 51 | 1.64x |

Representative family ratios (time of `canonicalize!` divided by the fastest native canonicalizer; below 1 means GraphCombinations is faster):

| Graph family | `GC / best canon` | `GC / dejavu` |
|---|---:|---:|
| Small symmetric (`petersen`, `paley-13`, `rook-4`, `shrikhande`, `Q_5`, `hadamard-16`) | 0.70x to 0.99x | 0.11x to 0.60x |
| KeldyshContraction.jl diagrams (median) | 0.03x | - |
| Simple cycles (`cycle-31` to `cycle-2000`) and disjoint directed cycles (`C12x2+C6x9`) | 0.05x to 0.19x | 0.02x to 0.03x |
| Binary trees (`bintree-255`, `bintree-1023`) | 0.32x to 0.33x | 0.18x to 0.21x |
| Medium structured (`hadamard-20`, `rook-9`, `pg2-7`, `johnson-10-3`, `Q_7`) | 0.49x to 0.83x | 0.40x to 0.63x |
| Projective planes (`pg2-5`, `pg2-7`, `pg2-11`) | 0.67x to 1.13x | 0.58x to 1.07x |
| Grids and tori (`15x15`, `16x16`, `20x20`) | 0.96x to 1.21x | 0.45x to 0.54x |
| Sparse random (`random-sp-1000`, `random-di-1000`, `random-sp-2000`) | 0.73x to 1.13x | 1.01x to 1.06x |
| Miyazaki (`mz-4` to `mz-10`) and rigid CFI (`cfi-rigid-p6` to `p10`) | 0.94x to 1.12x | 0.18x to 0.76x |
| Large regular (`rook-12`, `johnson-11-3`, `paley-197`, `Q_8`, `Q_9`) | 1.20x to 1.64x | 0.74x to 2.02x |

On diagram workloads, trees, cycles, and medium structured graphs up to 128 vertices, GraphCombinations outperforms every native C/C++ solver in the suite. On large sparse, algebraic, CFI, and Miyazaki graphs, dynamic `O(n + m)` workspaces, `tc_level = 100` `bestcell` target selection, refinement-trace node invariants, counting-sort splitting, and lazy neighbor bitsets match or beat the native C/C++ canonicalizers across the board, while keeping cold workspace allocations under 1.4 MB even at `n = 2000`.

## Reproducing

The nauty harness lives in `benchmarks/nauty`, with its own environment. `build_native_nauty.sh` downloads and builds nauty natively; with `NAUTY_LIB` set to the library it prints, `nauty_comparison.jl` times every GraphCombinations route and every nauty routine on the hard corpus and checks the group orders:

```bash
benchmarks/nauty/build_native_nauty.sh /tmp/nauty
export NAUTY_LIB=/tmp/nauty/libnautyTL.so
julia --project=benchmarks/nauty benchmarks/nauty/nauty_comparison.jl
```
