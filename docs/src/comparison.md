# Comparison with nauty, Traces, bliss, and dejavu

nauty and Traces [McKay2014](@cite), bliss, and dejavu are the reference C/C++ solvers for canonical labeling and automorphism groups. This page compares both [`canonicalize!`](@ref) and [`automorphism_group`](@ref) in GraphCombinations.jl against all five native routines (`densenauty`, `sparsenauty`, `Traces`, `bliss`, and `dejavu`) on the same colored graphs.

## Methodology

!!! note "Fairness contract"
    A comparison against C/C++ solvers is only as good as the binaries it runs. We therefore compile every reference solver natively from source on the benchmark machine, not from generic binaries.

    * **Native builds.** nauty 2.8.9 (`densenauty`, `sparsenauty`, `Traces`), bliss, and dejavu 2.1 are compiled natively from source (`-O3` with AVX2/`popcnt` on the compute node).
    * **Every routine.** Each graph runs through `densenauty`, `sparsenauty`, `Traces` (undirected), `bliss`, and `dejavu` (undirected automorphism group) with preallocated buffers. The canonicalizer reference time (`best canon`) is the fastest of `densenauty`, `sparsenauty`, `Traces`, and `bliss`; `best all 5` also includes `dejavu`.
    * **Same task.** Every solver receives the same colored graph, and the harness verifies exact `log10(|Aut|)` agreement across all six solvers (`0` mismatches) and `0 B` warmed allocations in `canonicalize!`. On the automorphism-group task, `densenauty`, `sparsenauty`, and `Traces` run with `getcanon = 0`, while [`automorphism_group`](@ref) allocates a fresh workspace per call and materializes full `Vector{Int}` generators.
    * **Same machine.** Times are minimum times of repeated calls, measured back-to-back on a single Intel Xeon E5-2680 v3 node (`scc123`, Haswell, single-threaded).

Further caveats:

* `dejavu` computes the automorphism group without producing a canonical labeling; it is included as a modern symmetry-solver reference alongside the four canonicalizers.
* Ratios shift between CPU microarchitectures, so read them as indicators rather than universal constants.

## Core canonicalization suite (65 graphs, `n = 10..10000`)

Across the 65-graph core suite spanning small symmetric graphs (`<= 64` vertices), medium structured graphs (`65..128` vertices), large regular and algebraic graphs (`144..512` vertices), sparse cycles (`n = 31..10000`), binary trees (`n = 255..4095`), grids and tori (`15x15` to `50x50`), random sparse graphs (`n = 200..10000`), CFI graphs (up to `cfi-rigid-p20`), and Miyazaki graphs (up to `mz-30`):

| Reference solver | Geometric mean (`GC / ref`) | Graphs faster | Worst ratio |
|---|---:|---:|---:|
| `densenauty` (53 graphs, `n < 1000`) | **0.15x** (6.7x faster) | 53 / 53 | 0.75x |
| `sparsenauty` (64 graphs) | **0.30x** (3.3x faster) | 62 / 64 | 1.09x |
| `Traces` (60 undirected graphs) | **0.37x** (2.7x faster) | 58 / 60 | 1.04x |
| `bliss` (65 graphs) | **0.13x** (7.7x faster) | 65 / 65 | 0.73x |
| `dejavu` (60 undirected graphs, Aut only) | **0.28x** (3.6x faster) | 59 / 60 | 1.04x |
| Fastest canonicalizer per graph (`best canon`) | **0.53x** (1.89x faster) | 61 / 65 | 1.09x |
| Fastest of all five solvers (`best all 5`) | **0.55x** (1.82x faster) | 61 / 65 | 1.09x |

## Extreme frontier suite (44 graphs, `n = 70..50000`)

To stress dense graphs above 256 vertices (`paley-313/509/733`, `hadamard-84/128`, `rook-20/25`, `johnson-13/14/15-3`, `triangular-25`), 1-WL-blind strongly regular graphs (broken Latin squares `latin-brk-12/16`, cyclic Latin squares `latin-cyc-12/20`, Steiner triple systems `sts-21/27/33/39`, symplectic polar graphs `sp4-5/7`), large geometries (`pg2-13/17`, `ag2-11/13`, `hypercube-10`), twin-rich wreath products (`wreath-K8-C32`, `wreath-K4-C128`, `wreath-K16-C16`), high-symmetry SAT/CFI/Miyazaki families (`php-10/12/15`, `cfi-tor-*`, `cfi-rigid-p50`, `mz-50`, `mz-true-50`), and large sparse graphs (`bintree-16383`, `grid-100x100`, `torus-100x100`, `random-di-5000`, `random-sp-25000/50000`):

### Canonical labeling (`canonicalize!`, `0 B` warmed allocations)

| Reference solver | Geometric mean (`GC / ref`) | Graphs faster | Worst ratio |
|---|---:|---:|---:|
| `densenauty` (37 graphs, `n <= 1024`) | **0.06x** (16.7x faster) | 37 / 37 | 0.74x |
| `sparsenauty` (41 graphs, `n <= 20000`) | **0.16x** (6.3x faster) | 40 / 41 | 1.06x |
| `Traces` (43 undirected graphs) | **0.25x** (4.0x faster) | 42 / 43 | 1.30x |
| `bliss` (44 graphs) | **0.09x** (11.1x faster) | 44 / 44 | 0.77x |
| `dejavu` (43 undirected graphs, Aut only) | **0.43x** (2.3x faster) | 35 / 43 | 1.68x |
| Fastest canonicalizer per graph (`best canon`) | **0.41x** (2.44x faster) | 42 / 44 | 1.30x |
| Fastest of all five solvers (`best all 5`) | **0.55x** (1.82x faster) | 35 / 44 | 1.68x |

### Automorphism group (`automorphism_group`, one-shot with full generators)

| Reference solver | Geometric mean (`GC / ref`) | Graphs faster |
|---|---:|---:|
| `densenauty` (`getcanon = 0`, 37 graphs) | **0.12x** (8.3x faster) | 34 / 37 |
| `sparsenauty` (`getcanon = 0`, 41 graphs) | **0.27x** (3.7x faster) | 37 / 41 |
| `Traces` (`getcanon = 0`, 43 undirected graphs) | **0.39x** (2.6x faster) | 36 / 43 |
| `bliss` (44 graphs) | **0.12x** (8.3x faster) | 42 / 44 |
| `dejavu` (43 undirected graphs) | **0.60x** (1.67x faster) | 30 / 43 |
| Fastest canonicalizer (`best canon`, `getcanon = 0`) | **0.66x** (1.52x faster) | 32 / 44 |
| Fastest of all five solvers (`best all 5`) | **0.86x** (1.16x faster) | 24 / 44 |

Representative frontier ratios (below 1 means GraphCombinations is faster):

| Graph family | `canonicalize! / best canon` | `canonicalize! / dejavu` | `automorphism_group / dejavu` |
|---|---:|---:|---:|
| Dense Paley and Hadamard (`paley-509/733`, `hadamard-84/128`) | 0.39x to 0.88x | 0.39x to 0.93x | 0.32x to 1.58x |
| Johnson, triangular, rook (`johnson-13..15-3`, `triangular-25`, `rook-20/25`) | 0.40x to 0.81x | 0.56x to 1.48x | 0.71x to 1.67x |
| 1-WL-blind Latin squares (`latin-cyc-12/20`, `latin-brk-12/16`) | 0.32x to 0.96x | 0.32x to 0.96x | 0.18x to 0.30x |
| Steiner triple systems (`sts-21/27/33/39`) | 0.16x to 0.45x | 0.16x to 0.45x | 0.09x to 0.25x |
| Projective and affine planes (`pg2-13/17`, `ag2-11/13`) and `Q_10` | 0.41x to 0.84x | 0.41x to 0.84x | 0.34x to 1.07x |
| Wreath products (`wreath-K8-C32`, `wreath-K4-C128`, `wreath-K16-C16`) | 0.01x | 0.06x to 0.08x | 0.11x to 0.18x |
| Pigeonhole, CFI, Miyazaki (`php-10..15`, `cfi-rigid-p50`, `mz-50`, `mz-true-50`) | 0.18x to 0.58x | 0.65x to 1.68x | 0.49x to 2.18x |
| Large sparse (`bintree-16383`, `grid-100x100`, `torus-100x100`, `random-sp-25k/50k`) | 0.28x to 0.97x | 0.23x to 1.08x | 0.39x to 2.52x |

Dedicated `UInt64`, `UInt128`, 4-word (`256`-bit), and 8-word (`512`-bit) bitset kernels with direct CSR loading and Traces-style step-by-step early trace aborts handle simple dense graphs up to 512 vertices; exact `O(n + m)` true/false twin module quotienting collapses wreath products and twin blowups before search; and a compact 2-queue sparse refinement kernel with 4-way unrolled bitset accumulation, `O(n)` structural tree/cycle canonicalization and minimal wreath generator extraction, unbounded incremental Schreier-Sims targeted walks, and automorphism-only search handles larger and high-symmetry graphs with `0 B` warmed allocations in `canonicalize!`.

## Reproducing

The reproducible multi-solver harness lives in `benchmarks/solver_suite/`, with its own project environment. `build_solvers.sh` downloads and compiles pinned native builds of nauty 2.8.9 (`densenauty`, `sparsenauty`, `Traces`), `bliss 0.77`, `dejavu 2.1`, and `sassy` (`sassy+Traces`, `sassy+nauty`, `sassy+bliss`); `run_suite.jl` benchmarks every solver across the `core`, `frontier`, `mz_aug`, `edge_colored`, or external DIMACS corpora with exact `log10(|Aut|)` and `0 B` warmed allocation checks; and `report.jl` formats Markdown summary tables and Dolan-More performance profiles:

```bash
benchmarks/solver_suite/build_solvers.sh
julia --project=benchmarks/solver_suite benchmarks/solver_suite/run_suite.jl \
    --suite=core --task=both --solvers=all --verify --output=results_core.json
julia --project=benchmarks/solver_suite benchmarks/solver_suite/report.jl \
    results_core.json --out=report_core.md
```

On heterogeneous clusters, override the target ISA with `ARCH_FLAGS="-march=haswell"` (or the appropriate microarchitecture flag) when invoking `build_solvers.sh`.
