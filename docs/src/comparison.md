# Comparison with nauty, Traces, bliss, dejavu, and sassy

nauty and Traces [McKay2014](@cite), bliss [Junttila2007](@cite), dejavu [Anders2021](@cite), and sassy [Anders2023](@cite) are the reference C/C++ solvers for canonical labeling and automorphism groups. This page compares both [`canonicalize!`](@ref) and [`automorphism_group!`](@ref) in GraphCombinations.jl against all eight native configurations (`densenauty`, `sparsenauty`, `Traces`, `bliss`, `dejavu`, `sassy+Traces`, `sassy+nauty`, and `sassy+bliss`) on the same colored graphs.

## Methodology

!!! note "Fairness contract"
    A comparison against C/C++ solvers is only as good as the binaries it runs. Every reference solver is compiled natively from source on the benchmark CPU, not from generic binaries.

    * **Native builds.** Pinned source builds of nauty 2.8.9 (`densenauty`, `sparsenauty`, `Traces`), `bliss 0.77`, `dejavu 2.1`, and `sassy` (`sassy+Traces`, `sassy+nauty`, `sassy+bliss`) are compiled with `gcc`/`g++ 15.3.0 -O3 -fPIC -shared -march=native` directly on the compute node.
    * **Every routine.** Each graph runs through all applicable native solvers with preallocated handles; C/C++ timings measure only the solver call inside `clock_gettime(CLOCK_MONOTONIC)` (excluding wrapper handle setup). The canonicalizer reference (`best canon`) is the fastest of `densenauty`, `sparsenauty`, `Traces`, and `bliss`; `best all 8` also includes the automorphism-only solvers (`dejavu` and the three `sassy` hybrids).
    * **Same task and verification.** Every run verifies exact `log10(|Aut|)` agreement across all solvers (`0` mismatches), exact canonical-form invariance across random vertex relabelings (`0` failures), and `0 B` warmed allocations in both [`canonicalize!`](@ref) and [`automorphism_group!`](@ref). On the `:aut` task, `densenauty`, `sparsenauty`, and `Traces` run with `getcanon = 0`.
    * **Same machine.** Times are minimums over repeated calls (with a `0.25-0.35 s` timing budget per graph/solver), measured single-threaded on exclusive Intel Xeon E5-2680 v3 (Haswell, `2.50-3.30 GHz`) nodes using Julia `1.13.5`.

Further caveats:

* `dejavu` and the three `sassy` frontends compute automorphism groups without producing a canonical labeling; they are included alongside the four canonicalizers on both tasks as modern symmetry-solver references.
* `Traces`, `dejavu`, and `sassy` support undirected graphs only; `densenauty` is skipped above `n = 1024` and `sparsenauty` above `n = 20000` (and on directed graphs with `n >= 1000`).
* On multi-edge-colored graphs, GraphCombinations.jl handles edge colors natively, whereas the C/C++ solvers receive standard McKay edge-subdivision encodings (1 subdivision vertex per undirected edge; 2 symmetric-arc vertices per directed edge so `nauty`'s out-degree refinement separates both endpoints).
* Ratios shift between CPU microarchitectures, so read them as indicators rather than universal constants.

## Core suite (65 graphs x 3 relabelings = 195 runs, `n = 10..10000`)

Across the 65-graph core suite (each tested under 3 independent vertex relabelings for `195` total runs) spanning small symmetric graphs (`<= 64` vertices), medium structured graphs (`65..128` vertices), large regular and algebraic graphs (`144..512` vertices), sparse cycles (`n = 31..10000`), binary trees (`n = 255..4095`), grids and tori (`15x15` to `50x50`), random sparse graphs (`n = 200..10000`), CFI graphs (up to `cfi-rigid-p20`), and Miyazaki graphs (up to `mz-30`):

### Canonical labeling (`canonicalize!`, `0 B` warmed allocations)

| Reference solver | Common runs | Geomean (`GC / ref`) | Speedup (`ref / GC`) | Wins (`GC < ref`) | Worst ratio | Ref PAR-2 (`2 s`) |
|---|---:|---:|---:|---:|---:|---:|
| `densenauty` (`n <= 1024`) | 171 | **0.13x** | 7.88x | 164 / 171 | 1.35x | 556.12 ms |
| `sparsenauty` | 192 | **0.32x** | 3.08x | 150 / 192 | 1.63x | 126.30 ms |
| `Traces` (undirected) | 180 | **0.43x** | 2.32x | 159 / 180 | 1.46x | 308.02 ms |
| `bliss` | 195 | **0.13x** | 7.57x | 195 / 195 | 0.77x | 7.31 ms |
| `dejavu` (undirected, Aut only) | 180 | **0.31x** | 3.22x | 174 / 180 | 1.13x | 308.19 ms |
| `sassy+Traces` (undirected, Aut only) | 180 | **0.20x** | 4.92x | 178 / 180 | 1.08x | 350.84 ms |
| `sassy+nauty` (undirected, Aut only) | 180 | **0.21x** | 4.68x | 178 / 180 | 1.08x | 352.44 ms |
| `sassy+bliss` (undirected, Aut only) | 180 | **0.12x** | 8.52x | 178 / 180 | 1.09x | 309.93 ms |
| Fastest canonicalizer (`best canon`) | 195 | **0.60x** | 1.68x | 139 / 195 | 1.63x | - |
| Fastest of all 8 solvers (`best all 8`) | 195 | **0.61x** | 1.63x | 136 / 195 | 1.63x | - |

On the Dolan-More performance profile across all 9 solvers, `canonicalize!` is the single fastest solver on **69.7%** of runs (`tau = 1.0`), within `1.2x` of the best on **90.3%**, within `1.5x` on **96.9%**, and within `2.0x` on **100.0%** (PAR-2 `208.2 us`, geometric-mean runtime `54.5 us`). On randomly relabeled Miyazaki instances (`mz-30#2/#3`), `canonicalize!` stays at `0.64-0.80 ms` (`0 B`), while `bliss` spikes to `129 ms`, `sassy+nauty` to `12.8 s`, and `sassy+Traces` to `27.5 s`.

### Automorphism group (`automorphism_group!`, `0 B` warmed allocations)

| Reference solver | Common runs | Geomean (`GC / ref`) | Speedup (`ref / GC`) | Wins (`GC < ref`) | Worst ratio | Ref PAR-2 (`2 s`) |
|---|---:|---:|---:|---:|---:|---:|
| `densenauty` (`getcanon = 0`) | 171 | **0.21x** | 4.79x | 149 / 171 | 1.92x | 503.09 ms |
| `sparsenauty` (`getcanon = 0`) | 192 | **0.54x** | 1.86x | 109 / 192 | 3.00x | 125.76 ms |
| `Traces` (`getcanon = 0`) | 180 | **0.63x** | 1.58x | 136 / 180 | 1.91x | 307.99 ms |
| `bliss` | 195 | **0.21x** | 4.67x | 186 / 195 | 1.13x | 2.76 ms |
| `dejavu` | 180 | **0.43x** | 2.31x | 154 / 180 | 1.70x | 308.19 ms |
| `sassy+Traces` | 180 | **0.28x** | 3.53x | 161 / 180 | 1.73x | 350.86 ms |
| `sassy+nauty` | 180 | **0.30x** | 3.37x | 163 / 180 | 1.73x | 352.42 ms |
| `sassy+bliss` | 180 | **0.16x** | 6.08x | 163 / 180 | 1.72x | 309.91 ms |
| Fastest canonicalizer (`best canon`) | 195 | **0.93x** | 1.07x | 93 / 195 | 3.00x | - |
| Fastest of all 8 solvers (`best all 8`) | 195 | **0.95x** | 1.05x | 90 / 195 | 3.00x | - |

`automorphism_group!` solves 195/195 runs with a `278.3 us` PAR-2 (`76.6 us` geomean) and `0 B` warmed allocations, outperforming every individual external solver as well as the per-graph virtual best (`best all 8`).

## Extreme frontier suite (44 graphs, `n = 70..50000`)

To stress dense graphs above 256 vertices (`paley-313/509/733`, `hadamard-84/128`, `rook-20/25`, `johnson-13/14/15-3`, `triangular-25`), 1-WL-blind strongly regular graphs (broken Latin squares `latin-brk-12/16`, cyclic Latin squares `latin-cyc-12/20`, Steiner triple systems `sts-21/27/33/39`, symplectic polar graphs `sp4-5/7`), large geometries (`pg2-13/17`, `ag2-11/13`, `hypercube-10`), twin-rich wreath products (`wreath-K8-C32`, `wreath-K4-C128`, `wreath-K16-C16`), high-symmetry SAT/CFI/Miyazaki families (`php-10/12/15`, `cfi-tor-*`, `cfi-rigid-p50`, `mz-50`, `mz-true-50`), and large sparse graphs (`bintree-16383`, `grid-100x100`, `torus-100x100`, `random-di-5000`, `random-sp-25000/50000`):

### Canonical labeling (`canonicalize!`, `0 B` warmed allocations)

| Reference solver | Common graphs | Geomean (`GC / ref`) | Speedup (`ref / GC`) | Wins (`GC < ref`) | Worst ratio | Ref PAR-2 (`2 s`) |
|---|---:|---:|---:|---:|---:|---:|
| `densenauty` (`n <= 1024`) | 37 | **0.07x** | 13.40x | 36 / 37 | 1.07x | 697.12 ms |
| `sparsenauty` (`n <= 20000`) | 41 | **0.19x** | 5.32x | 37 / 41 | 1.57x | 370.81 ms |
| `Traces` (undirected) | 43 | **0.31x** | 3.20x | 40 / 43 | 3.82x | 104.91 ms |
| `bliss` | 44 | **0.10x** | 10.36x | 44 / 44 | 0.75x | 30.25 ms |
| `dejavu` (undirected, Aut only) | 43 | **0.49x** | 2.05x | 37 / 43 | 1.61x | 93.10 ms |
| `sassy+Traces` (undirected, Aut only) | 43 | **0.27x** | 3.69x | 39 / 43 | 2.27x | 103.71 ms |
| `sassy+nauty` (undirected, Aut only) | 43 | **0.24x** | 4.24x | 41 / 43 | 1.85x | 98.57 ms |
| `sassy+bliss` (undirected, Aut only) | 43 | **0.11x** | 9.29x | 43 / 43 | 0.98x | 103.64 ms |
| Fastest canonicalizer (`best canon`) | 44 | **0.48x** | 2.07x | 39 / 44 | 3.82x | - |
| Fastest of all 8 solvers (`best all 8`) | 44 | **0.68x** | 1.46x | 33 / 44 | 3.82x | - |

On the Dolan-More profile, `canonicalize!` is the fastest solver overall on **75.0%** of frontier graphs (`tau = 1.0`, next closest: `dejavu` at `13.6%`), within `1.2x` on **86.4%**, and within `2.0x` on **95.5%**, with a PAR-2 of **1.41 ms** (vs `30.25-697.12 ms` for the reference solvers).

### Automorphism group (`automorphism_group!`, `0 B` warmed allocations)

| Reference solver | Common graphs | Geomean (`GC / ref`) | Speedup (`ref / GC`) | Wins (`GC < ref`) | Worst ratio | Ref PAR-2 (`2 s`) |
|---|---:|---:|---:|---:|---:|---:|
| `densenauty` (`getcanon = 0`) | 37 | **0.10x** | 10.02x | 34 / 37 | 1.36x | 652.52 ms |
| `sparsenauty` (`getcanon = 0`) | 41 | **0.24x** | 4.19x | 37 / 41 | 1.59x | 368.95 ms |
| `Traces` (`getcanon = 0`) | 43 | **0.35x** | 2.89x | 36 / 43 | 1.76x | 109.85 ms |
| `bliss` | 44 | **0.12x** | 8.21x | 44 / 44 | 0.94x | 28.44 ms |
| `dejavu` | 43 | **0.52x** | 1.91x | 33 / 43 | 1.78x | 93.04 ms |
| `sassy+Traces` | 43 | **0.28x** | 3.52x | 41 / 43 | 1.61x | 108.93 ms |
| `sassy+nauty` | 43 | **0.25x** | 3.95x | 41 / 43 | 1.61x | 98.54 ms |
| `sassy+bliss` | 43 | **0.12x** | 8.60x | 41 / 43 | 1.60x | 103.55 ms |
| Fastest canonicalizer (`best canon`) | 44 | **0.57x** | 1.74x | 33 / 44 | 1.76x | - |
| Fastest of all 8 solvers (`best all 8`) | 44 | **0.74x** | 1.34x | 28 / 44 | 1.78x | - |

On the Dolan-More profile, `automorphism_group!` is fastest overall on **63.6%** of frontier graphs (`tau = 1.0`), within `1.2x` on **84.1%**, within `1.5x` on **90.9%**, and within `2.0x` on **100.0%** (PAR-2 **1.61 ms**).

Per-family frontier geometric means (below `1.0x` means GraphCombinations is faster):

| Graph family | Count | `canonicalize!` geomean | `canon / best all 8` | `aut / dejavu` | `aut / best all 8` |
|---|---:|---:|---:|---:|---:|
| Dense Paley (`paley-313/509/733`) | 3 | 915.7 us | 0.99x | 1.09x | 1.35x |
| Rook (`rook-20/25`) | 2 | 1.82 ms | 1.22x | 1.26x | 1.26x |
| Johnson & triangular (`johnson-13..15-3`, `triangular-25`) | 4 | 830.2 us | 0.82x | 0.76x | 0.80x |
| Hadamard (`hadamard-84/128`) | 2 | 1.69 ms | 0.79x | 0.66x | 0.83x |
| 1-WL-blind SRGs (`latin-*`, `sts-*`, `sp4-*`) | 10 | 560.1 us | 0.84x | 0.25x | 0.60x |
| Projective & affine planes (`pg2-13/17`, `ag2-11/13`) | 4 | 198.1 us | 0.60x | 0.47x | 0.75x |
| Hypercube (`Q_10`) | 1 | 1.72 ms | 0.98x | 0.66x | 0.86x |
| Wreath products (`wreath-K8-C32`, `K4-C128`, `K16-C16`) | 3 | 48.2 us | 0.08x | 0.09x | 0.09x |
| Pigeonhole SAT (`php-10/12/15`) | 3 | 792.9 us | 1.14x | 1.30x | 1.30x |
| Toroidal & rigid CFI (`cfi-tor-*`, `cfi-rigid-p50`) | 4 | 214.6 us | 0.58x | 0.57x | 0.79x |
| Miyazaki (`mz-50`, `mz-true-50`) | 2 | 989.0 us | 0.77x | 0.91x | 0.91x |
| Binary tree (`bintree-16383`) | 1 | 846.5 us | 0.28x | 0.62x | 0.83x |
| Large grids (`grid-100x100`, `torus-100x100`) | 2 | 3.09 ms | 0.82x | 0.71x | 1.15x |
| Large random (`random-di-5000`, `random-sp-25k/50k`) | 3 | 3.90 ms | 0.90x | 1.62x | 1.41x |

## Augmented Miyazaki (`mz_aug`) and Multi-Edge-Color (`edge_colored`) suites

Two targeted suites evaluate dynamic component recursion (on `mz-aug-20/30/50`, `n = 400..1000`) and native multi-edge-color canonicalization (on 6 dense, sparse, symmetric, and directed 3-edge-color graphs across 3 relabelings = `18` runs):

| Suite & task | Runs | `gc` geomean | `GC / sparsenauty` | `GC / Traces` | `GC / bliss` | `GC / dejavu` | `GC / sassy+Traces` | `GC / best canon` | `GC / best all 8` | `tau = 1` wins |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `mz_aug` (`canon`) | 3 | 565.3 us | **0.29x** | **0.67x** | **0.17x** | **0.65x** | **0.70x** | **0.67x** | **0.75x** | 3 / 3 (100%) |
| `mz_aug` (`aut`) | 3 | 629.8 us | **0.61x** | **0.72x** | **0.19x** | **0.73x** | **0.78x** | **0.73x** | **0.84x** | 2 / 3 (67%) |
| `edge_colored` (`canon`) | 18 | 17.1 us | **0.38x** | **0.34x** | **0.21x** | **0.40x** | **0.41x** | **0.39x** | **0.49x** | 18 / 18 (100%) |
| `edge_colored` (`aut`) | 18 | 18.1 us | **0.43x** | **0.37x** | **0.23x** | **0.42x** | **0.43x** | **0.44x** | **0.54x** | 18 / 18 (100%) |

On `edge_colored`, native edge-color support inside the packed bitset and sparse queue kernels avoids vertex subdivision completely, winning `18/18` runs against every single reference solver on both `:canon` (`2.55x` geomean faster than `best canon`, `2.06x` faster than `best all 8`, `38.9x` faster than `densenauty`) and `:aut` (`2.28x` faster than `best canon`, `1.84x` faster than `best all 8`).

## Kernel summary

GraphCombinations.jl combines canonical-safe sparse preprocessing (iterative 2-core degree-1 tree appendage peeling, root 1-WL singleton-cell stripping, exact `O(n + m)` true/false twin module quotienting, and `O(n)` structural tree/cycle canonicalization with minimal wreath generator extraction), unified parametric `Packed64`/`128`/`256`/`512` bitset kernels with direct CSR loading, native multi-edge colors, Traces-style step-by-step mid-refinement trace aborts, and shallow-BFS SRG lookahead, and a compact 2-queue sparse refinement solver with dynamic component recursion, unbounded incremental Schreier-Sims targeted walks, birthday-paradox walk leaf hashing, blueprint replay, and automorphism-only search (`0 B` warmed allocations in both `canonicalize!` and `automorphism_group!`).

## Reproducing

The reproducible 8-solver harness lives in `benchmarks/solver_suite/`, with its own project environment. `build_solvers.sh` downloads and compiles pinned native builds of nauty 2.8.9 (`densenauty`, `sparsenauty`, `Traces`), `bliss 0.77`, `dejavu 2.1`, and `sassy` (`sassy+Traces`, `sassy+nauty`, `sassy+bliss`); `run_suite.jl` benchmarks every solver across the `core`, `frontier`, `mz_aug`, `edge_colored`, or external DIMACS corpora with exact `log10(|Aut|)`, canonical-invariance, and `0 B` warmed allocation checks; and `report.jl` formats Markdown summary tables and Dolan-More performance profiles:

```bash
benchmarks/solver_suite/build_solvers.sh
julia --project=benchmarks/solver_suite benchmarks/solver_suite/run_suite.jl \
    --suite=core --task=both --solvers=all --relabelings=3 --verify --output=results_core.json
julia --project=benchmarks/solver_suite benchmarks/solver_suite/report.jl \
    results_core.json --out=report_core.md
```

On heterogeneous clusters, override the target ISA with `ARCH_FLAGS="-march=haswell"` (or the appropriate microarchitecture flag) when invoking `build_solvers.sh`.
