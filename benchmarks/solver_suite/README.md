# Multi-Solver Benchmark Suite

Reproducible benchmark harness comparing `GraphCombinations.jl` (`canonicalize!` and
`automorphism_group!`, both `0 B` warmed) against pinned native C/C++ builds of reference graph
canonicalization and automorphism solvers:

| Solver key | Library / version | Tasks | Graph types |
|---|---|---|---|
| `gc` | `GraphCombinations.jl` (local checkout) | `canon`, `aut` | Undirected, directed |
| `densenauty` | `nauty 2.9.3` (`densenauty`) | `canon`, `aut` | Undirected, directed (`n <= 1024`) |
| `sparsenauty` | `nauty 2.9.3` (`sparsenauty`) | `canon`, `aut` | Undirected, directed |
| `traces` | `nauty 2.9.3` (`Traces`) | `canon`, `aut` | Undirected |
| `bliss` | `bliss 0.77` (`bliss::Graph` / `Digraph`) | `canon`, `aut` | Undirected, directed |
| `dejavu` | `dejavu 2.1` (`dejavu::solver`) | `aut` | Undirected |
| `sassy_traces` | `sassy` + `Traces` | `aut` | Undirected |
| `sassy_nauty` | `sassy` + `sparsenauty` | `aut` | Undirected |
| `sassy_bliss` | `sassy` + `bliss 0.77` | `aut` | Undirected |

## 1. Environment Setup

From the repository root, instantiate the benchmark environment and link the local
`GraphCombinations.jl` checkout:

```bash
julia --project=benchmarks/solver_suite -e '
    using Pkg
    Pkg.develop(path=".")
    Pkg.instantiate()
'
```

If running from inside `benchmarks/solver_suite/`:

```bash
julia --project=. -e '
    using Pkg
    Pkg.develop(path="../..")
    Pkg.instantiate()
'
```

## 2. Build Pinned Native Solvers

Compile all reference solvers natively from source (`-O3 -march=native -fPIC -shared`,
customizable via `ARCH_FLAGS` for heterogeneous cluster nodes) with pinned commits/tarballs:

```bash
benchmarks/solver_suite/build_solvers.sh
# Or target a common cluster ISA explicitly:
ARCH_FLAGS="-march=haswell" benchmarks/solver_suite/build_solvers.sh
```

This builds four shared libraries into `benchmarks/solver_suite/native_libs/` (or a custom
directory passed as the first argument, selected at runtime via `SOLVER_LIB_DIR` or
`--lib-dir=...`):

- `libnauty_shared.so`: `nauty 2.9.3` with `-DWORDSIZE=64 -DMAXN=0 -mpopcnt` and `c_wrappers/nauty_wrapper.c`
- `libbliss_wrap.so`: `bliss 0.77` (`95f4e55d`) with `c_wrappers/bliss_wrapper.cpp`
- `libdejavu_wrap.so`: `dejavu 2.1` (`89365be6`, `-std=c++17`) with `c_wrappers/dejavu_wrapper.cpp`
- `libsassy_wrap.so`: `sassy` (`c5f18a37`, `-std=c++17`) with `c_wrappers/sassy_wrapper.cpp`

Any solver whose shared library has not been built is skipped gracefully with a warning.

## 3. The Comparison Page

`compare.jl` produces all numbers of the
[comparison page](https://oameye.github.io/GraphCombinations.jl/stable/comparison/). Every graph is
one A/B test: all solvers run on it one after the other in the same process, on the same three
vertex orderings. Only ratios between solvers are used, so different graphs can run in parallel and
on different machines. A solver that needs more than 10 seconds for one ordering is stopped.

```bash
SUITE=benchmarks/solver_suite

# Quick check on 150 small graphs, about a minute
julia --project=$SUITE $SUITE/compare.jl --output=results.json

# Everything, with 222 graphs from the nauty and Traces library
$SUITE/fetch_library.sh library
julia --project=$SUITE $SUITE/compare.jl --library=library --output=results.json
```

To run in parallel, start `N` of these processes on processors of the same type and merge them. On
an SGE cluster that is a job array with `-t 1-48`:

```bash
julia --project=$SUITE $SUITE/compare.jl --library=library \
    --shard=$SGE_TASK_ID/$SGE_TASK_LAST --output=shard_$SGE_TASK_ID.json
julia --project=$SUITE $SUITE/compare.jl --merge --output=results.json shard_*.json
```

`report.jl` writes the tables and `figure.jl` draws the figure. The latter needs CairoMakie and JSON
in the active environment. The results behind the published page are in `results.json.gz`.

```bash
julia --project=$SUITE $SUITE/report.jl results.json
julia $SUITE/figure.jl results.json comparison.svg
```

### What is measured

- **Library graphs:** up to six graphs from every family, evenly spread in size, with at most 50000
  vertices and a million edges. The selection does not depend on timings.
- **Small graphs:** 144 random graphs with 5 to 64 vertices: sparse, dense, vertex-colored, directed,
  trees, 3-regular, and molecule-like. Six more graphs have three edge colors, which the other
  solvers get in the layered encoding of the nauty user guide.
- **Timing:** only the solver call, without reading and converting the graph. The minimum over
  repeated calls, or a single call if it takes more than half a second.
- **Workspaces:** `gc` reuses its workspace between calls, and nauty and Traces reuse their buffers.
  bliss, dejavu, and sassy set up their data in every call.
- **Settings:** library defaults, except that nauty uses its Schreier-Sims option, which its authors
  advise for difficult graphs.
- **Published run:** Intel Xeon E5-2680 v3 nodes, Julia 1.13.5, solvers compiled with
  `-O3 -march=haswell`, about 20 minutes on 20 cores.

## 4. Development Suites

### Core suite (65 graphs, `n = 10..10000`)

```bash
julia --project=benchmarks/solver_suite benchmarks/solver_suite/run_suite.jl \
    --suite=core \
    --task=canon \
    --solvers=all \
    --verify \
    --output=results_core.json
```

### Extreme frontier suite (44 graphs, `n = 70..50000`)

```bash
julia --project=benchmarks/solver_suite benchmarks/solver_suite/run_suite.jl \
    --suite=frontier \
    --task=both \
    --solvers=all \
    --verify \
    --output=results_frontier.json
```

### External DIMACS / bliss-format corpora

Supports standard DIMACS / bliss files (`p edge <n> <m>`, `n <v> <color>`, `e <u> <v>`,
plain or `.gz`), including the McKay-Piperno, Neuen-Schweitzer (`cfi-rigid-*`), and
Anders-Schweitzer (`sat`/`mip`) benchmark corpora:

```bash
julia --project=benchmarks/solver_suite benchmarks/solver_suite/run_suite.jl \
    --suite=dimacs \
    --dimacs-dir=/path/to/dimacs/corpus \
    --task=aut \
    --solvers=all \
    --relabelings=3 \
    --verify \
    --output=results_dimacs.json
```

### Key CLI flags

- `--suite=core|frontier|everyday|mz_aug|edge_colored|dimacs`: benchmark corpus to run (default: `core`)
- `--dimacs-dir=PATH`: root directory for `--suite=dimacs`
- `--directed`: treat DIMACS inputs as directed graphs
- `--task=canon|aut|both`: canonical labeling, automorphism group, or both (default: `canon`)
- `--solvers=all|gc,densenauty,...`: comma-separated solver list (default: `all`)
- `--relabelings=K`: number of vertex labelings per graph (`1` = input labeling only; `K > 1` adds `K - 1` deterministic random relabelings)
- `--seed=N`: RNG seed for random relabelings (default: `20260101`)
- `--filter=REGEX`: restrict to graphs whose name matches `REGEX`
- `--max-graphs=N`: cap the number of graphs processed (useful for smoke tests)
- `--timing-secs=T`: adaptive timing budget per graph/solver (default: `0.25`)
- `--timeout-secs=T`: single-call threshold above which repeated trials are skipped (default: `2.0`)
- `--lib-dir=PATH`: directory containing compiled `lib*.so` shared libraries
- `--verify`: enforce `0` `log10(|Aut|)` mismatches across all solvers, `0 B` warmed allocations in `canonicalize!` and `automorphism_group!`, and canonical form invariance across relabelings (exits non-zero on failure)
- `--output=FILE`: write full JSON results with CPU, Julia, and git metadata

## 5. Generating Reports and Dolan-More Profiles

Generate Markdown comparison tables (overall geometric means, win counts, worst ratios,
PAR-2 scores, per-family geometric means, and Dolan-More performance profiles) from any
JSON output file:

```bash
julia --project=benchmarks/solver_suite benchmarks/solver_suite/report.jl \
    results_core.json \
    --profile-csv=profile_core.csv \
    --out=report_core.md
```

Pass `--task=canon` or `--task=aut` to filter a combined `--task=both` JSON file, and
`--par2-timeout-us=...` to customize the PAR-2 penalty threshold.
