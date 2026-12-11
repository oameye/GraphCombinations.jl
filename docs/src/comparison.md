# Comparison with nauty

nauty and Traces [McKay2014](@cite) are the reference programs for canonical labeling, and they set the bar for any new implementation. This page compares the canonicalization kernels of GraphCombinations.jl with them on one task: computing a canonical labeling and the automorphism group order of the same colored graph.

## Methodology

!!! note "Fairness contract"
    A comparison against nauty is only as good as the nauty it runs. We therefore compare against nauty as its authors ship it, not only against the generic binary that Julia packages load.

    * **Native builds.** nauty 2.8.9 is compiled natively, with `-O3 -mpopcnt -march=native`. The `nauty_jll` binary used by NautyGraphs.jl is a generic build without the `popcnt` instruction, and it is reported separately where it appears.
    * **Every nauty routine.** Each graph runs through dense nauty (in digraph and, for undirected graphs, undirected mode), sparse nauty and Traces, with preallocated buffers. The reference time is the fastest of them.
    * **Same task.** Every routine computes a canonical labeling of the same graph with the same vertex coloring, and the harness checks that its automorphism group order equals the one GraphCombinations reports.
    * **Same machine.** Times are minimum times of repeated calls, taken one after the other on one machine.

Further caveats:

* The numbers below come from the corpus of hard graphs in `test/hard_corpus_fixtures.jl` and from the graphs of KeldyshContraction.jl, all simple graphs. The corpus is chosen to stress the search, not to represent typical inputs.
* Each row was measured on one machine, but not all rows on the same machine. Ratios shift between machines, so read them as indicators, not as exact factors.

## Results

Time of the fastest GraphCombinations route divided by the time of the fastest native nauty routine; below 1 means GraphCombinations is faster.

| graphs | GraphCombinations / nauty |
|---|---|
| complete graph on 9 vertices, empty graph on 9 vertices, ``K_{6,6}``, four directed 7-cycles | 0.36 to 0.83 |
| rook graph 4×4, triangular graph ``T_6``, Shrikhande graph, hypercube ``Q_5`` | 0.99 to 1.06 |
| Paley graph on 13 vertices, an asymmetric graph on 24 vertices, Petersen graph, 31-cycle | 1.14 to 1.9 |
| graphs of KeldyshContraction.jl, median | 0.03 |
| cycles on 80 and 100 vertices, hypercube ``Q_7``, rook graph 9×9, Paley graph on 73 vertices | 1.8 to 2.9 |

On the small graphs that diagram engines produce, GraphCombinations is faster by more than an order of magnitude. On hard vertex-transitive graphs the two are close, with nauty ahead on the Paley, asymmetric, Petersen and cycle graphs. Above 64 vertices sparse nauty and Traces remain faster.

## Reproducing

The harness lives in `benchmarks/nauty`, with its own environment. `build_native_nauty.sh` downloads and builds nauty natively; with `NAUTY_LIB` set to the library it prints, `nauty_comparison.jl` times every GraphCombinations route and every nauty routine on the hard corpus and checks the group orders:

```bash
benchmarks/nauty/build_native_nauty.sh /tmp/nauty
export NAUTY_LIB=/tmp/nauty/libnautyTL.so
julia --project=benchmarks/nauty benchmarks/nauty/nauty_comparison.jl
```
