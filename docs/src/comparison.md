# Comparison with nauty, Traces, bliss, dejavu, and sassy

If you need canonical forms or automorphism groups, the usual choice is one of the C/C++ solvers: nauty and Traces [McKay2014](@cite), bliss [Junttila2007](@cite), dejavu [Anders2021](@cite), or sassy [Anders2023](@cite). GraphCombinations.jl does the same in pure Julia, without dependencies, and compiles with `--trim=safe`. Here is how much speed that costs or gains you.

![Speedup of GraphCombinations.jl over eight C/C++ solvers on every graph](assets/comparison.svg)

We ran all solvers on 222 graphs from the [library of the nauty and Traces authors](https://pallini.di.uniroma1.it/Graphs.html), which is full of graphs made to be difficult, and on 144 small random graphs with 5 to 64 vertices. These are the average speedups, where a number above 1 means that we are faster:

| | Labeling, library | Labeling, small | Automorphisms, library | Automorphisms, small |
|---|---:|---:|---:|---:|
| nauty (dense) | 4.8 | 0.82 | 5.0 | 0.99 |
| nauty (sparse) | 3.1 | 0.73 | 2.8 | 0.95 |
| Traces | 0.69 | 2.0 | 0.69 | 2.8 |
| bliss | 3.8 | 2.6 | 2.2 | 2.0 |
| dejavu | | | 0.72 | 2.9 |
| sassy + Traces | | | 0.91 | 2.4 |
| sassy + nauty | | | 2.9 | 2.6 |
| sassy + bliss | | | 2.0 | 2.6 |

## Which one should you use?

For small graphs it hardly matters. Labeling one takes a few microseconds, and nauty is a bit faster than we are, mostly on dense and colored graphs. On trees we win.

For larger graphs we are usually well ahead of nauty and bliss, and close to Traces. We do best on graphs with a lot of symmetry, such as complete graphs and Steiner triple systems.

If your graphs are really hard, use Traces, or dejavu if you only need the automorphisms. On Miyazaki and Cai-Fürer-Immerman graphs Traces is often more than 10 times faster than we are, and once even 7000 times. We also gave every solver 10 seconds per graph, and could not label 29 of the 222 library graphs in that time. Traces could label 11 of those.

Edge colors work out of the box here, while the other solvers need you to encode them in a larger graph. That is convenient, but not faster: nauty takes about half our time on the encoded graph.

## How we measured

All solvers get the same graph, in the same three vertex orderings, right after each other on the same machine. For canonical labeling everybody has to build the canonical graph, and dejavu and sassy only take part in finding automorphisms because that is all they do. Graphs that one of the two solvers does not finish are not in the average. All solvers found the same number of automorphisms on every graph.

You can rerun everything with the scripts in [`benchmarks/solver_suite`](https://github.com/oameye/GraphCombinations.jl/tree/main/benchmarks/solver_suite). Its README has the solver versions and settings, and the raw results are there too.
