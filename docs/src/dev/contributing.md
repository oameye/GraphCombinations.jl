```@meta
CurrentModule = GraphCombinations
```

# Contributing

```@contents
Pages = ["contributing.md"]
Depth = 2:3
```

## Workflow

Common tasks are targets of the `Makefile`:

| Command | Effect |
| :-- | :-- |
| `make setup` | install JuliaFormatter, Changelog, and LiveServer |
| `make test` | run the test suite |
| `make quality` | run all CI quality gates in `test/quality/` (or `make quality/<gate>`) |
| `make format` | format all Julia files with JuliaFormatter |
| `make changelog` | format `Changelog.md` with `Changelog.jl` |
| `make trim` | compile the public calls in `test/trim/public_calls.jl` with `--trim=safe` |
| `make cabi` | build `libgraphcombinations.so` with `--trim=safe` and run `cabi/test/smoke.c` |
| `make lean` | build and audit the Lean 4 formal verification suite in `verification/lean/` |
| `make docs` | build the documentation |
| `make servedocs` | serve the documentation locally with live reload |
| `make benchmark` | run benchmarks and compare against the previous saved run |

Setting `DOCS_DRAFT=true` builds the documentation without running its code, for a fast preview.

## Tests

The tests have their own environment in `test/Project.toml`, which `Pkg.test()` uses. They check semantics only: canonical forms are invariant under relabeling, group orders match closed forms, and generated weights match brute-force enumeration on small problems. No test times code or compares against nauty, since both depend on the machine. Tests that exercise internal kernels import them in `test/internal_names.jl`.

Beyond the semantic tests, a pull request passes quality gates under `test/quality/` (run via `make quality` or `make quality/<gate>`):

- **Type stability, inference & allocations (`allocations`, `concrete_types`, `inference`, `invalidations`):** verifies `0 B` warmed allocation contracts, concrete struct fields (`CheckConcreteStructs`), type inference across public methods, and method-invalidation hygiene.
- **Package & API hygiene (`aqua`, `explicit_imports`, `hygiene`, `jet`):** runs `Aqua`, `ExplicitImports`, source/extension boundary checks, and `JET` static analysis (plus `StrictMode` in the test suite).
- **Doctests:** examples in docstrings run as part of `make docs`.

## Code style

The code follows the Blue style, enforced by JuliaFormatter in continuous integration; run `make format` before committing. Struct fields have concrete types, imports are explicit, internal names avoid leading underscores, and `Union{Nothing, T}` is avoided in favor of dispatch or concrete policies.

The public API takes primary data as positional arguments, expresses discrete modes as enums such as [`Connectivity`](@ref) and [`PairFlip`](@ref), and lets users customize behavior by subtyping, as with [`AbstractTransport`](@ref). Optional settings such as structural constraints (`min_edge_connectivity`, `bridge_free`, `min_girth`, `allow_loops`, `max_multiplicity`, or a positional [`GraphConstraints`](@ref)), parallel execution (`threads`, `shard`), embedding options (`induced`, `labeled`, `mandatory`, `forbidden`, `vertex_relation`, `edge_relation`), and BSGS options (`known_order`, `signs`) are passed explicitly rather than via symbol flags.

Docstrings carry the API specification: 4-space indented signatures, a single concise opening sentence (under 200 characters), concise semantics and invariants, runnable `jldoctest` `# Examples` for user-facing APIs, and a closing inline ``See also [`...`](@ref).`` line. The manual pages embed them after connective prose and worked `@example` blocks without duplicating docstring content.

## Performance changes

A change made for speed is accepted on an interleaved comparison: both builds run alternately (`new old new old ...`) on one idle cluster node, and the decision is made pair by pair, with untouched cases as controls. Timings on a laptop, or from runs on different nodes, mislead too often to decide on. The benchmark suite in `benchmarks/` runs on pull requests and on every push to `main`, and `benchmarks/solver_suite/` holds the [comparison with native solvers](@ref "Comparison with nauty, Traces, bliss, dejavu, and sassy").

## Release notes

Every user-facing change gets an entry in `Changelog.md` under `## [Unreleased]`: what changed and where it matters, not how. Run `make changelog` to format links and headings.
