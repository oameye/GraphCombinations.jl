# GraphCombinations.jl interface and API redesign

Status: draft 7. Three review rounds (ecosystem, downstream, semantics; then a cold read),
maintainer decisions (section 8), a pass removing every keyword and symbol option, and a final
review of that pass. Target: the next
breaking release (v0.6.0), so that downstream code migrates once.

## 1. Why

GraphCombinations (GC) exports 60 names in four subsystems, each with its own types and verbs:

| subsystem | exported names | what it does |
|---|---|---|
| scalar generation | `allgraphs`, `combinatoric_factor`, `total_degree`, `canonical_form`, `GCGraph`, `build_graph` | all multigraphs with a degree histogram, with symmetry factors |
| degree-sequence generation | `DegreeSequenceProblem`, `TypedMultigraphProblem`, `generate_multigraphs`, 4 accessors | the same for explicit vertices, colors and admissible vertex pairs |
| directed canonicalization | 3 graph types, 2 input buffers, 3 output buffers, 5 workspaces, 2 result types, 1 witness type, 6 `canonicalize_*` functions, 2 loaders, 5 accessors | canonical labeling of directed multigraphs with vertex colors and edge relations |
| colored-port generation | 8 types, 3 `generate_*` functions, 5 accessors, 2 extension points | weighted orderly generation of directed half-edge matchings |

Three problems follow.

- **The user picks the algorithm, and with it the canonical form.** `canonicalize_directed`,
  `canonicalize_directed!`, `canonicalize_directed_simple!` and
  `canonicalize_directed_components!` each define their own canonical image for the same graph;
  the relation kernels and `canonical_form` define two more. `canonicalize_directed` is also
  exponential on graphs with many twins.
- **One concept has several names, and one name several concepts.** Three graph representations
  describe the same directed multigraph. Two witnesses (`VertexRelabeling`, `PortRelabeling`)
  have different accessors, and `canonical_relabeling` means different things on directed graphs
  and on port states. "Buffer" names both input and output storage.
- **Nothing speaks the language of the Julia graph ecosystem.** A Graphs.jl user cannot hand GC
  a graph. Generators return `Vector{Pair{Int,Int}}` edge lists. The Graphs.jl adapter counts
  multi-edges in `edges` and `ne` but not in `has_edge` or `neighbors`.

Downstream evidence: KeldyshContraction (KC) replaced Nauty with GC in
oameye/KeldyshContraction.jl#436. It had to deduplicate edges, hold a workspace and an output
buffer separately, invert ranks by hand, encode edge colors by subdividing edges, and cache a
workspace per task because building `DirectedSimpleCanonicalizationWorkspace` costs about 8 µs
against 0.2 µs for the search. Its colored-port backend (draft) keeps one workspace per graph
size behind three `@static` branches.

The review also found a bug the redesign must fix: the port generator's relabeling group does
not preserve port counts, so a returned representative can violate the input (#242, section 5.3).

## 2. Principles

How a graph package should be used, drawn from nauty and Traces, bliss, Sage, igraph, networkx,
NautyGraphs.jl and Graphs.jl. Where GC goes further than they do, it says so.

1. **Ask for the task, not the algorithm.** Users ask for a canonical labeling, an isomorphism or
   the automorphism group. Kernel choice is internal and depends only on isomorphism invariants of
   the input, so it never changes the meaning of the answer.
2. **Graphs are values.** Immutable, normalized at construction, with `==` and `hash` by value,
   so that canonical forms can be dictionary keys. Mutation goes through a builder.
3. **One way to say each thing.** One graph type, one result type per task, one verb per task.
   The allocation-free form of a verb is the same name with `!` and a workspace.
   **No keyword arguments and no symbol options.** Data are positional; a choice between
   behaviors is an enum value, and a user-supplied behavior is a subtype with methods. Vertex
   colors carry everything that distinguishes vertices, so fixed vertices, per-vertex
   restrictions and external legs need no options of their own.
4. **Coexist with the ecosystem.** GC exports no name that Graphs.jl, NautyGraphs.jl,
   AbstractAlgebra.jl or Oscar.jl exports (section 6.1, checked against each package's exports
   before release), so loading them together causes no ambiguity. Graphs.jl stays a weak
   dependency, and the extension converts both ways.
5. **One permutation convention, everywhere.** `canonical_permutation(c)[i]` is the original
   vertex at canonical position `i` (nauty's `lab`, NautyGraphs.jl's `canonical_permutation`).
   `canonical_rank(c, v)` is the canonical position of original vertex `v` (its inverse). Every
   witness in GC, including those passed to generation callbacks, exposes both under these names.
6. **Colors are part of the graph.** Vertex colors and edge colors are `Int` graph data (any
   value, including zero and negative).
   Isomorphisms preserve them exactly; GC does not quotient over renaming colors. Canonical
   positions are grouped by increasing vertex color.
7. **Exact counts.** Group orders and generation weights are exact integers. nauty and Traces
   report group sizes in floating point; GC does not. Overflow of a fixed-width type is an
   `OverflowError`, never a wrap.
8. **Deterministic results.** Generators return their results in a documented order, identical
   across runs and thread counts.
9. **Cheap one-shot calls, allocation-free repeated calls.** A workspace is cheap to create (it
   allocates a kernel's storage only when that kernel first runs) and grows on demand.
10. **Canonical forms are versioned.** `GraphCombinations.CANONICAL_FORM_VERSION::Int` identifies
    the convention of `canonical_form`, including component ordering and the edge-color encoding.
    Any change to kernel selection, refinement order, target-cell choice or leaf order bumps it,
    is a breaking release, and is listed in the release notes.
11. **Predictable errors.** Invalid input raises `ArgumentError` with the offending value;
    exceeding a fixed-width range raises `OverflowError`. Storage grows instead of raising
    `DimensionMismatch`.

## 3. Graph types

### 3.1 `ColoredGraph` and `ColoredDiGraph`

One immutable parametric type with two exported aliases, in the pattern of `SimpleGraph` and
`SimpleDiGraph`:

```julia
struct ColoredMultigraph{Directed} ... end
const ColoredGraph = ColoredMultigraph{false}
const ColoredDiGraph = ColoredMultigraph{true}

ColoredMultigraph{D}(colors::AbstractVector{<:Integer}, edges)   # n = length(colors)
ColoredMultigraph{D}(n::Integer, edges)                           # all vertices color 1
ColoredMultigraph{D}(A::AbstractMatrix{<:Integer}[, colors])      # entries are multiplicities
ColoredMultigraph{D}(b::GraphBuilder)                             # snapshot of a builder
ColoredGraph(p::Union{DegreeHistogram,DegreeSequence}, edges)        # colors as in 5.1
ColoredDiGraph(p::PortMatching, edges::AbstractVector{ColoredPortEdge})
```

`ColoredGraph` and `ColoredDiGraph` are concrete types, so `Dict{ColoredDiGraph,V}` is
efficient.

It replaces `GCGraph`, the `GraphRep` edge lists, `DirectedGCGraph`, `DirectedSparseGCGraph`
and `DirectedRelationGraph`.

- `edges` holds `Pair{Int,Int}`, `Tuple{Int,Int}`, or `Tuple{Int,Int,Int}` whose third entry is
  the edge color (default 1). A vertex pair may carry several colors, each with its own
  multiplicity, unlike edge labels in nauty or Sage.
- A repeated `(u, v, color)` is a multiplicity. Callers who want it once pass `unique(edges)`.
- Loops are allowed. In `ColoredGraph`, a loop adds 2 to the degree of its vertex and 1 to
  `num_edges` and to `edge_multiplicity(g, v, v)`; `(u, v, c)` and `(v, u, c)` are the same edge. In
  `ColoredDiGraph`, a loop adds 1 to the in-degree and 1 to the out-degree.
- For the matrix constructor, `A` must be symmetric for `ColoredGraph`, and `A[v, v]` is the
  number of loops at `v`, not twice that.
- Storage is normalized compressed sparse rows. Dense and word-packed layouts are internal.
- `==` and `hash` compare the vertex count, the vertex colors and the edge multiset: labeled
  equality, not isomorphism.
- Vertices and colors are `Int`; inputs of other integer types are converted. Callers with
  structured colors rank them first.
- A graph may have 0 vertices.
- `isless` orders graphs by vertex count, then vertex colors, then the sorted `edge_entries`.

Accessors (GC names, none exported by Graphs.jl):

| accessor | meaning |
|---|---|
| `num_vertices(g)`, `num_edges(g)` | counts; edges with multiplicity |
| `vertex_colors(g)::AbstractVector{Int}`, `vertex_color(g, v)` | colors; the vector aliases internal storage and must not be mutated |
| `edge_entries(g)` | each distinct edge once, as `(; src, dst, color, multiplicity)`, sorted; `src <= dst` for `ColoredGraph` |
| `expanded_edges(g)` | `(src, dst, color)` tuples, each repeated by its multiplicity, for drawing multigraphs |
| `edge_multiplicity(g, u, v[, color])` | exact multiplicity (`multiplicity` is an Oscar export) |
| `relabel(g, p)` | the graph with vertex `p[i]` moved to position `i`, as `g[p]` in Graphs.jl |

`show` has a compact form (`ColoredDiGraph(5 vertices, 7 edges, 2 colors)`) and a
`text/plain` form that lists the edges.

### 3.2 `GraphBuilder` for hot loops

```julia
b = GraphBuilder{ColoredDiGraph}()       # storage grows and is kept
empty!(b)
v = push_vertex!(b, color)               # returns the new vertex; push_vertex!(b) uses color 1
set_vertex_color!(b, v, color)           # colors known only after all vertices are pushed
push!(b, u => v); push!(b, (u, v, color))
c = canonicalize!(ws, b)                 # reads b without mutating it
g = ColoredDiGraph(b)                    # snapshot as a value; canonical_form(b) returns one too
```

An edge naming a vertex not yet pushed raises `ArgumentError`. It replaces `DirectedGCGraphBuffer`, `DirectedRelationGraphBuffer`, `load_directed_graph!` and
`load_directed_relations!`. A builder fed by `push!` is not normalized; `canonicalize!`
normalizes into the workspace's own storage, without allocating after warm-up.

### 3.3 Graphs.jl extension

GC types do not subtype `Graphs.AbstractGraph`. Its interface assumes simple uncolored graphs,
so generic algorithms such as `adjacency_matrix`, `degree` or flows would silently drop
multiplicities and colors. Keeping Graphs.jl a weak dependency also keeps load time low (`using
Graphs` takes about 9 times as long as `using GraphCombinations`). The extension provides

- `ColoredGraph(g::AbstractGraph[, colors])` and `ColoredDiGraph(g::AbstractGraph[, colors])`;
  `ColoredGraph` of a directed graph raises `ArgumentError`;
- `Graphs.SimpleGraph(g)` and `Graphs.SimpleDiGraph(g)`, which throw `ArgumentError` on
  multi-edges or edge colors other than 1.

Verbs take GC graphs only: `canonicalize(ColoredGraph(g, colors))`. Overloading every verb
on `AbstractGraph` would double the methods for one conversion call.

Drawing multigraphs uses `expanded_edges(g)`. The `GraphsGraph` adapter goes.

## 4. Canonicalization

### 4.1 Verbs

| verb | returns |
|---|---|
| `canonicalize(g)` | `Canonicalization` |
| `canonicalize!(ws, g)` | `Canonicalization` viewing `ws` |
| `canonical_form(g)` | the canonical image, a `ColoredGraph` or `ColoredDiGraph` |
| `canonical_form(g, c)` | the image from an existing `c`, without a second search; `g` may be a `GraphBuilder` with `c = canonicalize!(ws, g)` |
| `automorphism_group(g)` (public) | `AutomorphismGroup` (section 4.3) |
| `isomorphism(g, h)` (public) | `p` with `relabel(g, p) == h`, or `nothing`; `p = p_g[invperm(p_h)]` with `p_x = canonical_permutation(x)` |

`is_isomorphic(g, h)` is `public` but not exported, because NautyGraphs.jl exports it; its
semantics match NautyGraphs.jl. The permutation is read from the result,
`canonical_permutation(canonicalize(g))`, so there is no second way to get it. `isomorphism` is public only
because AbstractAlgebra.jl exports it. The idiom is
`using GraphCombinations: canonical_permutation, is_isomorphic`; an explicit import takes
precedence over another package's export. `public` is declared with `SciMLPublic.@public` while
compat includes Julia 1.10.

On a 0-vertex graph, the permutation is empty and the group order is 1.

### 4.2 `Canonicalization`

```julia
struct Canonicalization{V<:AbstractVector{Int}}   # immutable; never holds an image
canonical_permutation(c)::V                      # p[i] = original vertex at position i
canonical_rank(c, v)::Int                        # inverse of p
has_trivial_automorphisms(c)::Bool
group_order(c)::BigInt                           # allocates
group_order(Int, c)::Int                         # OverflowError if it does not fit
copy(c)::Canonicalization{Vector{Int}}
```

`canonical_form(g, c)` (equal to `relabel(g, canonical_permutation(c))`) gives the image without a
second search; `copyto!(dest, canonical_permutation(c))` copies the permutation into caller
storage.

Group order. The general, recursive and relation kernels store the order as factors (one orbit
size per search level, each an `Int`), so they never overflow and allocate nothing;
`group_order` multiplies on request. The levelwise kernel counts the order as a sum of leaf
multiplicities and has no factorization, so it keeps an `Int` and runs only when the product of
the factorials of the refined root partition's cell sizes fits in `Int`. That product is an
isomorphism invariant and bounds `|Aut|`, so the levelwise kernel cannot overflow and kernel
selection stays invariant.
Identical components contribute the factors 2, ..., k instead of k!. Today every kernel keeps
one `Int` and throws on graphs such as the empty graph with 21 vertices; this is a kernel change
and an exception to section 10.

`canonicalize!` returns `Canonicalization{<:SubArray}` viewing the workspace, valid until the
next call on it; a struct field holding it must be parametric or hold `copy(c)`.
`canonical_permutation`, `canonical_rank`, `has_trivial_automorphisms` and `group_order(Int, c)`
do not allocate.

Disconnected graphs are always canonicalized component by component: weakly connected
components are canonicalized separately and ordered by their exact certificates; canonical
positions are then assigned color by color, and within one color in component order, so
principle 6 holds. Connectivity is an isomorphism invariant, so this is kernel selection under
principle 1, not an option, and it replaces `canonicalize_directed_components!`. A component of
one vertex skips the kernel. Component decomposition for edge-colored graphs and the color-major
merge are new code. (Today's component route concatenates components, which would interleave
colors.)

### 4.3 `AutomorphismGroup`

```julia
G = automorphism_group(g)            # public; Oscar.jl exports the same name
group_order(G)::BigInt; group_order(Int, G); has_trivial_automorphisms(G)
group_orbits(G)::Vector{Int}         # smallest vertex of each vertex's orbit
group_generators(G)::Vector{Vector{Int}}   # permutations that generate the group
```

`group_generators` reports a generating set, as nauty's `userautomproc` does. The `group_`
prefix avoids Oscar's `orbits` and `generators`. On a 0-vertex graph the group has order 1, no
orbits and no generators.

No current kernel records a generating set: the general route keeps at most 64 automorphisms and
skips twin transpositions, the levelwise kernel keeps at most one word of automorphisms used for
pruning, and the recursive kernel keeps none. `automorphism_group` runs the general route in a
recording mode that stores every leaf automorphism and every transposition of exact twins in the
target cells along the first path. Twins are skipped at every node today and twin transpositions
compose, so these generate the group by McKay's argument. Orbits are already maintained by the
general route and only need exposing. On edge-colored graphs routed through subdivision, generators
are restricted to the original vertices. This is new code and an exception to section 10; a test
checks that the Schreier-Sims order of the generators equals `group_order` on the hard corpus and
the KC fixture.

### 4.4 Workspaces and kernel selection

```julia
ws = CanonicalizationWorkspace()     # cheap; allocates nothing until first use
```

One workspace serves directed and undirected graphs, with or without edge colors and
multi-edges. It selects the kernel from isomorphism invariants (vertex count, loops, multi-edges,
number of edge colors, the refined root partition), so the canonical form is well defined, and
allocates each kernel's storage when that kernel first runs. One-shot verbs create a workspace
per call; their cost, including first use, is measured by the section 9 benchmarks. The 64-vertex limit of the one-word kernels stays
internal, mentioned only as a performance note in the docstring.

Edge colors are routed by a fixed rule on invariants (simple or multi-edge, vertex count after
subdivision at most 64) between the relations kernel and subdivision into the one-word kernels.
The rule is chosen once from the gate in section 9 before v0.6.0 and frozen under
`CANONICAL_FORM_VERSION`. Today's packed relations kernel has the recursive kernel's orbit
pruning but no first-path, stored-automorphism or node-invariant pruning, and accepts only simple
graphs with at most 64 vertices.

### 4.5 Threads

Workspaces, builders and the views they return belong to one task: use one per task
(`OncePerTask` on Julia 1.12 and later), never an array indexed by `threadid()`. Graphs,
problems, results and one-shot verbs are safe to share. GC keeps no global mutable state.

## 5. Generation

### 5.1 Problems

Problems are immutable values with accessors.

| problem | replaces | produces |
|---|---|---|
| `DegreeHistogram(counts)` | `allgraphs` input | `ColoredGraph`; `counts[k]` vertices of degree `k` |
| `DegreeSequence(degrees[, colors[, allowed]])` | `DegreeSequenceProblem`, `TypedMultigraphProblem` | `ColoredGraph` |
| `PortMatching(source_ports, target_ports[, colors[, allowed]])` | `ColoredPortProblem` | `ColoredDiGraph` |

`colors` defaults to all 1 and `allowed` to `AllPairs()`. In a problem, vertex colors are `1:C`
with every value used, and `allowed` is indexed by them: `allowed[c, c′]` for `DegreeSequence`,
`allowed[source_port_color, target_port_color]` or `allowed[source_vertex_color,
source_port_color, target_vertex_color, target_port_color]` for `PortMatching`. Port colors are
the columns of `source_ports` and `target_ports`.

Accessors: `vertex_colors` and `allowed_pairs` on all three; `vertex_degrees` and
`GraphCombinations.total_degree` on `DegreeHistogram` and `DegreeSequence`; `source_ports` and
`target_ports` on `PortMatching`.

- There is no `fixed` option. A vertex with a color of its own cannot be moved by any relabeling,
  so it is fixed. Generated graphs carry the problem's color multiset, with positions grouped by
  color (principle 6).
- `DegreeHistogram(counts)` has vertices sorted by degree; its `k` degree-1 (external) vertices
  get the colors `1, ..., k` and every other vertex color `k + 1`, which reproduces today's
  `allgraphs` classes and weights. In `canonical_form`, external `i` stays at position `i`;
  internal vertices are ordered by the kernel, not by degree.
- `ColoredGraph(p, edges)` and `ColoredDiGraph(p, port_edges)` build a graph with the problem's
  vertex order and colors, and raise `ArgumentError` unless the degrees (or ports) and admissible
  pairs match `p`.
- `allowed` is `AllPairs()` or a function of colors: a symmetric color-pair matrix for `DegreeSequence`, and
  either a port-color matrix or a rank-4 array over vertex colors and port colors for
  `PortMatching`. A per-vertex restriction is expressed by giving that vertex its own color.
  Today `TypedMultigraphProblem` takes a vertex-pair matrix; with it, two classes of the problem
  can be isomorphic as colored graphs (six degree-1 vertices with an `allowed` graph whose two
  automorphisms do not map one admissible matching onto the other), which would break the
  promise that `graph` identifies the class. Restricting `allowed` to colors makes the problem's
  classes exactly the isomorphism classes of the generated colored graphs.
- The edge color of a port pair `(s, t)` in a generated `ColoredDiGraph` is
  `LinearIndices((size(source_ports, 2), size(target_ports, 2)))[s, t]`.
- Vertex labels in `port_edges` and in statistics refer to the input order. (Today
  `TypedMultigraphProblem` reorders vertices internally; the new code maps back.)
- A problem with no half-edges yields one graph (all vertices isolated) of weight 1, and the
  0-vertex graph counts as connected. Ports and all-zero degree sequences already do this today;
  `allgraphs([0])`, `DegreeSequenceProblem(Int[])` and empty typed problems yield nothing and
  `allgraphs(Int[])` throws. Those cases change.

### 5.2 One verb

```julia
@enum Connectivity Connected AnyConnectivity
results = generate_graphs(problem, Connected)   # Vector{GeneratedGraph{G,W,R}}
for (graph, weight) in results ... end
```

`GeneratedGraph` is an immutable struct with public fields `graph::G`, `weight::W` and
`port_edges::R` that destructures as `(graph, weight)`. `R` is `Vector{ColoredPortEdge}` for
`PortMatching` and `Nothing` for undirected problems.

- `graph` is `canonical_form` of the class, so generator results and user-built graphs can share
  dictionary keys.
- For `PortMatching`, `r.port_edges` lists the generator's representative: its edges with
  multiplicities expanded, as `ColoredPortEdge(source, target, source_port_color, target_port_color)`, in
  the generator's order. Weights computed by a transport are defined relative to this labeling.
  `canonicalize(ColoredDiGraph(problem, r.port_edges))` maps between the representative and
  `graph`.
- The `Connectivity` argument is required: there is no default that suits every problem (today
  the undirected generators filter by default and the port generator has no filter).
  Connectivity is weak connectivity.
- Results are computed in full and returned sorted by `graph` (the `isless` of section 3.1). Sorting needs all of them. The
  undirected generators know each class's weight when it is first found and could stream in
  discovery order later; the port generator merges weights across each layer, so a class is final
  only at the end. Streaming is not part of this redesign.

### 5.3 Weights

`weight` is the number of perfect matchings of labeled half-edges whose graph lies in the class.
`W == BigInt` for undirected problems and for `Multiplicities()`, and
`combinatoric_factor` returns `BigInt`.
Summed over all classes without the connectivity filter, it gives the number of admissible
labeled matchings: `(D - 1)!!` for `DegreeHistogram` and for `DegreeSequence` without forbidden
pairs (`D` the total degree), and `E!` for an unrestricted `PortMatching` with `E` edges.

For undirected problems, `weight = combinatoric_factor(problem) / S`, where

- `S = |Aut_problem(graph)| · ∏ₑ mₑ! · 2^(number of loops, with multiplicity)` is the symmetry
  factor that `allgraphs` and `generate_multigraphs` return today;
- `combinatoric_factor(problem) = |G_problem| · ∏ᵥ dᵥ!`, with `G_problem` the relabelings that
  preserve colors and degrees (`allowed` depends on colors only).

For `DegreeHistogram` this reduces to today's `combinatoric_factor(n)`. With several colors the
group is smaller than the product of factorials of the degree classes. `symmetry_factor(problem,
r) = combinatoric_factor(problem) ÷ r.weight`. Both are defined for undirected problems only.

For `PortMatching` with the default transport the weight is the same count, and `G_problem` must
also preserve `source_ports` and `target_ports`. Today it does not, and a representative can
violate the input port counts (vertex colors `[1, 1, 2]`, sources `[1, 2, 0]`: vertex 1 is
returned with two out-edges). Restricting `G_problem` is a bug fix and a behavior change.

### 5.4 Custom weights and pruning for `PortMatching`

```julia
generate_graphs(problem::PortMatching, connectivity, transport::AbstractTransport = Multiplicities())
```

A transport is one user type that carries both the weight and the pruning rule:

```julia
abstract type AbstractTransport{W} end     # W is the weight type
initial_weight(t, raw::ColoredPortState, canonical::ColoredPortState, witness::PortRelabeling)::W
transport_weight(t, parent_weight::W, target_multiplicity::Int, added_edge::ColoredPortEdge,
                 raw_child::ColoredPortState, canonical_child::ColoredPortState,
                 witness::PortRelabeling)::W
keep(t, state::ColoredPortState, added_edge::ColoredPortEdge)::Bool = true   # optional
# default: initial_weight(::AbstractTransport{W}, raw, canonical, witness) = one(W)
```

- `initial_weight` is called once, on the empty state; a transport usually defines only
  `transport_weight`. `transport_weight` is called for each
  transition: `parent_weight` is relative to the canonical parent's labeling,
  `target_multiplicity` is the number of free target ports the edge could have used, and
  `witness` maps `raw_child` to `canonical_child`. `transport_weight` must be additive in
  `parent_weight`, because GC sums the weights of transitions into the same canonical state and
  drops intermediate states whose sum is zero. For `W <: Base.BitInteger`, GC accumulates with
  checked addition; the transport is responsible for checked products. `W` is a type parameter,
  so the result type is concrete without a separate trait.
- `keep` sees each raw child state before canonicalization. `port_edges(state)` ends with
  `added_edge`; the parent's edges are `port_edges(state)[1:end-1]` in the parent's raw order.
  `keep` must be invariant under the problem's relabelings and monotone (a rejected state has no
  kept extension): it may read port colors, residual port counts, edges and any problem data the
  transport stores (the state does not hold vertex colors), not vertex labels. `keep` has the
  default method `keep(::AbstractTransport, state, added_edge) = true`, which compiles away.
  `Multiplicities()` runs today's compact traversal by dispatch; every other transport runs the
  general traversal, which calls `keep`.
- `witness::PortRelabeling` exposes `canonical_rank(witness, v)::Int`, the canonical label of
  original vertex `v` (today's `PortRelabeling.vertex_map[v]`), and
  `canonical_permutation(witness)`, its inverse, stored in the traversal workspace; neither
  allocates. This is the
  direction KC's fermion signs depend on.
- `Multiplicities() <: AbstractTransport{BigInt}` is the default and gives the weights of 5.3.

Run statistics (today's `PortGenerationStats`) come from a separate public, unexported verb,
`generation_statistics(problem::PortMatching, connectivity[, transport])`, which returns
`(results, statistics)`; `statistics` is read with `layer_states`, `transitions`,
`canonicalization_calls`, `merged_transitions`, `pruned_transitions` and `relabeling_count`.

Port canonicalization keeps its own mechanism (a lexicographic minimum over the problem's
relabelings, independent of `CANONICAL_FORM_VERSION`); its witness is `PortRelabeling`, not
`Canonicalization`.

## 6. Naming conventions

- Types are nouns without a package prefix: `ColoredDiGraph`, not `DirectedGCGraph`.
- No algorithm words in public names: no `Packed`, `Simple`, `Levelwise`, `Recursive`.
- `!` means the first argument is mutated. Every `!` verb has a non-`!` form, except builder
  mutators.
- "Workspace" is search scratch, "Builder" is mutable input. "Buffer" goes.
- Fields are private, except those of `GeneratedGraph` (`graph`, `weight`, `port_edges`) and
  `ColoredPortEdge` (`source`, `target`, `source_port_color`, `target_port_color`).
- "Color" alone means a vertex color; port and edge colors are always named as such.

### 6.1 Export list

Exported:

- graphs: `ColoredGraph`, `ColoredDiGraph`, `GraphBuilder`, `push_vertex!`, `set_vertex_color!`,
  `num_vertices`, `num_edges`, `vertex_colors`, `vertex_color`, `edge_entries`,
  `expanded_edges`, `edge_multiplicity`, `relabel`;
- canonicalization: `canonicalize`, `canonicalize!`, `CanonicalizationWorkspace`,
  `canonical_form`, `canonical_rank`, `has_trivial_automorphisms`, `group_order`,
  `group_orbits`, `group_generators`;
- generation: `DegreeHistogram`, `DegreeSequence`, `PortMatching`, `generate_graphs`,
  `GeneratedGraph`, `Connectivity`, `Connected`, `AnyConnectivity`, `AllPairs`,
  `combinatoric_factor`, `symmetry_factor`, and the problem accessors `vertex_degrees`,
  `allowed_pairs`, `source_ports`, `target_ports`.

Public, not exported: `canonical_permutation` (an accessor of results only), `is_isomorphic`,
`isomorphism`,
`automorphism_group`, `AutomorphismGroup` (NautyGraphs.jl, AbstractAlgebra.jl or Oscar.jl export
these names), `total_degree` (AbstractAlgebra.jl), `Canonicalization`,
`ColoredMultigraph`, `CANONICAL_FORM_VERSION`, and the port extension names: `ColoredPortState`,
`ColoredPortEdge`, `PortRelabeling`, `port_edges` (of a state), `source_port_counts`, `target_port_counts`
(residual counts of a state), `AbstractTransport`, `Multiplicities`, `initial_weight`,
`transport_weight`, `keep`, `generation_statistics` and the statistics accessors.

## 7. Migration

| today | proposed |
|---|---|
| `allgraphs(n)` | `generate_graphs(DegreeHistogram(n), Connected)`; the second component is now the weight, and today's `S` is `symmetry_factor(p, r)`; the graph is a `ColoredGraph` whose internal vertex labels differ from today's edge lists |
| `combinatoric_factor(n)`, `total_degree(n)` | `combinatoric_factor(p)`, `GraphCombinations.total_degree(p)` with `p = DegreeHistogram(n)` |
| `canonical_form(rep, range)` | `canonical_form(g)` with each vertex outside `range` given a color of its own; the image is no longer the lexicographically minimal edge list |
| `GCGraph`, edge lists | `ColoredGraph` |
| `build_graph(rep)` | `Graphs.SimpleGraph(g)` for simple graphs; `expanded_edges(g)` to draw multigraphs |
| `generate_multigraphs(p)` | `generate_graphs(p, Connected)`; weight instead of `S`, as for `allgraphs` |
| `vertex_degrees`, `vertex_colors` | same names on the new problems |
| `num_fixed`, `fixed_vertex_count` | give each fixed vertex a color of its own, and extend a color-pair `allowed` by one row and column per new color |
| `DegreeSequenceProblem(d; num_fixed = k)` | `DegreeSequence(d, colors)` with the first `k` vertices given colors of their own |
| `TypedMultigraphProblem(d, colors; num_fixed, allowed)` | `DegreeSequence(d, colors′, color_allowed)` |
| `edge_admissibility`, vertex-pair `allowed` | `allowed_pairs`, a color-pair matrix; give a vertex its own color to restrict it alone |
| `DirectedGCGraph`, `DirectedSparseGCGraph` | `ColoredDiGraph` |
| `DirectedRelationGraph(edges, n, r)` with `(rel, u, v)` | `ColoredDiGraph(n, [(u, v, rel) for (rel, u, v) in edges])`; the tuple order changes and unused relation indices are not represented |
| `DirectedGCGraphBuffer`, `load_directed_graph!` | `GraphBuilder`, `empty!`, `push!` |
| `canonicalize_directed(g, colors)` | `canonicalize(g)`; different images, and polynomial on twins |
| `canonicalize_directed!`, `canonicalize_directed_simple!`, `canonicalize_directed_relations!` | `canonicalize!(ws, g)`; images change for `canonicalize_directed!` callers |
| `DirectedCanonicalizationWorkspace`, `DirectedSimpleCanonicalizationWorkspace`, `DirectedComponentCanonicalizationWorkspace`, `DirectedRelationCanonicalizationWorkspace`, `PackedDirectedRelationCanonicalizationWorkspace` | `CanonicalizationWorkspace()` |
| `DirectedCanonicalizationResult`, `DirectedRelationCanonicalizationResult`, `DirectedCanonicalizationBuffer`, `DirectedRelationCanonicalizationBuffer` | `Canonicalization` |
| `DirectedRelationGraphBuffer`, `load_directed_relations!` | `GraphBuilder` |
| `canonicalize_directed_relations` | `canonicalize` |
| `canonicalize_directed_components!` | `canonicalize!(ws, g)`; disconnected graphs always go by components |
| `materialize_canonical = false`, `DirectedSparseCanonicalizationBuffer` | `canonicalize` never builds the image; `canonical_form(g, c)` builds it |
| `canonical_graph(buf)` | `canonical_form(g, c)` |
| `canonical_rank(buf, v)`, `original_vertex(buf, r)` | `canonical_rank(c, v)`, `GraphCombinations.canonical_permutation(c)[r]` |
| `canonical_automorphism_order(buf)` | `group_order(c)`, `group_order(Int, c)`, `has_trivial_automorphisms(c)` |
| `VertexRelabeling`, `vertex_mapping(r)[v]` | `canonical_rank(c, v)`; the whole vector is `invperm(canonical_permutation(c))` |
| `PortRelabeling.vertex_map[v]` | `canonical_rank(witness, v)` |
| `ColoredPortProblem(colors, sources, targets, allowed, k)` | `PortMatching(sources, targets, colors, allowed)`, the first `k` vertices with colors of their own |
| `generate_weighted(p; policy, transport)` | `generate_graphs(p, AnyConnectivity, transport)`; the policy becomes a `keep` method of the transport and also receives the added edge |
| `WeightedPortCompletion` | `GeneratedGraph`; `r.port_edges`, `r.weight` |
| `AcceptAllPortPolicy()`, `MultiplicityPortTransport()` | `Multiplicities()` |
| `PortGenerationStats` | the second value of `generation_statistics` |
| `generation_statistics(p; policy, transport)` | `last(GraphCombinations.generation_statistics(p, AnyConnectivity, transport))`; the field `automorphisms` becomes `relabeling_count` |
| `canonical_relabeling(problem, state)`, `relabel_port_state` | internal; the witness passed to the transport replaces them |
| `generate_weighted_with_stats` | `GraphCombinations.generation_statistics(p, AnyConnectivity, transport)` |
| `initial_port_weight`, `transport_port_weight` | `initial_weight`, `transport_weight`; the weight type is the parameter of `AbstractTransport{W}` |

## 8. Decided questions

Items 1, 5, 6, 7 and 9 were decided by the maintainer after the review rounds.

1. **Generated graphs** are returned in `canonical_form`, with the port representative alongside
   (section 5.2). One extra canonicalization per class is small next to the per-child
   canonicalizations of generation, and it removes two incompatible key conventions.
2. **Verb:** `generate_graphs`. It returns representatives, not class objects.
3. **The 64-vertex limit** stays internal.
4. **Colors** are `Int`. Structured colors are ranked by the caller.
5. **`allowed`** depends on colors only (section 5.1). A vertex-pair matrix lets two classes
   share one canonical form, which contradicts item 1; a vertex with its own color expresses any
   per-vertex restriction.
6. **Connectivity** is a required argument, an enum value (section 5.2).
7. **Automorphism groups** with orbits and generators are part of the redesign (section 4.3).
8. **Deferred:** verbs on `AbstractGraph` (section 3.3).
9. **No keywords, no symbols** (principle 3). Fixed vertices are colors, components are automatic,
   duplicates are multiplicities, connectivity is an enum, and weights and pruning are one
   transport type.

## 9. Acceptance gates

Tests check semantics only. Performance is decided by benchmarks, outside the test suite.

- Repeated `canonicalize!` calls allocate nothing.
- Edge-colored canonicalization against the subdivided equivalent, and one-shot `canonicalize(g)`
  against today's `canonicalize_directed_simple!` with a cached workspace, are compared by an
  interleaved same-node A/B on the KC graph fixture (`test/fixtures/kc_graphs.txt`) and KC's
  benchmarks, including repeated same-color edges, subdivisions above 64 vertices and
  disconnected graphs. Nauty appears only in `benchmarks/nauty`, with its configuration named.
- Every generator and canonicalization test of today passes after migration, with
  canonical-image assertions replaced by invariance checks.
- KC migrates (#436 and the colored-port branches) with no sign or count changes.

## 10. Non-goals

- New search algorithms. Exceptions, each listed above: group order as factors with a levelwise
  bound, the recording search for automorphism generators, component decomposition with edge
  colors, the color-major component merge, lazily allocated workspaces, port-count
  preservation in the port relabeling group (#242), a generic weight type `W` with checked
  accumulation, the connectivity filter for `PortMatching`, the added edge passed to `keep`, and
  mapping typed-problem vertices back to input order.
- Streaming generation.
- Compatibility shims. v0.6.0 is breaking anyway; deprecations would double the surface.
