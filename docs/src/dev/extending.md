```@meta
CurrentModule = GraphCombinations
```

# Building on the package

Diagram engines such as [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl) use GraphCombinations.jl in two ways. They canonicalize their own diagrams to recognize equal terms, and they generate diagram topologies with weights of their own. Both work through the public API alone.

```@contents
Pages = ["extending.md"]
Depth = 2:3
```

## Canonicalizing your own objects

An engine rarely stores its diagrams as graphs. It stores fields, positions and propagators, and translates them into a colored graph only to canonicalize. The translation decides what a symmetry may exchange. Vertices that must stay put, such as external points, get colors of their own, and propagator types that a symmetry must preserve become edge colors.

The translation runs for every term, so it should not allocate. The engine keeps one [`CanonicalizationWorkspace`](@ref) and one [`GraphBuilder`](@ref) per task, refills the builder, and reads the canonical order out of the result before the next call:

```@example extend
using GraphCombinations

struct CanonicalOrderScratch
    workspace::CanonicalizationWorkspace
    builder::GraphBuilder{ColoredDiGraph}
end
CanonicalOrderScratch() = CanonicalOrderScratch(CanonicalizationWorkspace(), GraphBuilder{ColoredDiGraph}())

function canonical_order!(scratch, colors, edges)
    builder = scratch.builder
    empty!(builder)
    foreach(color -> push_vertex!(builder, color), colors)
    foreach(edge -> push!(builder, edge), edges)
    result = canonicalize!(scratch.workspace, builder)
    return collect(canonical_permutation(result)), group_order(Int, result)
end

scratch = CanonicalOrderScratch()
canonical_order!(scratch, [1, 2, 3, 3], [1 => 3, 3 => 4, 4 => 3, 4 => 2])
```

This is, up to names, how KeldyshContraction.jl canonicalizes its propagator graphs. A task-local scratch keeps the workspace safe under threads.

## Generating with your own weights

An engine that generates its diagrams usually knows a weight finer than the number of Wick pairings: a fermionic sign, a product of vertex factors, or zero for a diagram that vanishes by a selection rule. A transport carries that weight through the generation, so the engine never sees the classes it discards.

The rules of [`AbstractTransport`](@ref) and [`keep`](@ref) follow from how the generator works. It adds the contributions of all raw children that reach one canonical state, it shows the pruning rule only one raw labeling of each state, and it never extends a rejected state.

The relabeling witness passed to [`transport_weight`](@ref) lets a weight depend on labels. A fermionic sign, for instance, depends on the order of the fields, and the witness tells the transport how the canonical state reorders the raw one.

## Extension hooks

The `GraphsExt` and `RandomExt` package extensions integrate with the core workspace and BSGS storage through sealed public hooks rather than private internals (while `ChainRulesCoreExt` and `PermutationGroupsExt` build solely on standard public APIs and require no extra hooks):

```@docs
run_simple_adjacency_list!
run_pair_simple_adjacency_list!
sample_permutation!
```
