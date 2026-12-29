# --- Public entry points (Base.@constprop :aggressive keeps threads=false trim-safe) ---

"""
    foreach_graph(f, problem; threads=false, shard=(0, 1))
    foreach_graph(
        f,
        problem::AbstractDegreeProblem;
        connectivity=Connected,
        max_multiplicity=typemax(Int),
        allow_loops=true,
        bridge_free=false,
        min_edge_connectivity=0,
        min_girth=0,
        max_degree=typemax(Int),
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )
    foreach_graph(
        f,
        problem::AbstractDegreeProblem,
        constraints::GraphConstraints;
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )
    foreach_graph(
        f,
        problem::PortMatching;
        transport=Multiplicities(),
        connectivity=Connected,
        max_multiplicity=typemax(Int),
        allow_loops=true,
        bridge_free=false,
        min_edge_connectivity=0,
        min_girth=0,
        max_degree=typemax(Int),
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )
    foreach_graph(
        f,
        problem::PortMatching,
        constraints::GraphConstraints;
        transport=Multiplicities(),
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )

Stream every isomorphism class of `problem` directly to the callback `f` without storing all
generated graphs.

- For [`SimpleGraphs`](@ref), [`BipartiteGraphs`](@ref), and [`Multigraphs`](@ref), `f` is
  called with a canonical [`ColoredGraph`](@ref) representative of each class via McKay
  vertex-augmentation canonical construction paths in `O(depth)` memory. Setting
  `threads = true` parallelizes independent subtrees across Julia threads (`f` must then be
  thread-safe).
- For [`DegreeHistogram`](@ref), [`DegreeSequence`](@ref), and [`PortMatching`](@ref), `f` is
  called with each [`GeneratedGraph`](@ref) via McKay edge-augmentation canonical construction
  paths in `O(E)` memory (or the frontier-DAG backend for arbitrary custom
  [`AbstractTransport`](@ref)s). Structural constraints may be passed either as flat keywords
  (`connectivity`, `max_multiplicity`, `allow_loops`, `bridge_free`, `min_edge_connectivity`,
  `min_girth`, `max_degree`) OR as a positional [`GraphConstraints`](@ref) bundle (the two forms
  are disjoint), and are pruned in-flight during search. By default
  (`boundary_vertices = AutoBoundary()`), degree-1 vertices with a unique vertex color are
  treated as boundary leaves. Setting `threads = true` distributes deterministic frontier
  subtrees across worker threads with task-local workspaces and invokes `f` on the main thread
  in a deterministic order across runs.

In all modes, setting `shard = (res, mod)` with `0 <= res < mod` restricts traversal to a
deterministic disjoint partition of the search tree whose union over `res = 0:(mod - 1)` covers
every class once.

# Examples

```jldoctest
julia> let n = Ref(0)
           foreach_graph(_ -> (n[] += 1), SimpleGraphs(4))
           n[]
       end
6
```

See also [`generate_graphs`](@ref), [`GraphConstraints`](@ref).
"""
Base.@constprop :aggressive function foreach_graph(
    f::F, problem::SimpleGraphs; threads::Bool=false, shard::Tuple{Integer,Integer}=(0, 1)
)::Nothing where {F}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        foreach_simple_threaded(f, problem, has_shard, shard_res, shard_mod)
    else
        foreach_simple_serial(f, problem, has_shard, shard_res, shard_mod)
    end
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F, problem::Multigraphs; threads::Bool=false, shard::Tuple{Integer,Integer}=(0, 1)
)::Nothing where {F}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        foreach_multigraph_threaded(f, problem, has_shard, shard_res, shard_mod)
    else
        foreach_multigraph_serial(f, problem, has_shard, shard_res, shard_mod)
    end
    return nothing
end

Base.@constprop :aggressive function generate_graphs(
    problem::SimpleGraphs; threads::Bool=false, shard::Tuple{Integer,Integer}=(0, 1)
)::Vector{ColoredGraph}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        return generate_simple_threaded(problem, has_shard, shard_res, shard_mod)
    else
        return generate_simple_serial(problem, has_shard, shard_res, shard_mod)
    end
end

Base.@constprop :aggressive function generate_graphs(
    problem::Multigraphs; threads::Bool=false, shard::Tuple{Integer,Integer}=(0, 1)
)::Vector{ColoredGraph}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        return generate_multigraph_threaded(problem, has_shard, shard_res, shard_mod)
    else
        return generate_multigraph_serial(problem, has_shard, shard_res, shard_mod)
    end
end
