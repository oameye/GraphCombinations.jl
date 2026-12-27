```@meta
EditURL = "../../../examples/high_throughput_hashing.jl"
```

# High-Throughput Ego-Net Hashing on Large Graphs

Graph mining, network motif discovery [Grochow2007](@cite), and graph neural network
diagnostics often extract tens of thousands of local induced neighborhoods (ego-nets) from
a large sparse graph and deduplicate them up to graph isomorphism. Converting each subgraph
into a fresh intermediate type or allocating a canonicalized copy per call turns memory
allocation into the primary bottleneck.

`GraphCombinations.jl` accepts `Graphs.SimpleGraph` and `Graphs.SimpleDiGraph` directly in
its workspace-reusing verbs ([`canonical_hash128!`](@ref), [`canonicalize!`](@ref),
[`is_isomorphic!`](@ref), [`isomorphism!`](@ref)) with `0 B` warmed allocations and zero
`ColoredGraph` conversion. This example:

1. Builds a deterministic 20,000-vertex sparse network [Barabasi1999](@cite) and extracts
   20,000 bounded induced 2-hop ego-nets as `Graphs.SimpleGraph{Int}` values.
2. Verifies `0 B` warmed allocations for both [`canonical_hash128!`](@ref) and
   [`canonicalize!`](@ref) directly on `Graphs.SimpleGraph`.
3. Deduplicates all 20,000 ego-nets serially and across `Threads.nthreads()` task-local
   [`CanonicalizationWorkspace`](@ref)s with deterministic merging.
4. Certifies zero hash collisions and zero false splits across all 20,000 subgraphs using
   exact [`is_isomorphic!`](@ref), and reports the top-5 local motifs with their
   automorphism orders and compact [`nickel_index`](@ref) strings [Batkovich2014](@cite).

````@example high_throughput_hashing
using GraphCombinations, Graphs
````

## 1. Extracting 20,000 Induced Ego-Nets

We generate a deterministic 20,000-vertex sparse small-world network (average degree 4,
rewiring probability 0.25) and extract each vertex's induced 2-hop ego-net, capped at
`max_ego = 14` vertices in deterministic BFS order so every subgraph runs on the
single-word 64-bit packed refinement kernel [McKay2014](@cite).

````@example high_throughput_hashing
function extract_ego_nets(host::Graphs.SimpleGraph{Int}; max_ego::Int=14)
    n = Graphs.nv(host)
    ego_nets = Vector{Graphs.SimpleGraph{Int}}(undef, n)
    seen = zeros(Int, n)
    local_id = zeros(Int, n)
    queue = Vector{Int}(undef, max_ego)
    dists = Vector{Int}(undef, max_ego)

    @inbounds for root in 1:n
        qhead = 1
        qtail = 1
        queue[1] = root
        dists[1] = 0
        seen[root] = root
        local_id[root] = 1

        while qhead <= qtail && qtail < max_ego
            u = queue[qhead]
            du = dists[qhead]
            qhead += 1
            du == 2 && continue
            for w in Graphs.neighbors(host, u)
                if seen[w] != root
                    seen[w] = root
                    qtail += 1
                    queue[qtail] = w
                    dists[qtail] = du + 1
                    local_id[w] = qtail
                    qtail == max_ego && break
                end
            end
        end

        sg = Graphs.SimpleGraph{Int}(qtail)
        for i in 1:qtail
            u = queue[i]
            for w in Graphs.neighbors(host, u)
                if seen[w] == root
                    j = local_id[w]
                    j > i && Graphs.add_edge!(sg, i, j)
                end
            end
        end
        ego_nets[root] = sg
    end
    return ego_nets
end

host = Graphs.watts_strogatz(20_000, 4, 0.25; seed=42)
ego_nets = extract_ego_nets(host; max_ego=14)
@assert length(ego_nets) == 20_000
(;
    host_vertices=Graphs.nv(host),
    host_edges=Graphs.ne(host),
    ego_nets_extracted=length(ego_nets),
    min_ego_size=minimum(Graphs.nv, ego_nets),
    max_ego_size=maximum(Graphs.nv, ego_nets),
)
````

## 2. Zero-Allocation Direct `Graphs.SimpleGraph` Verification

After warming up a [`CanonicalizationWorkspace`](@ref) once on a representative graph,
both [`canonical_hash128!`](@ref) and [`canonicalize!`](@ref) load `g.fadjlist` directly
into the workspace's CSR buffers and execute with `0 B` heap allocations.

````@example high_throughput_hashing
function measure_hash_alloc(ws::CanonicalizationWorkspace, g::Graphs.SimpleGraph{Int})
    canonical_hash128!(ws, g)
    return @allocated canonical_hash128!(ws, g)
end

function measure_canon_alloc(ws::CanonicalizationWorkspace, g::Graphs.SimpleGraph{Int})
    canonicalize!(ws, g)
    return @allocated canonicalize!(ws, g)
end

ws_check = CanonicalizationWorkspace()
sample_sg = ego_nets[1]
hash_alloc_bytes = measure_hash_alloc(ws_check, sample_sg)
canon_alloc_bytes = measure_canon_alloc(ws_check, sample_sg)

@assert hash_alloc_bytes == 0
@assert canon_alloc_bytes == 0
(; hash_alloc_bytes, canon_alloc_bytes)
````

## 3. Single-Threaded and Task-Local Multi-Threaded Deduplication

A [`CanonicalizationWorkspace`](@ref) is single-threaded and cheap to instantiate, so
parallel deduplication allocates one workspace and one local `Dict{UInt128, Tuple{Int,Int}}`
per chunk, then merges counts and keeps the smallest representative index for full
determinism regardless of `Threads.nthreads()`.

````@example high_throughput_hashing
function deduplicate_serial(graphs::Vector{Graphs.SimpleGraph{Int}})
    ws = CanonicalizationWorkspace()
    classes = Dict{UInt128,Tuple{Int,Int}}()
    sizehint!(classes, 4096)
    @inbounds for i in eachindex(graphs)
        h = canonical_hash128!(ws, graphs[i])
        prev = get(classes, h, nothing)
        if prev === nothing
            classes[h] = (1, i)
        else
            classes[h] = (prev[1] + 1, prev[2])
        end
    end
    return classes
end

function deduplicate_parallel(graphs::Vector{Graphs.SimpleGraph{Int}})
    n = length(graphs)
    nchunks = max(Threads.nthreads(), 1)
    locals = Vector{Dict{UInt128,Tuple{Int,Int}}}(undef, nchunks)

    Threads.@threads for tid in 1:nchunks
        lo = div((tid - 1) * n, nchunks) + 1
        hi = div(tid * n, nchunks)
        ws = CanonicalizationWorkspace()
        local_dict = Dict{UInt128,Tuple{Int,Int}}()
        @inbounds for i in lo:hi
            h = canonical_hash128!(ws, graphs[i])
            prev = get(local_dict, h, nothing)
            if prev === nothing
                local_dict[h] = (1, i)
            else
                local_dict[h] = (prev[1] + 1, prev[2])
            end
        end
        locals[tid] = local_dict
    end

    merged = Dict{UInt128,Tuple{Int,Int}}()
    for d in locals
        for (h, (cnt, rep)) in d
            prev = get(merged, h, nothing)
            if prev === nothing
                merged[h] = (cnt, rep)
            else
                merged[h] = (prev[1] + cnt, min(prev[2], rep))
            end
        end
    end
    return merged
end

# Warm up both functions, then time a full 20,000-graph pass:
classes_serial = deduplicate_serial(ego_nets)
t0 = time_ns()
classes_parallel = deduplicate_parallel(ego_nets)
elapsed_s = (time_ns() - t0) / 1e9

@assert classes_serial == classes_parallel
@assert sum(first(v) for v in values(classes_parallel)) == length(ego_nets)

(;
    threads=Threads.nthreads(),
    ego_nets=length(ego_nets),
    unique_classes=length(classes_parallel),
    elapsed_ms=round(elapsed_s * 1e3; digits=2),
    graphs_per_sec=round(Int, length(ego_nets) / max(elapsed_s, 1e-9)),
)
````

## 4. Exact Zero-Collision Certification via `is_isomorphic!`

Even though 128-bit canonical hashing has negligible collision probability, we certify
exactness explicitly on all 20,000 ego-nets using [`is_isomorphic!`](@ref) with one reused
workspace:

1. Every ego-net is proven isomorphic to its hash bucket's representative (zero hash
   collisions).
2. Distinct hash representatives sharing the same `(nv, ne, sorted_degrees)` invariant are
   tested pairwise and proven non-isomorphic (zero false splits).

````@example high_throughput_hashing
function certify_deduplication(
    graphs::Vector{Graphs.SimpleGraph{Int}}, classes::Dict{UInt128,Tuple{Int,Int}}
)
    ws = CanonicalizationWorkspace()

    # Pass 1: every input graph is isomorphic to its bucket representative.
    for i in eachindex(graphs)
        h = canonical_hash128!(ws, graphs[i])
        rep = classes[h][2]
        if i != rep
            is_isomorphic!(ws, graphs[i], graphs[rep]) || return (false, false)
        end
    end

    # Pass 2: no two distinct class representatives are isomorphic.
    sig_buckets = Dict{Tuple{Int,Int,Vector{Int}},Vector{Int}}()
    for (_, rep) in values(classes)
        g = graphs[rep]
        sig = (Graphs.nv(g), Graphs.ne(g), sort!(Graphs.degree(g)))
        push!(get!(Vector{Int}, sig_buckets, sig), rep)
    end
    for reps in values(sig_buckets)
        m = length(reps)
        m <= 1 && continue
        for a in 1:m, b in (a + 1):m
            is_isomorphic!(ws, graphs[reps[a]], graphs[reps[b]]) && return (true, false)
        end
    end
    return (true, true)
end

zero_collisions, zero_false_splits = certify_deduplication(ego_nets, classes_parallel)
@assert zero_collisions && zero_false_splits
(; zero_collisions, zero_false_splits)
````

## 5. Top-5 Most Frequent Local Motifs

Finally, we rank the isomorphism classes by frequency and inspect the five most common
local ego-net motifs, including their exact automorphism group orders and canonical
[`nickel_index`](@ref) strings [Batkovich2014](@cite).

````@example high_throughput_hashing
ranked = sort!(collect(values(classes_parallel)); by=x -> (-x[1], x[2]))
ws_top = CanonicalizationWorkspace()
top5 = NamedTuple[]
for (rank_idx, (cnt, rep_idx)) in enumerate(ranked[1:5])
    g = ego_nets[rep_idx]
    c = canonicalize!(ws_top, g)
    push!(
        top5,
        (;
            rank=rank_idx,
            count=cnt,
            percent=round(100.0 * cnt / length(ego_nets); digits=2),
            vertices=Graphs.nv(g),
            edges=Graphs.ne(g),
            aut_order=group_order(c),
            nickel=nickel_index(ColoredGraph(g)),
        ),
    )
end
@assert sum(row.count for row in top5) > 0
top5
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

