```@meta
EditURL = "../../../examples/high_throughput_hashing.jl"
```

# High-Throughput Ego-Net Hashing on Large Graphs

Network motif discovery [Grochow2007](@cite) and graph neural network diagnostics routinely
extract tens of thousands of local induced neighborhoods (ego-nets) from a large sparse
host graph $G$ and deduplicate them up to graph isomorphism. Converting each subgraph into
a fresh intermediate type or allocating a canonical copy per call quickly turns memory
traffic into the dominant bottleneck.

`GraphCombinations.jl` accepts `Graphs.SimpleGraph` and `Graphs.SimpleDiGraph` directly in
its workspace-reusing verbs ([`canonical_hash128!`](@ref), [`canonicalize!`](@ref),
[`is_isomorphic!`](@ref), [`isomorphism!`](@ref)) with `0 B` warmed allocations and zero
intermediate graph conversion. This example builds a complete, allocation-free motif mining
workflow:

1. Extracting $20{,}000$ bounded 2-hop ego-nets $E_v$ ($|V(E_v)| \le 14$) from a
   deterministic small-world host graph $G$ [WattsStrogatz1998](@cite).
2. Verifying `0 B` warmed allocations for both [`canonical_hash128!`](@ref) and
   [`canonicalize!`](@ref) directly on `Graphs.SimpleGraph`.
3. Scaling deduplication across `Threads.nthreads()` task-local
   [`CanonicalizationWorkspace`](@ref)s with deterministic merging.
4. Certifying zero hash collisions and zero false splits across all $20{,}000$ ego-nets
   via exact [`is_isomorphic!`](@ref).
5. Visualizing the top-6 most frequent local motifs alongside the full log-log
   rank-frequency distribution.

````@example high_throughput_hashing
using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL
````

## 1. Extracting 20,000 Induced 2-Hop Ego-Nets

We construct a deterministic 20,000-vertex sparse Watts-Strogatz network $G$ (average
degree 4, rewiring probability 0.25) and extract each vertex's induced 2-hop ego-net $E_v$,
capped at `max_ego = 14` vertices in deterministic BFS order so every subgraph executes on
the single-word 64-bit packed refinement kernel [McKay2014](@cite).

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

After warming a single [`CanonicalizationWorkspace`](@ref) once on a representative ego-net,
both [`canonical_hash128!`](@ref) and [`canonicalize!`](@ref) read `g.fadjlist` directly
into the workspace's internal CSR buffers with `0 B` heap allocations.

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

Because a [`CanonicalizationWorkspace`](@ref) is single-threaded and inexpensive to
instantiate, parallel deduplication assigns one workspace and one local
`Dict{UInt128, Tuple{Int,Int}}` per chunk, then deterministically merges frequencies and
keeps the smallest representative vertex index.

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
exactness across all 20,000 ego-nets using [`is_isomorphic!`](@ref) with one reused
workspace:

1. Every ego-net $E_v$ is proven isomorphic to its hash bucket representative (zero hash
   collisions).
2. Distinct hash representatives sharing the same `(nv, ne, sorted_degrees)` signature are
   checked pairwise and proven non-isomorphic (zero false splits).

````@example high_throughput_hashing
function certify_deduplication(
    graphs::Vector{Graphs.SimpleGraph{Int}}, classes::Dict{UInt128,Tuple{Int,Int}}
)
    ws = CanonicalizationWorkspace()

    for i in eachindex(graphs)
        h = canonical_hash128!(ws, graphs[i])
        rep = classes[h][2]
        if i != rep
            is_isomorphic!(ws, graphs[i], graphs[rep]) || return (false, false)
        end
    end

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

## 5. Discovered Local Motifs and Rank-Frequency Spectrum

Ranking all isomorphism classes by frequency $f_r$ reveals a heavy-tailed motif spectrum:
a small handful of symmetric local lattice-like neighborhoods recur hundreds of times,
while long-range small-world shortcuts generate thousands of rare singleton topologies.
We extract the top-6 motifs with their exact automorphism orders $|\mathrm{Aut}|$ and plot
them alongside the full log-log rank-frequency distribution.

````@example high_throughput_hashing
ranked = sort!(collect(values(classes_parallel)); by=x -> (-x[1], x[2]))
ws_top = CanonicalizationWorkspace()
top6 = NamedTuple[]
for (rank_idx, (cnt, rep_idx)) in enumerate(ranked[1:6])
    g = ego_nets[rep_idx]
    c = canonicalize!(ws_top, g)
    push!(
        top6,
        (;
            rank=rank_idx,
            count=cnt,
            percent=round(100.0 * cnt / length(ego_nets); digits=2),
            vertices=Graphs.nv(g),
            edges=Graphs.ne(g),
            aut_order=group_order(c),
            degrees=sort!(Graphs.degree(g); rev=true),
        ),
    )
end
@assert sum(row.count for row in top6) > 0

freqs = [first(entry) for entry in ranked]
ranks = collect(1:length(freqs))
singleton_count = count(==(1), freqs)

fig_motifs = Figure(; size=(1020, 520))
Label(
    fig_motifs[0, 1:5],
    "Top-6 Local 2-Hop Ego-Net Motifs and Rank-Frequency Spectrum (20,000 Vertices)";
    fontsize=14,
    font=:bold,
)

for (idx, row) in enumerate(top6)
    r_grid = div(idx - 1, 3) + 1
    c_grid = mod1(idx, 3)
    sg = ego_nets[ranked[idx][2]]
    ax_m = Axis(
        fig_motifs[r_grid, c_grid];
        title="#$(row.rank): $(row.count) ($(row.percent)%), |Aut|=$(row.aut_order)",
        titlesize=10.5,
    )
    graphplot!(
        ax_m,
        sg;
        layout=NL.Align(NL.Spring(; seed=7 + idx)),
        node_size=10,
        node_color=RGBf(0.0, 0.45, 0.70),
        edge_color=RGBf(0.32, 0.36, 0.42),
        edge_width=1.6,
    )
    hidedecorations!(ax_m)
    hidespines!(ax_m)
    ax_m.aspect = DataAspect()
end

ax_rf = Axis(
    fig_motifs[1:2, 4:5];
    xlabel="Isomorphism class rank r (log scale)",
    ylabel="Frequency f_r (log scale)",
    title="Rank-Frequency Distribution ($(length(freqs)) classes)",
    titlesize=11.5,
    xscale=log10,
    yscale=log10,
)
scatterlines!(
    ax_rf,
    ranks,
    freqs;
    color=RGBf(0.0, 0.45, 0.70),
    linewidth=2.0,
    markersize=4,
    label="All classes ($(length(freqs)))",
)
scatter!(
    ax_rf,
    ranks[1:6],
    freqs[1:6];
    color=RGBf(0.84, 0.37, 0.0),
    markersize=10,
    marker=:star5,
    label="Top-6 motifs shown",
)
text!(
    ax_rf,
    1.8,
    2.2;
    text="Singletons (f = 1): $(singleton_count)\n($(round(100 * singleton_count / length(freqs); digits=1))% of classes)",
    fontsize=9.5,
    color=RGBf(0.25, 0.25, 0.28),
)
axislegend(ax_rf; position=:rt, framevisible=true, labelsize=10)

colgap!(fig_motifs.layout, 10)
rowgap!(fig_motifs.layout, 10)
fig_motifs
````

Summary table for the top-6 local motifs:

````@example high_throughput_hashing
top6
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

