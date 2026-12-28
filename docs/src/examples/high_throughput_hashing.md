```@meta
EditURL = "../../../examples/high_throughput_hashing.jl"
```

# High-Throughput Ego-Net Hashing on Large Graphs

Network motif discovery [Grochow2007](@cite) extracts tens of thousands of induced local
neighborhoods (ego-nets) from a large sparse graph and deduplicates them up to
isomorphism. `GraphCombinations.jl` accepts `Graphs.SimpleGraph` directly in its
workspace-reusing verbs ([`canonical_hash128!`](@ref), [`canonicalize!`](@ref),
[`is_isomorphic!`](@ref)) with `0 B` warmed allocations and zero intermediate conversion.

````@example high_throughput_hashing
using GraphCombinations, Graphs, CairoMakie

# Build a deterministic Watts-Strogatz small-world host graph and hash one neighborhood.
host = Graphs.watts_strogatz(20_000, 4, 0.25; seed=42)
ws = CanonicalizationWorkspace()
sample_ego = first(Graphs.induced_subgraph(host, [1; collect(Graphs.neighbors(host, 1))]))
sample_hash = canonical_hash128!(ws, sample_ego)

(; host_vertices=Graphs.nv(host), host_edges=Graphs.ne(host), sample_hash)
````

## 1. Extracting 20,000 Induced 2-Hop Ego-Nets

From the 20,000-vertex Watts-Strogatz network [WattsStrogatz1998](@cite), we extract each
vertex's induced 2-hop ego-net in BFS order, capped at `max_ego = 14` vertices. Every
subgraph satisfies $n \le 64$, so it executes on the single-word 64-bit packed refinement
kernel [McKay2014](@cite).

````@example high_throughput_hashing
function extract_ego_nets(host::Graphs.SimpleGraph{Int}; max_ego::Int=14)
    n = Graphs.nv(host)
    seen, local_id = zeros(Int, n), zeros(Int, n)
    queue, dist = Vector{Int}(undef, max_ego), Vector{Int}(undef, max_ego)
    return map(1:n) do root
        qhead, qtail = 1, 1
        queue[1], dist[1], seen[root], local_id[root] = root, 0, root, 1
        while qhead <= qtail && qtail < max_ego
            u, du = queue[qhead], dist[qhead]
            qhead += 1
            du == 2 && continue
            for w in Graphs.neighbors(host, u)
                seen[w] == root && continue
                qtail += 1
                seen[w], queue[qtail], dist[qtail], local_id[w] = root, w, du + 1, qtail
                qtail == max_ego && break
            end
        end
        sg = Graphs.SimpleGraph{Int}(qtail)
        for i in 1:qtail, w in Graphs.neighbors(host, queue[i])
            seen[w] == root && local_id[w] > i && Graphs.add_edge!(sg, i, local_id[w])
        end
        return sg
    end
end

ego_nets = extract_ego_nets(host; max_ego=14)
(;
    ego_nets=length(ego_nets),
    min_vertices=minimum(Graphs.nv, ego_nets),
    max_vertices=maximum(Graphs.nv, ego_nets),
)
````

## 2. Zero-Allocation Direct `Graphs.SimpleGraph` Hashing

After warming a [`CanonicalizationWorkspace`](@ref), both [`canonical_hash128!`](@ref)
and [`canonicalize!`](@ref) read `g.fadjlist` directly with `0 B` heap allocations.

````@example high_throughput_hashing
function measure_allocs(ws::CanonicalizationWorkspace, g::Graphs.SimpleGraph{Int})
    canonical_hash128!(ws, g)
    canonicalize!(ws, g)
    return (;
        hash_bytes=@allocated(canonical_hash128!(ws, g)),
        canon_bytes=@allocated(canonicalize!(ws, g)),
    )
end

measure_allocs(ws, ego_nets[1])
````

## 3. Task-Local Multithreaded Deduplication and Exact Verification

Under `Threads.@threads :static`, each task owns one [`CanonicalizationWorkspace`](@ref)
and one local count dictionary. Merging chunks deterministically keeps each class's
frequency and smallest representative vertex, and [`is_isomorphic!`](@ref) verifies zero
hash collisions across all 20,000 ego-nets.

````@example high_throughput_hashing
function deduplicate_parallel(graphs::Vector{Graphs.SimpleGraph{Int}})
    n, nchunks = length(graphs), Threads.nthreads()
    hashes = Vector{UInt128}(undef, n)
    locals = Vector{Dict{UInt128,Tuple{Int,Int}}}(undef, nchunks)

    Threads.@threads :static for tid in 1:nchunks
        lo, hi = div((tid - 1) * n, nchunks) + 1, div(tid * n, nchunks)
        task_ws = CanonicalizationWorkspace()
        local_counts = Dict{UInt128,Tuple{Int,Int}}()
        for i in lo:hi
            h = canonical_hash128!(task_ws, graphs[i])
            hashes[i] = h
            cnt, rep = get(local_counts, h, (0, i))
            local_counts[h] = (cnt + 1, rep)
        end
        locals[tid] = local_counts
    end

    merged = Dict{UInt128,Tuple{Int,Int}}()
    for dict in locals, (h, (cnt, rep)) in dict
        prev_cnt, prev_rep = get(merged, h, (0, typemax(Int)))
        merged[h] = (prev_cnt + cnt, min(prev_rep, rep))
    end
    return hashes, merged
end

hashes, classes = deduplicate_parallel(ego_nets)
all_buckets_exact = all(eachindex(ego_nets)) do i
    rep = classes[hashes[i]][2]
    return i == rep || is_isomorphic!(ws, ego_nets[i], ego_nets[rep])
end
(;
    threads=Threads.nthreads(),
    ego_nets=length(ego_nets),
    unique_classes=length(classes),
    all_buckets_exact,
)
````

## 4. Top-6 Local Ego-Net Motifs

Ranking all classes by frequency reveals the dominant lattice-like local neighborhoods
along with their exact automorphism orders [`group_order`](@ref).

````@example high_throughput_hashing
ranked = sort!(collect(values(classes)); by=x -> (-x[1], x[2]))
top6 = map(enumerate(ranked[1:6])) do (rank, (cnt, rep))
    g = ego_nets[rep]
    c = canonicalize!(ws, g)
    pct = round(100.0 * cnt / length(ego_nets); digits=2)
    return (;
        rank, count=cnt, percent=pct, n=Graphs.nv(g), m=Graphs.ne(g), aut=group_order(c)
    )
end
````

Frequency chart for the top-6 ego-net motifs:

````@example high_throughput_hashing
labels = ["#$(r.rank) (n=$(r.n), m=$(r.m), |Aut|=$(r.aut))" for r in top6]
counts = [r.count for r in top6]
fig = Figure(; size=(720, 310))
ax = Axis(
    fig[1, 1];
    title="Top-6 Ego-Net Motifs ($(length(ego_nets)) Vertices, $(length(classes)) Classes)",
    xlabel="Occurrences in Watts-Strogatz host graph",
    yticks=(1:6, reverse(labels)),
)
barplot!(ax, 6:-1:1, counts; direction=:x, color=RGBf(0.0, 0.45, 0.70), width=0.62)
for (i, r) in enumerate(top6)
    x_pos = r.count + maximum(counts) * 0.015
    text!(ax, x_pos, 7 - i; text="$(r.count) ($(r.percent)%)", align=(:left, :center))
end
xlims!(ax, 0, maximum(counts) * 1.24)
fig
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

