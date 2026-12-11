# Prepared calls into a natively built nauty (see build_native_nauty.sh): densenauty in directed
# and undirected mode, sparsenauty and Traces, each with preallocated buffers. Option and
# statistics blocks reuse the NautyGraphs layouts; the sparse graph and Traces blocks mirror
# nausparse.h and traces.h of nauty 2.8.9.

const NATIVE_NAUTY = get(ENV, "NAUTY_LIB", "")

mutable struct NativeSparseGraph
    nde::Csize_t
    v::Ptr{Csize_t}
    nv::Cint
    d::Ptr{Cint}
    e::Ptr{Cint}
    w::Ptr{Cint}
    vlen::Csize_t
    dlen::Csize_t
    elen::Csize_t
    wlen::Csize_t
end

mutable struct NativeTracesOptions
    getcanon::Cint
    writeautoms::Cint
    cartesian::Cint
    digraph::Cint
    defaultptn::Cint
    linelength::Cint
    outfile::Ptr{Cvoid}
    strategy::Cint
    verbosity::Cint
    generators::Ptr{Cvoid}
    userautomproc::Ptr{Cvoid}
    reserved::Ptr{Cvoid}
    weighted::Cint
end

mutable struct NativeTracesStatistics
    grpsize1::Cdouble
    grpsize2::Cint
    numgenerators::Cint
    numorbits::Cint
    treedepth::Cint
    canupdates::Cint
    errstatus::Cint
    numnodes::Culong
    interrupted::Culong
    peaknodes::Culong
end

# The arrays a sparse graph points into, kept alive with it.
struct NativeSparse
    graph::NativeSparseGraph
    arrays::Tuple{Vector{Csize_t},Vector{Cint},Vector{Cint}}
end

function NativeSparse(adjacency::Vector{Vector{Int}})
    offsets = Csize_t[]
    degrees = Cint[]
    targets = Cint[]
    for row in adjacency
        push!(offsets, length(targets))
        push!(degrees, length(row))
        append!(targets, row .- 1)
    end
    n = length(adjacency)
    graph = NativeSparseGraph(
        length(targets),
        pointer(offsets),
        n,
        pointer(degrees),
        pointer(targets),
        C_NULL,
        n,
        n,
        length(targets),
        0,
    )
    return NativeSparse(graph, (offsets, degrees, targets))
end

function NativeSparse(n::Int, num_edges::Int)
    offsets = zeros(Csize_t, n)
    degrees = zeros(Cint, n)
    targets = zeros(Cint, max(num_edges, 1))
    graph = NativeSparseGraph(
        0,
        pointer(offsets),
        n,
        pointer(degrees),
        pointer(targets),
        C_NULL,
        n,
        n,
        length(targets),
        0,
    )
    return NativeSparse(graph, (offsets, degrees, targets))
end

native_dispatch(::Val{:dense}) = cglobal((:dispatch_graph, NATIVE_NAUTY), Cvoid)
native_dispatch(::Val{:sparse}) = cglobal((:dispatch_sparse, NATIVE_NAUTY), Cvoid)

function native_options(kind::Symbol, digraph::Bool)
    return NautyGraphs.NautyOptions(
        native_dispatch(Val(kind));
        digraph_or_loops=digraph,
        ignorelabels=false,
        groupinfo=false,
    )
end

struct NativeRun{G,O,S,C}
    kind::Symbol
    graph::G
    options::O
    statistics::S
    canong::C
    m::Int
    lab0::Vector{Cint}
    ptn0::Vector{Cint}
    lab::Vector{Cint}
    ptn::Vector{Cint}
    orbits::Vector{Cint}
end

function NativeRun(kind, graph, options, statistics, canong, m, colors)
    lab0, ptn0 = NautyGraphs.vertexlabels2labptn(colors)
    return NativeRun(
        kind,
        graph,
        options,
        statistics,
        canong,
        m,
        lab0,
        ptn0,
        similar(lab0),
        similar(ptn0),
        zeros(Cint, length(lab0)),
    )
end

function (run::NativeRun)()
    copyto!(run.lab, run.lab0)
    copyto!(run.ptn, run.ptn0)
    if run.kind === :dense
        n = length(run.lab)
        @ccall NATIVE_NAUTY.densenauty(
            run.graph::Ptr{UInt64},
            run.lab::Ptr{Cint},
            run.ptn::Ptr{Cint},
            run.orbits::Ptr{Cint},
            run.options::Ref{NautyGraphs.NautyOptions},
            run.statistics::Ref{NautyGraphs.NautyStatistics},
            run.m::Cint,
            n::Cint,
            run.canong::Ptr{UInt64},
        )::Cvoid
    elseif run.kind === :sparse
        @ccall NATIVE_NAUTY.sparsenauty(
            run.graph.graph::Ref{NativeSparseGraph},
            run.lab::Ptr{Cint},
            run.ptn::Ptr{Cint},
            run.orbits::Ptr{Cint},
            run.options::Ref{NautyGraphs.NautyOptions},
            run.statistics::Ref{NautyGraphs.NautyStatistics},
            run.canong.graph::Ref{NativeSparseGraph},
        )::Cvoid
    else
        @ccall NATIVE_NAUTY.Traces(
            run.graph.graph::Ref{NativeSparseGraph},
            run.lab::Ptr{Cint},
            run.ptn::Ptr{Cint},
            run.orbits::Ptr{Cint},
            run.options::Ref{NativeTracesOptions},
            run.statistics::Ref{NativeTracesStatistics},
            run.canong.graph::Ref{NativeSparseGraph},
        )::Cvoid
    end
    return nothing
end

function native_group_order(run::NativeRun)
    run()
    return run.statistics.grpsize1 * 10.0^run.statistics.grpsize2
end

# Every native configuration valid for the graph: Traces and undirected mode only for
# undirected graphs without loops.
function native_runs(nauty::NautyGraphs.DenseNautyGraph, edges, colors)
    n = length(colors)
    words = nauty.graphset.words
    m = nauty.graphset.m
    adjacency = [Int[] for _ in 1:n]
    for (source, target) in unique(edges)
        push!(adjacency[source], target)
    end
    foreach(sort!, adjacency)
    undirected = Set(edges) == Set(reverse.(edges)) && all(s != t for (s, t) in edges)
    dense(digraph) = NativeRun(
        :dense,
        words,
        native_options(:dense, digraph),
        NautyGraphs.NautyStatistics(),
        similar(words),
        m,
        colors,
    )
    sparse(digraph) = NativeRun(
        :sparse,
        NativeSparse(adjacency),
        native_options(:sparse, digraph),
        NautyGraphs.NautyStatistics(),
        NativeSparse(n, length(edges)),
        0,
        colors,
    )
    runs = Pair{String,NativeRun}[
        "dense, directed" => dense(true), "sparse, directed" => sparse(true)
    ]
    if undirected
        traces = NativeRun(
            :traces,
            NativeSparse(adjacency),
            NativeTracesOptions(1, 0, 0, 0, 0, 78, C_NULL, 0, 0, C_NULL, C_NULL, C_NULL, 0),
            NativeTracesStatistics(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
            NativeSparse(n, length(edges)),
            0,
            colors,
        )
        push!(runs, "dense" => dense(false), "sparse" => sparse(false), "Traces" => traces)
    end
    return runs
end
