# Compare the production GC routes with Nauty on the hard corpus (provenance: #203).
# Run with `julia --project=benchmarks/nauty benchmarks/nauty/nauty_comparison.jl`.
# Nauty is a benchmark reference only; GraphCombinations does not depend on it.

using BenchmarkTools
using GraphCombinations
using GraphCombinations:
    canonical_automorphism_order,
    canonicalize_directed_components!,
    canonicalize_directed_simple!,
    DirectedCanonicalizationBuffer,
    DirectedComponentCanonicalizationWorkspace,
    DirectedGCGraph,
    DirectedSimpleCanonicalizationWorkspace
using Graphs: Graphs
using NautyGraphs: NautyGraphs

include(joinpath(@__DIR__, "..", "..", "test", "hard_corpus_fixtures.jl"))
include(joinpath(@__DIR__, "native_nauty.jl"))

const Recursive = GraphCombinations.DirectedRecursive

function nauty_graph(graph::DirectedGCGraph, colors::Vector{Int})
    n = graph.num_vertices
    nauty = NautyGraphs.NautyDiGraph(n; vertex_labels=colors)
    for source in 1:n, target in 1:n
        multiplicity = graph.multiplicities[(source - 1) * n + target]
        multiplicity <= 1 || error("Nauty comparison supports simple graphs only")
        isone(multiplicity) && Graphs.add_edge!(nauty, source, target)
    end
    return nauty
end

# Prepared dense Nauty call with preallocated buffers: the C-kernel lower bound, without the
# Julia wrapper allocations. Uses NautyGraphs internals, hence the 0.7 compat bound.
struct PreparedNauty{G,O,S,C,L,P,R}
    graph::G
    options::O
    statistics::S
    canong::C
    lab0::L
    ptn0::P
    lab::L
    ptn::P
    orbits::R
end

function PreparedNauty(graph::NautyGraphs.DenseNautyGraph)
    lab0, ptn0 = NautyGraphs.vertexlabels2labptn(NautyGraphs.labels(graph))
    canong = NautyGraphs.Graphset{NautyGraphs.wordtype(graph)}(
        graph.graphset.n, graph.graphset.m
    )
    return PreparedNauty(
        graph,
        NautyGraphs.default_options(graph),
        NautyGraphs.NautyStatistics(),
        canong,
        lab0,
        ptn0,
        similar(lab0),
        similar(ptn0),
        zeros(Cint, Graphs.nv(graph)),
    )
end

function run_prepared!(prepared::PreparedNauty)
    copyto!(prepared.lab, prepared.lab0)
    copyto!(prepared.ptn, prepared.ptn0)
    fill!(prepared.orbits, 0)
    NautyGraphs._ccall_nauty(
        prepared.graph,
        prepared.lab,
        prepared.ptn,
        prepared.orbits,
        prepared.options,
        prepared.statistics,
        prepared.canong,
    )
    return nothing
end

function gc_routes(n::Int)
    return (
        levelwise=(
            canonicalize_directed_simple!, DirectedSimpleCanonicalizationWorkspace(n)
        ),
        recursive=(
            Recursive.canonicalize_recursive_stabilizers!,
            Recursive.PackedRecursiveStabilizerWorkspace(n),
        ),
        components=(
            canonicalize_directed_components!,
            DirectedComponentCanonicalizationWorkspace(n, Val(:recursive)),
        ),
    )
end

microseconds(seconds) = round(1e6 * seconds; digits=2)

function compare(name, graph, colors)
    n = graph.num_vertices
    buffer = DirectedCanonicalizationBuffer(n)
    times = Dict{Symbol,Float64}()
    order = 0
    for (route, (canonicalize!, workspace)) in pairs(gc_routes(n))
        canonicalize!(buffer, workspace, graph, colors)
        order = canonical_automorphism_order(buffer)
        times[route] = @belapsed $canonicalize!($buffer, $workspace, $graph, $colors) seconds =
            1
    end
    nauty = nauty_graph(graph, colors)
    _, automorphisms = NautyGraphs.nauty(nauty)
    round(Int, automorphisms.n) == order ||
        error("Nauty and GC disagree on |Aut| for $name")
    nauty_full = @belapsed NautyGraphs.nauty($nauty) seconds = 1
    prepared = PreparedNauty(nauty)
    nauty_prepared = @belapsed run_prepared!($prepared) seconds = 1
    best = minimum(values(times))
    native = ""
    if !isempty(NATIVE_NAUTY)
        edges = [
            source => target for source in 1:n for
            target in 1:n if isone(graph.multiplicities[(source - 1) * n + target])
        ]
        runs = native_runs(nauty, edges, colors)
        native_times = map(runs) do (label, run)
            round(Int, native_group_order(run)) == order ||
                error("native nauty ($label) and GC disagree on |Aut| for $name")
            return label => @belapsed $run() seconds = 1
        end
        label, fastest = native_times[argmin(last.(native_times))]
        native = string(
            "  best native nauty=",
            lpad(microseconds(fastest), 8),
            " (",
            label,
            ")",
            "  best GC / best native=",
            round(best / fastest; digits=2),
        )
    end
    println(
        rpad(name, 15),
        " n=",
        lpad(n, 2),
        "  levelwise=",
        lpad(microseconds(times[:levelwise]), 9),
        "  recursive=",
        lpad(microseconds(times[:recursive]), 9),
        "  components=",
        lpad(microseconds(times[:components]), 9),
        "  nauty=",
        lpad(microseconds(nauty_full), 8),
        "  nauty prepared=",
        lpad(microseconds(nauty_prepared), 8),
        "  best GC / nauty prepared=",
        round(best / nauty_prepared; digits=2),
        native,
    )
    return nothing
end

println(
    "times in microseconds; GC includes witness, inverse, |Aut| and the canonical image"
)
isempty(NATIVE_NAUTY) && println(
    "set NAUTY_LIB (build_native_nauty.sh) to compare with native nauty, sparsenauty and Traces",
)
for (name, graph, colors, _) in hard_corpus()
    compare(name, graph, colors)
end
