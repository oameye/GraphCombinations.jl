include(joinpath(@__DIR__, "..", "test", "hard_corpus_fixtures.jl"))

const _HARD_CORPUS_KEEP = Set([
    "hypercube-5", "directed-c7x4", "cycle-31", "asymmetric-24", "k6-6", "triangular-6"
])

function directed_hard_corpus!(SUITE)
    for (name, digraph, _) in hard_corpus()
        name in _HARD_CORPUS_KEEP || continue
        ws = GC.CanonicalizationWorkspace()
        GC.canonicalize!(ws, digraph)
        SUITE["Directed hard corpus"][name]["public"] = @benchmarkable GC.canonicalize!(
            $ws, $digraph
        ) seconds = 0.8 samples = 50
    end
    return nothing
end
