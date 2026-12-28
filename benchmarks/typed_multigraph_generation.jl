import GraphCombinations as GC

function typed_multigraph_generation!(SUITE)
    problem5 = GC.DegreeSequence(fill(2, 5))
    identity_group6 = GC.DegreeSequence(fill(2, 6), collect(1:6))
    bipartite8 = GC.DegreeSequence(fill(2, 8), vcat(fill(1, 4), fill(2, 4)), Bool[0 1; 1 0])
    fixed_species6 = GC.DegreeSequence(
        [1, 1, 3, 3, 3, 3], [1, 2, 3, 3, 4, 4], Bool[0 1 1 0; 1 0 0 1; 1 0 1 1; 0 1 1 1]
    )
    colored6 = GC.DegreeSequence(fill(2, 6), [1, 1, 1, 2, 2, 2])

    SUITE["Typed multigraph generation"]["Generate: loopless n5"]["production"] = @benchmarkable GC.generate_graphs(
        $problem5; connectivity=GC.Connected, allow_loops=false
    ) seconds = 1.0 samples = 50
    SUITE["Typed multigraph generation"]["Generate: identity group n6"]["production"] = @benchmarkable GC.generate_graphs(
        $identity_group6; connectivity=GC.Connected, allow_loops=false
    ) seconds = 1.0 samples = 50
    SUITE["Typed multigraph generation"]["Generate: bipartite n8"]["production"] = @benchmarkable GC.generate_graphs(
        $bipartite8; connectivity=GC.Connected
    ) seconds = 1.0 samples = 50
    SUITE["Typed multigraph generation"]["Generate: fixed species n6"]["production"] = @benchmarkable GC.generate_graphs(
        $fixed_species6; connectivity=GC.Connected, allow_loops=false
    ) seconds = 1.0 samples = 50
    SUITE["Typed multigraph generation"]["Generate: colored n6"]["production"] = @benchmarkable GC.generate_graphs(
        $colored6; connectivity=GC.Connected
    ) seconds = 1.0 samples = 50

    return nothing
end
