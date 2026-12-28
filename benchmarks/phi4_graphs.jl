import GraphCombinations as GC

function phi_4_theory!(SUITE)
    vertices2 = [2, 0, 0, 2]
    vertices3 = [2, 0, 0, 3]
    vertices4 = [2, 0, 0, 4]
    vertices5 = [2, 0, 0, 5]
    SUITE["Feynman graph generation"]["2 loops"]["production"] = @benchmarkable allgraphs(
        $vertices2
    ) seconds = 1.0 samples = 50
    SUITE["Feynman graph generation"]["3 loops"]["production"] = @benchmarkable allgraphs(
        $vertices3
    ) seconds = 1.0 samples = 50
    SUITE["Feynman graph generation"]["4 loops"]["row-reduced"] = @benchmarkable GC._allgraphs_row_reduced(
        $vertices4
    ) seconds = 1.0 samples = 30
    SUITE["Feynman graph generation"]["5 loops"]["row-reduced"] = @benchmarkable GC._allgraphs_row_reduced(
        $vertices5
    ) seconds = 1.5 samples = 20 evals = 1

    return nothing
end
