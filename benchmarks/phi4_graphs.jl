import GraphCombinations as GC

function phi_4_theory!(SUITE)
    p2 = GC.DegreeHistogram([2, 0, 0, 2])
    p3 = GC.DegreeHistogram([2, 0, 0, 3])
    p4 = GC.DegreeHistogram([2, 0, 0, 4])
    p5 = GC.DegreeHistogram([2, 0, 0, 5])
    SUITE["Feynman graph generation"]["2 loops"]["production"] = @benchmarkable GC.generate_graphs(
        $p2; connectivity=GC.Connected
    ) seconds = 1.0 samples = 50
    SUITE["Feynman graph generation"]["3 loops"]["production"] = @benchmarkable GC.generate_graphs(
        $p3; connectivity=GC.Connected
    ) seconds = 1.0 samples = 50
    SUITE["Feynman graph generation"]["4 loops"]["production"] = @benchmarkable GC.generate_graphs(
        $p4; connectivity=GC.Connected
    ) seconds = 1.0 samples = 30
    SUITE["Feynman graph generation"]["5 loops"]["production"] = @benchmarkable GC.generate_graphs(
        $p5; connectivity=GC.Connected
    ) seconds = 1.5 samples = 20 evals = 1

    return nothing
end
