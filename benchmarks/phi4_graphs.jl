function phi_4_theory!(SUITE)
    vertices2 = [2, 0, 0, 2]
    vertices3 = [2, 0, 0, 3]
    SUITE["Feynman graph generation"]["2 loops"]["production"] = @benchmarkable allgraphs(
        $vertices2
    ) seconds = 10
    SUITE["Feynman graph generation"]["3 loops"]["production"] = @benchmarkable allgraphs(
        $vertices3
    ) seconds = 10

    return nothing
end
