import GraphCombinations as GC

function native_connectivity!(SUITE)
    # 3-regular prism graph on 64 vertices (3-edge-connected)
    prism64 = GC.ColoredGraph(
        64,
        vcat(
            [i => mod1(i + 1, 32) for i in 1:32],
            [(32 + i) => (32 + mod1(i + 1, 32)) for i in 1:32],
            [i => (32 + i) for i in 1:32],
        ),
    )

    SUITE["Connectivity"]["prism64"]["is_bridge_free"] = @benchmarkable GC.is_bridge_free(
        $prism64
    ) seconds = 0.8 samples = 60
    SUITE["Connectivity"]["prism64"]["is_2edge_connected"] = @benchmarkable GC.is_2edge_connected(
        $prism64
    ) seconds = 0.8 samples = 60
    SUITE["Connectivity"]["prism64"]["is_3edge_connected"] = @benchmarkable GC.is_3edge_connected(
        $prism64
    ) seconds = 0.8 samples = 60

    return nothing
end
