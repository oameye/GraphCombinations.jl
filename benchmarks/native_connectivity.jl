import GraphCombinations as GC

function native_connectivity!(SUITE)
    connected = Pair{Int,Int}[
        1 => 3,
        2 => 4,
        3 => 4,
        3 => 5,
        3 => 6,
        4 => 5,
        4 => 7,
        5 => 6,
        5 => 7,
        6 => 7,
        6 => 7,
    ]
    disconnected = Pair{Int,Int}[1 => 2, 1 => 2, 3 => 4, 4 => 5, 5 => 6, 6 => 7]
    num_vertices = 7

    # 3-regular prism graph on 64 vertices (3-edge-connected)
    prism64 = GC.ColoredGraph(
        64,
        vcat(
            [i => mod1(i + 1, 32) for i in 1:32],
            [(32 + i) => (32 + mod1(i + 1, 32)) for i in 1:32],
            [i => (32 + i) for i in 1:32],
        ),
    )

    SUITE["Connectivity"]["connected"]["native"] = @benchmarkable GC._is_connected_graph_rep(
        $connected, $num_vertices
    ) seconds = 0.8 samples = 60
    SUITE["Connectivity"]["disconnected"]["native"] = @benchmarkable GC._is_connected_graph_rep(
        $disconnected, $num_vertices
    ) seconds = 0.8 samples = 60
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
