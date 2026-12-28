import GraphCombinations as GC

function colored_port_matching(order::Int)
    num_vertices = order + 2
    vertex_colors = vcat([1, 2], fill(3, order))
    source_ports = zeros(Int, num_vertices, 1)
    target_ports = zeros(Int, num_vertices, 1)
    source_ports[1, 1] = 1
    target_ports[2, 1] = 1
    for vertex in 3:num_vertices
        source_ports[vertex, 1] = 2
        target_ports[vertex, 1] = 2
    end

    allowed = trues(3, 1, 3, 1)
    allowed[1, 1, 2, 1] = false
    return GC.PortMatching(source_ports, target_ports, vertex_colors, allowed)
end

function colored_port_generation!(SUITE)
    order4 = colored_port_matching(4)
    order5 = colored_port_matching(5)

    SUITE["Colored port generation"]["order 4"]["production"] = @benchmarkable GC.generate_graphs(
        $order4; connectivity=GC.AnyConnectivity
    ) seconds = 1.0 samples = 50
    SUITE["Colored port generation"]["order 5"]["production"] = @benchmarkable GC.generate_graphs(
        $order5; connectivity=GC.AnyConnectivity
    ) seconds = 1.5 samples = 20 evals = 1

    return nothing
end
