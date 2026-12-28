import GraphCombinations as GC

function _paired_color_digraph(num_cells::Int)
    edges = Pair{Int,Int}[]
    for cell in 1:num_cells
        next_cell = mod1(cell + 1, num_cells)
        for source in (2 * cell - 1, 2 * cell), target in (2 * next_cell - 1, 2 * next_cell)
            push!(edges, source => target)
        end
    end
    return GC.ColoredDiGraph(repeat(collect(1:num_cells); inner=2), edges)
end

function directed_canonicalization!(SUITE)
    ws = GC.CanonicalizationWorkspace()
    fixtures = (
        (
            "loops and multiplicity",
            GC.ColoredDiGraph(
                Int[1, 1, 1, 2],
                [1 => 1, 1 => 2, 1 => 2, 2 => 3, 2 => 3, 3 => 1, 4 => 4, 4 => 1],
            ),
        ),
        (
            "disconnected colored",
            GC.ColoredDiGraph(Int[1, 1, 1, 1, 2], [1 => 2, 2 => 1, 3 => 4, 4 => 3, 5 => 5]),
        ),
        ("many small unresolved cells", _paired_color_digraph(6)),
        (
            "directed cycle n=16",
            GC.ColoredDiGraph(ones(Int, 16), [i => mod1(i + 1, 16) for i in 1:16]),
        ),
    )

    for (name, digraph) in fixtures
        GC.canonicalize!(ws, digraph)
        SUITE["Directed canonicalization"][name]["public warmed"] = @benchmarkable GC.canonicalize!(
            $ws, $digraph
        ) seconds = 0.8 samples = 60
    end

    return nothing
end
