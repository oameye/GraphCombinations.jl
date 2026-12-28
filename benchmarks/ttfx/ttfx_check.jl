# First-use workload for the TTFX pull-request check (`julia-actions/julia-ttfx-check`).
# Runs after `using GraphCombinations` and covers the core public user paths:
# undirected and directed canonicalization, automorphism groups, 128-bit hashing,
# isomorphism checks, GraphBuilder, BSGS, dynamic canonicalization, and graph generation.

using GraphCombinations

let
    ws = CanonicalizationWorkspace()
    g_u = ColoredGraph(
        20, vcat([i => mod1(i + 1, 20) for i in 1:20], [1 => 6, 3 => 12, 7 => 16])
    )
    g_d = ColoredDiGraph(
        20, vcat([i => mod1(i + 1, 20) for i in 1:20], [1 => 6, 3 => 12, 7 => 16])
    )
    for g in (g_u, g_d)
        c = canonicalize!(ws, g)
        canonical_form(g, c)
        automorphism_group!(ws, g)
        canonicalize_with_group!(ws, g)
        canonical_hash128!(ws, g)
        is_isomorphic!(ws, g, g)
    end

    b = GraphBuilder{ColoredGraph}()
    for i in 1:12
        push_vertex!(b, mod(i, 2))
    end
    for i in 1:12
        push!(b, (i, mod1(i + 1, 12), 1))
    end
    canonicalize!(ws, b)
    canonical_hash128!(ws, b)

    B = bsgs(8, [[2, 1, 3, 4, 5, 6, 7, 8], [2, 3, 4, 5, 6, 7, 8, 1]])
    group_order(B)

    st = DynamicCanonicalState(g_u)
    insert_edge!(st, 2, 11)
    canonicalize!(st)
    remove_edge!(st, 2, 11)
    canonicalize!(st)

    generate_graphs(SimpleGraphs(5))
end
