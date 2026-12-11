# The calls TrimTrace records and compiles with --trim=safe (`make trim`). Every public entry
# point is called once for each argument type it is documented to take; the sizes of the
# problems are data and change no signature. A new public feature enters through a call below.
using GraphCombinations
import GraphCombinations as GC

# --- Graphs ---

adjacency = [0 2 1 0; 2 0 0 1; 1 0 2 1; 0 1 1 0]
undirected = (
    ColoredGraph(adjacency),
    ColoredGraph(adjacency, [1, 1, 2, 2]),
    ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
    ColoredGraph([1, 2, 1, 2], [(1, 2), (2, 3), (3, 4), (4, 4)]),
    ColoredGraph([1, 2, 1, 2], [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 4, 1)]),
    ColoredGraph(70, [i => mod1(i + 1, 70) for i in 1:70]),
    ColoredGraph(9, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4, 7 => 8]),
)
directed = (
    ColoredDiGraph(adjacency),
    ColoredDiGraph([0 1 0; 0 0 1; 1 0 0], [1, 1, 1]),
    ColoredDiGraph(5, [(i, mod1(i + 1, 5), 1 + i % 2) for i in 1:5]),
    ColoredDiGraph([1, 2, 2], [1 => 2, 1 => 3, 2 => 2]),
    ColoredDiGraph(80, [i => mod1(i + 3, 80) for i in 1:80]),
)

ws = CanonicalizationWorkspace()
for graphs in (undirected, directed), g in graphs
    num_vertices(g), num_edges(g), vertex_colors(g), vertex_color(g, 1)
    edge_entries(g), expanded_edges(g), multiplicity(g, 1, 2), multiplicity(g, 1, 2, 1)
    h = relabel(g, collect(num_vertices(g):-1:1))
    g == h, isequal(g, h), isless(g, h), hash(g)
    show(devnull, g)
    show(devnull, MIME"text/plain"(), g)

    c = canonicalize(g)
    canonical_form(g), canonical_form(g, c)
    canonical_permutation(c), canonical_rank(c, 1), has_trivial_automorphisms(c)
    group_order(c), group_order(Int, c)
    copy(canonicalize!(ws, g))
    is_isomorphic(g, h), isomorphism(g, h)
    G = automorphism_group(g)
    group_order(G), group_order(Int, G), orbits(G), generators(G)
end

for G in (ColoredGraph, ColoredDiGraph)
    b = GraphBuilder{G}()
    push_vertex!(b), push_vertex!(b, 2)
    set_vertex_color!(b, 1, 2)
    push!(b, 1 => 2), push!(b, (2, 1)), push!(b, (1, 2, 3))
    c = canonicalize(b)
    canonical_form(b, c), G(b)
    canonicalize!(ws, b)
    empty!(b)
end

# --- Generation ---

histogram = DegreeHistogram([2, 0, 0, 2])
sequences = (
    DegreeSequence([3, 3, 2, 2, 2]),
    DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3]),
    DegreeSequence([2, 2, 2, 2], [1, 1, 2, 2], Bool[0 1; 1 0]),
    DegreeSequence([1, 1, 3, 3], [1, 2, 3, 3], AllPairs()),
)
for p in (histogram, sequences...), connectivity in (Connected, AnyConnectivity)
    for r in generate_graphs(p, connectivity)
        graph, weight = r
        symmetry_factor(p, r)
    end
    combinatoric_factor(p), total_degree(p)
    vertex_colors(p), vertex_degrees(p), allowed_pairs(p)
end
ColoredGraph(histogram, [1 => 3, 2 => 4, 3 => 4, 3 => 4, 3 => 4])
ColoredGraph(DegreeSequence([2, 2]), [(1, 2), (1, 2)])

matchings = (
    PortMatching(ones(Int, 3, 1), ones(Int, 3, 1)),
    PortMatching([2 0; 0 2; 1 1], [1 1; 1 1; 1 1], [1, 1, 2]),
    PortMatching([2 0; 0 2; 1 1], [1 1; 1 1; 1 1], [1, 1, 2], Bool[1 0; 0 1]),
    PortMatching([2 0; 0 2; 1 1], [1 1; 1 1; 1 1], [1, 2, 2], trues(2, 2, 2, 2)),
)
for p in matchings, connectivity in (Connected, AnyConnectivity)
    for r in generate_graphs(p, connectivity)
        ColoredDiGraph(p, r.port_edges)
    end
    generate_graphs(p, connectivity, GC.Multiplicities())
    GC.generation_statistics(p, connectivity)
    GC.generation_statistics(p, connectivity, GC.Multiplicities())
    vertex_colors(p), allowed_pairs(p), source_ports(p), target_ports(p)
end

struct TrimNoLoops end
GC.keep(::TrimNoLoops, state, edge) = edge.source != edge.target

signed = PortMatching([1 1; 1 0; 0 1], [1 0; 0 1; 1 1])
looped = PortMatching(ones(Int, 2, 1), ones(Int, 2, 1), [1, 1], AllPairs(), falses(1, 1))
for connectivity in (Connected, AnyConnectivity)
    generate_graphs(signed, connectivity, GC.MatchingSigns(signed))
    GC.generation_statistics(
        signed,
        connectivity,
        GC.MatchingSigns(
            [(1, 2), (3, 2), (1, 1), (2, 1)], [(3, 2), (1, 1), (3, 1), (2, 2)]
        ),
    )
    generate_graphs(looped, connectivity, GC.PrunedMultiplicities(TrimNoLoops()))
    GC.generation_statistics(looped, connectivity, GC.PrunedMultiplicities(TrimNoLoops()))
end
allowed_loops(looped), allowed_loops(signed)
