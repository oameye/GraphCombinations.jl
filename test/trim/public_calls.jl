# The calls TrimTrace records and compiles with --trim=safe (`make trim`). Every public entry
# point is called once for each argument type it is documented to take; the sizes of the
# problems are data and change no signature. A new public feature enters through a call below.
using GraphCombinations
import GraphCombinations as GC
using Random: Random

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
    canonical_hash128(g), canonical_hash128!(ws, g), canonical_hash128!(ws, g, c)
    canonical_permutation(c), canonical_rank(c, 1), has_trivial_automorphisms(c)
    group_order(c), group_order(Int, c)
    copy(canonicalize!(ws, g))
    is_isomorphic(g, h), is_isomorphic!(ws, g, h)
    isomorphism(g, h)
    out_iso = Vector{Int}(undef, num_vertices(g))
    isomorphism!(out_iso, ws, g, h)
    G = automorphism_group(g)
    group_degree(G), group_order(G), group_order(Int, G), orbits(G), generators(G)
    sparse_generators(G), num_generators(G)
    if num_generators(G) > 0
        p = generator(G, 1)
        p[1], GC.support_size(p), GC.support_domain(p), GC.support_images(p), copy(p)
    end
    copy(automorphism_group!(ws, g))
    cw, Gw = canonicalize_with_group!(ws, g)
    copy(cw), copy(Gw)
    canonicalize_with_group(g)
    vorbs = vertex_orbits(G)
    edge_orbits(g, G), edge_orbits(g)
    if !isempty(vorbs)
        restrict_to(G, first(vorbs); reindex=true)
        restrict_to(G, first(vorbs); reindex=false)
    end
end

let gu = first(undirected),
    gd = first(directed),
    out_mix = Vector{Int}(undef, num_vertices(gu))

    is_isomorphic(gu, gd), is_isomorphic(gd, gu)
    is_isomorphic!(ws, gu, gd), is_isomorphic!(ws, gd, gu)
    isomorphism(gu, gd), isomorphism(gd, gu)
    isomorphism!(out_mix, ws, gu, gd), isomorphism!(out_mix, ws, gd, gu)
end

# Direct public simple adjacency-list extension hooks
let adj_u = [[2, 3], [1, 3], [1, 2]],
    adj_d = [[2], [3], [1]],
    cols3 = [1, 2, 1],
    out3 = Vector{Int}(undef, 3)

    GC.run_simple_adjacency_list!(canonicalize!, ws, adj_u, 3, 3, Val(false))
    GC.run_simple_adjacency_list!(canonicalize!, ws, adj_u, 3, 3, cols3, Val(false))
    GC.run_simple_adjacency_list!(canonicalize!, ws, adj_d, 3, 3, Val(true))
    GC.run_simple_adjacency_list!(canonicalize!, ws, adj_d, 3, 3, cols3, Val(true))

    GC.run_pair_simple_adjacency_list!(
        is_isomorphic!, ws, adj_u, 3, 3, adj_u, 3, 3, Val(false)
    )
    GC.run_pair_simple_adjacency_list!(
        is_isomorphic!, ws, adj_u, 3, 3, cols3, adj_u, 3, 3, cols3, Val(false)
    )
    GC.run_pair_simple_adjacency_list!(
        is_isomorphic!, ws, adj_d, 3, 3, adj_d, 3, 3, Val(true)
    )
    GC.run_pair_simple_adjacency_list!(
        is_isomorphic!, ws, adj_d, 3, 3, cols3, adj_d, 3, 3, cols3, Val(true)
    )
    GC.run_pair_simple_adjacency_list!(
        (w, a, b) -> isomorphism!(out3, w, a, b), ws, adj_u, 3, 3, adj_u, 3, 3, Val(false)
    )
end

for G in (ColoredGraph, ColoredDiGraph)
    b = GraphBuilder{G}()
    push_vertex!(b), push_vertex!(b, 2)
    set_vertex_color!(b, 1, 2)
    push!(b, 1 => 2), push!(b, (2, 1)), push!(b, (1, 2, 3))
    num_vertices(b), num_edges(b), vertex_colors(b), vertex_color(b, 1)
    c = canonicalize(b)
    canonical_form(b, c), G(b)
    canonicalize!(ws, b)
    canonical_hash128(b), canonical_hash128!(ws, b), canonical_hash128!(ws, b, c)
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
    for r in generate_graphs(p; connectivity)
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
    for r in generate_graphs(p; connectivity)
        ColoredDiGraph(p, r.port_edges)
        symmetry_factor(p, r)
    end
    combinatoric_factor(p)
    generate_graphs(p; connectivity, transport=GC.Multiplicities())
    GC.generation_statistics(p; connectivity)
    GC.generation_statistics(p; connectivity, transport=GC.Multiplicities())
    vertex_colors(p), allowed_pairs(p), source_ports(p), target_ports(p)
end

struct TrimNoLoops end
GC.keep(::TrimNoLoops, state, edge) = edge.source != edge.target

struct TrimCustomTransport <: GC.AbstractTransport{Int} end
function GC.initial_weight(
    ::TrimCustomTransport, ::GC.ColoredPortState, ::GC.ColoredPortState, ::GC.PortRelabeling
)
    return 1
end
function GC.keep(
    ::TrimCustomTransport, state::GC.ColoredPortState, edge::GC.ColoredPortEdge
)
    return edge.source != edge.target
end
function GC.transport_weight(
    ::TrimCustomTransport,
    parent::Int,
    multiplicity::Int,
    ::GC.ColoredPortEdge,
    raw_state::GC.ColoredPortState,
    ::GC.ColoredPortState,
    witness::GC.PortRelabeling,
)
    _ = length(GC.port_edges(raw_state))
    _ = sum(GC.source_port_counts(raw_state))
    _ = sum(GC.target_port_counts(raw_state))
    p = canonical_permutation(witness)
    _ = canonical_rank(witness, first(p))
    return parent * multiplicity
end

signed = PortMatching([1 1; 1 0; 0 1], [1 0; 0 1; 1 1])
looped = PortMatching(ones(Int, 2, 1), ones(Int, 2, 1), [1, 1], AllPairs(), falses(1, 1))
for connectivity in (Connected, AnyConnectivity)
    generate_graphs(signed; connectivity, transport=GC.MatchingSigns(signed))
    GC.generation_statistics(
        signed;
        connectivity,
        transport=GC.MatchingSigns(
            [(1, 2), (3, 2), (1, 1), (2, 1)], [(3, 2), (1, 1), (3, 1), (2, 2)]
        ),
    )
    generate_graphs(looped; connectivity, transport=GC.PrunedMultiplicities(TrimNoLoops()))
    GC.generation_statistics(
        looped; connectivity, transport=GC.PrunedMultiplicities(TrimNoLoops())
    )
    generate_graphs(signed; connectivity, transport=TrimCustomTransport())
    foreach_graph(_ -> nothing, signed; connectivity, transport=TrimCustomTransport())
end
allowed_loops(looped), allowed_loops(signed)

# --- Subgraph embeddings ---

p_simple = ColoredGraph(3, [1 => 2, 2 => 3])
h_simple = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1, 1 => 3])
count_embeddings(p_simple, h_simple; induced=true)
count_embeddings(p_simple, h_simple; induced=false)
count_embeddings(p_simple, h_simple; induced=false, labeled=true)
has_embedding(p_simple, h_simple; induced=true)
find_embedding(p_simple, h_simple; induced=false, mandatory=[1 => 3], forbidden=[2 => 5])
foreach_embedding(m -> (length(m); nothing), p_simple, h_simple; max_matches=2)
has_embedding(
    p_simple,
    h_simple;
    induced=false,
    vertex_relation=(u, h) -> isodd(u) || isodd(h),
    edge_relation=(u, v, hu, hv) -> (u + v + hu + hv) >= 0,
    timeout=10.0,
)

p_colored = ColoredGraph([1, 2], [(1, 2, 1), (1, 2, 2)])
h_colored = ColoredGraph([1, 2, 2], [(1, 2, 1), (1, 2, 2), (1, 3, 1), (1, 3, 2), (1, 3, 2)])
count_embeddings(p_colored, h_colored; induced=true)
count_embeddings(p_colored, h_colored; induced=false)

p_dir = ColoredDiGraph(3, [1 => 2, 2 => 3])
h_dir = ColoredDiGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1, 1 => 3])
count_embeddings(p_dir, h_dir; induced=true)
count_embeddings(p_dir, h_dir; induced=false)

h_big = ColoredGraph(70, [i => mod1(i + 1, 70) for i in 1:70])
count_embeddings(p_simple, h_big; induced=true)
h_huge = ColoredGraph(135, [i => mod1(i + 1, 135) for i in 1:135])
count_embeddings(p_simple, h_huge; induced=true)

ews = EmbeddingWorkspace()
for pat in (
    EmbeddingPattern(p_simple; induced=true),
    EmbeddingPattern(p_simple; induced=false, labeled=true),
)
    show(devnull, pat)
    for host in (h_simple, h_big, h_huge)
        has_embedding(pat, host)
        has_embedding!(ews, pat, host)
        find_embedding(pat, host)
        out_emb = Vector{Int}(undef, num_vertices(p_simple))
        find_embedding!(out_emb, ews, pat, host)
        count_embeddings(pat, host)
        count_embeddings!(ews, pat, host)
        foreach_embedding(m -> (length(m); nothing), pat, host; max_matches=2)
        foreach_embedding!(ews, m -> (length(m); nothing), pat, host; max_matches=2)
    end
end
pat_colored = EmbeddingPattern(p_colored; induced=true)
has_embedding!(ews, pat_colored, h_colored)
pat_dir = EmbeddingPattern(p_dir; induced=true)
has_embedding!(ews, pat_dir, h_dir)
count_embeddings!(ews, pat_dir, h_dir)
# --- PermutationBSGS and Butler-Portugal double-coset canonicalization ---

g_c6 = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
G_aut = automorphism_group(g_c6)
B_aut = bsgs(G_aut)
show(devnull, B_aut)
group_degree(B_aut), has_character(B_aut), is_vanishing(B_aut)
group_order(B_aut), group_order(Int, B_aut), has_trivial_automorphisms(B_aut)
base_points(B_aut), orbit(B_aut, 1), orbits(B_aut), vertex_orbits(B_aut)
generators(B_aut), sparse_generators(B_aut), num_generators(B_aut)
if num_generators(B_aut) > 0
    pb = generator(B_aut, 1)
    pb[1], GC.support_size(pb), GC.support_domain(pb), GC.support_images(pb)
end
collect(1:6) in B_aut
stabilizer(B_aut, 1), stabilizer(B_aut, [1, 2])
setwise_pair_stabilizer(B_aut, 1, 2)
rand(B_aut)
rng_trim = Random.MersenneTwister(1)
rand(rng_trim, B_aut)
rand(B_aut, 3)
rand(rng_trim, B_aut, 3)
buf_trim = Vector{Int}(undef, 6)
Random.rand!(rng_trim, buf_trim, B_aut)
Random.rand!(buf_trim, B_aut)
GC.sample_permutation!(buf_trim, B_aut, k -> Random.rand(rng_trim, 1:k))
project_invariant(G_aut, Float64[1, 2, 3, 4, 5, 6])
project_invariant(B_aut, ComplexF64[1 + 0im, 2, 3, 4, 5, 6])
project_invariant(G_aut, reshape(Float64.(1:36), 6, 6))
project_invariant(B_aut, reshape(ComplexF64.(1:36), 6, 6))

B_riem = bsgs(
    4, [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]]; known_order=8, signs=[-1, -1, 1]
)
B_unk = bsgs(4, [[2, 1, 3, 4], [1, 2, 4, 3]]; signs=[-1, -1])
D_sym = PairSymmetry([(1, 2), (3, 4)])
D_sym_explicit = PairSymmetry([(1, 2)], SymmetricPair)
D_asym = PairSymmetry([(1, 2)], AntisymmetricPair)
D_dir = PairSymmetry([(1, 2), (3, 4)], [1, 1], [OrientedPair])
D_empty = PairSymmetry()
show(devnull, D_sym)
double_coset_canonicalize(B_riem, D_sym, [1, 3, 2, 4])
double_coset_canonicalize(B_riem, D_empty, [2, 1, 3, 4])
double_coset_canonicalize(B_unk, D_sym_explicit, [1, 2, 3, 4])
double_coset_canonicalize(B_unk, D_asym, [1, 2, 3, 4])
double_coset_canonicalize(B_unk, D_dir, [1, 3, 2, 4])
# --- Graph constraints and edge-connectivity predicates ---

scratch = PruningScratch()
constraints = GraphConstraints(;
    connectivity=Connected,
    max_multiplicity=4,
    allow_loops=true,
    bridge_free=false,
    min_edge_connectivity=3,
    min_girth=0,
    max_degree=8,
)
for graphs in (undirected, directed), g in graphs
    symmetry_factor(g)
    is_bridge_free(g), is_bridge_free(scratch, g)
    is_2edge_connected(g), is_2edge_connected(scratch, g)
    is_3edge_connected(g), is_3edge_connected(scratch, g)
    satisfies_constraints(g, constraints), satisfies_constraints(scratch, g, constraints)
end

# --- Vertex-augmentation simple, bipartite, and multigraph generation ---

simple_problems = (
    SimpleGraphs(4),
    SimpleGraphs(4; connectivity=AnyConnectivity, edges=0:4, min_girth=4),
    SimpleGraphs(
        4; colors=[1, 1, 2, 2], allowed=Bool[1 1; 1 0], min_degree=1, max_degree=3
    ),
    BipartiteGraphs(2, 3),
    BipartiteGraphs(2, 2; connectivity=AnyConnectivity, edges=0:4),
    SimpleGraphs(70; edges=0:1, connectivity=AnyConnectivity),
)
for p in simple_problems
    vertex_colors(p), allowed_pairs(p)
    generate_graphs(p)
    generate_graphs(p; shard=(0, 2))
    foreach_graph(_ -> nothing, p)
    foreach_graph(_ -> nothing, p; shard=(0, 2))
end

multigraph_problems = (
    Multigraphs(3; edges=2:3, max_multiplicity=2),
    Multigraphs(
        3; edges=0:2, max_multiplicity=2, allow_loops=true, connectivity=AnyConnectivity
    ),
    Multigraphs(3; colors=[1, 1, 2], allowed=Bool[0 1; 1 0], edges=2:3, max_multiplicity=2),
)
for p in multigraph_problems
    vertex_colors(p), allowed_pairs(p)
    generate_graphs(p)
    generate_graphs(p; shard=(0, 2))
    foreach_graph(_ -> nothing, p)
    foreach_graph(_ -> nothing, p; shard=(0, 2))
end

foreach_graph(_ -> nothing, histogram; connectivity=Connected)
foreach_graph(_ -> nothing, first(sequences); connectivity=AnyConnectivity)
foreach_graph(_ -> nothing, first(matchings); connectivity=Connected)
foreach_graph(
    _ -> nothing, signed; connectivity=Connected, transport=GC.MatchingSigns(signed)
)

# --- Dynamic canonicalization and lazy canonical cache ---

for g_dyn in (
    ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1]),
    ColoredDiGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
)
    st = DynamicCanonicalState(g_dyn)
    show(devnull, st)
    num_vertices(st), num_edges(st), vertex_colors(st), vertex_color(st, 1)
    current_graph(st)
    canonicalize!(st), canonicalize(st)
    canonical_form(st)
    automorphism_group!(st)
    G_dyn = automorphism_group(st)
    canonicalize_with_group!(st), canonicalize_with_group(st)
    B_dyn = bsgs(G_dyn)
    edge_stabilizer(B_dyn, 1, 2; directed=g_dyn isa ColoredDiGraph)
    equivalent_edge_orbit(st, 1, 2)
    symmetry_factor_ratio(st, 1, 3; add=true)
    symmetry_factor_ratio(st, 1, 2; add=false)
    mk = checkpoint!(st)
    insert_edge!(st, 1, 3, 2)
    set_vertex_color!(st, 1, 3)
    surviving_automorphisms(st)
    remove_edge!(st, 1, 3, 2)
    rollback!(st, mk)
    canonicalize!(st)
end

cache_u = CanonicalCache(ColoredGraph, Float64)
g_cu1 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
g_cu2 = relabel(g_cu1, [2, 3, 4, 1])
cache_u[g_cu1] = 1.5
haskey(cache_u, g_cu2)
cache_u[g_cu2]
get(cache_u, g_cu2, 0.0)
get(() -> 0.0, cache_u, g_cu2)
get!(cache_u, g_cu1, 2.0)
get!(() -> 3.0, cache_u, ColoredGraph(4, [1 => 2, 2 => 3]))
length(cache_u)
cs = cache_stats(cache_u)
show(devnull, cs)
show(devnull, cache_u)
empty!(cache_u)

cache_d = CanonicalCache{true,Int}()
g_cd1 = ColoredDiGraph(3, [1 => 2, 2 => 3, 3 => 1])
cache_d[g_cd1] = 7
haskey(cache_d, relabel(g_cd1, [2, 3, 1]))
cache_stats(cache_d)

# --- Canonical edge-augmentation streaming, constraints, threading, and sharding ---

ccp_hist = DegreeHistogram([2, 0, 0, 2])
ccp_seq = DegreeSequence([3, 3, 2, 2, 2], [1, 1, 2, 2, 2])
ccp_port = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
ccp_count = Ref(0)
foreach_graph(r -> (ccp_count[] += 1), ccp_hist; connectivity=Connected)
foreach_graph(r -> (ccp_count[] += 1), ccp_seq; min_edge_connectivity=2)
foreach_graph(r -> (ccp_count[] += 1), ccp_hist, constraints)
foreach_graph(r -> (ccp_count[] += 1), ccp_hist; threads=true)
foreach_graph(r -> (ccp_count[] += 1), ccp_hist; shard=(0, 3))
foreach_graph(r -> (ccp_count[] += 1), ccp_port)
foreach_graph(r -> (ccp_count[] += 1), ccp_port; transport=GC.MatchingSigns(ccp_port))
foreach_graph(
    r -> (ccp_count[] += 1), ccp_port; transport=GC.PrunedMultiplicities(TrimNoLoops())
)
foreach_graph(
    r -> (ccp_count[] += 1),
    ccp_port;
    transport=GC.PrunedMatchingSigns(ccp_port, TrimNoLoops()),
)
generate_graphs(ccp_hist; min_edge_connectivity=3, threads=false)
generate_graphs(ccp_hist; min_edge_connectivity=3, threads=true)
generate_graphs(ccp_hist; bridge_free=true, shard=(0, 2))
generate_graphs(ccp_port, constraints; threads=true, shard=(0, 2))

ccp_uport = UndirectedPortMatching([1 0; 0 1; 3 1], [1, 2, 3], Bool[1 1; 1 0])
ccp_uport_loops = UndirectedPortMatching(
    [1 0; 0 1; 3 1], [1, 2, 3], Bool[1 1; 1 0], Bool[1 0; 0 0]
)
vertex_colors(ccp_uport), vertex_ports(ccp_uport)
allowed_pairs(ccp_uport), allowed_loops(ccp_uport), allowed_loops(ccp_uport_loops)
combinatoric_factor(ccp_uport)
for r in generate_graphs(ccp_uport; connectivity=Connected)
    ColoredDiGraph(ccp_uport, r.port_edges)
    symmetry_factor(ccp_uport, r)
end
foreach_graph(
    r -> (ccp_count[] += 1),
    ccp_uport;
    connectivity=Connected,
    transport=GC.PrunedMultiplicities(TrimNoLoops()),
)
ccp_maj = UndirectedPortMatching([1 1; 1 1], [1, 1], Bool[1 1; 1 0])
generate_graphs(ccp_maj; connectivity=Connected, transport=GC.PfaffianSigns(ccp_maj))
generate_graphs(
    ccp_maj;
    connectivity=Connected,
    transport=GC.PrunedPfaffianSigns(ccp_maj, TrimNoLoops()),
)
generate_graphs(ccp_uport, constraints; threads=true, shard=(0, 2))
show(devnull, constraints)
GraphConstraints(Connected; min_edge_connectivity=2)

# --- BSGS iteration, conjugation/relabeling, and orbit representatives ---

g_c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
G_c4 = automorphism_group(g_c4)
B_c4 = bsgs(G_c4)
isempty(B_c4)
perm_sum = Ref(0)
for p in B_c4
    perm_sum[] += p[1]
end
foreach_permutation(p -> (perm_sum[] += p[1]; nothing), B_c4)
foreach_permutation(p -> (perm_sum[] += p[1]; nothing), G_c4)
conjugate(G_c4, [2, 3, 4, 1])
conjugate(B_c4, [2, 3, 4, 1])
relabel(G_c4, [2, 3, 4, 1])
relabel(B_c4, [2, 3, 4, 1])
orbit_representatives(B_c4, 2)
orbit_representatives(B_c4, 2; ordered=true)
orbit_representatives(G_c4, 2)
orbit_representatives(G_c4, 2; ordered=true)
foreach_orbit_representative(s -> (perm_sum[] += s[1]; nothing), B_c4, 2)
foreach_orbit_representative(t -> (perm_sum[] += t[1]; nothing), B_c4, 2; ordered=true)

# --- Forbidden-subgraph SimpleGraphs, EdgeColoredGraphs, and SimpleDiGraphs ---

k3_forb = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1])
c4_forb = EmbeddingPattern(g_c4; induced=false)
generate_graphs(SimpleGraphs(5; connectivity=AnyConnectivity, forbidden=(k3_forb, c4_forb)))
generate_graphs(BipartiteGraphs(2, 3; forbidden=[g_c4]))
for p_gen in (
    EdgeColoredGraphs(4, 2; edges=4:6, connectivity=AnyConnectivity),
    EdgeColoredGraphs(
        4, 2; edges=4:6, connectivity=AnyConnectivity, edge_color_symmetry=true
    ),
    SimpleDiGraphs(3; connectivity=AnyConnectivity),
    OrientedGraphs(4; connectivity=Connected),
    Tournaments(5),
)
    generate_graphs(p_gen)
    generate_graphs(p_gen; shard=(0, 2))
    foreach_graph(_ -> nothing, p_gen)
end
