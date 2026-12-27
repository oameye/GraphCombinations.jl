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
    isomorphism(g, h), isomorphism!(ws, g, h)
    out_iso = Vector{Int}(undef, num_vertices(g))
    isomorphism!(out_iso, ws, g, h)
    G = automorphism_group(g)
    group_order(G), group_order(Int, G), orbits(G), generators(G)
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
        symmetry_factor(p, r)
    end
    combinatoric_factor(p)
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

# --- Lattice clusters and subgraph embeddings ---

for lat in (
    square_lattice(),
    triangular_lattice(),
    honeycomb_lattice(),
    honeycomb_lattice(; kitaev=true),
    kagome_lattice(),
    cubic_lattice(),
)
    show(devnull, lat)
    lat == lat, hash(lat)
    ball, roots = build_lattice_ball(lat, 2)
    enumerate_clusters(ball, 2; roots=roots, mode=:site)
end

custom_lat = PeriodicLattice(2, [(1, 2, (0, 0), 1), (1, 2, (1, 0), 2)])
build_lattice_ball(custom_lat, 1)

sq_site = enumerate_clusters(square_lattice(), 4; mode=:site, threads=false)
enumerate_clusters(square_lattice(), 4; mode=:site, threads=true)
sq_bond = enumerate_clusters(square_lattice(), 3; mode=:bond, threads=false)
enumerate_clusters(square_lattice(), 3; mode=:bond, threads=true)
show(devnull, first(sq_site))
first(sq_site) == first(sq_site), hash(first(sq_site))

M_site = nlce_embedding_matrix(sq_site; induced=true)
nlce_subcluster_weights(sq_site; induced=true)
nlce_subcluster_weights(M_site, Float64[Float64(c.lattice_constant) for c in sq_site])
M_bond = nlce_embedding_matrix(sq_bond; induced=false)
nlce_subcluster_weights(sq_bond; induced=false)

p_simple = ColoredGraph(3, [1 => 2, 2 => 3])
h_simple = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1, 1 => 3])
count_embeddings(p_simple, h_simple; induced=true)
count_embeddings(p_simple, h_simple; induced=false)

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
# --- PermutationBSGS and Butler-Portugal double-coset canonicalization ---

g_c6 = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
G_aut = automorphism_group(g_c6)
B_aut = bsgs(G_aut)
show(devnull, B_aut)
group_order(B_aut), group_order(Int, B_aut), has_trivial_automorphisms(B_aut)
base_points(B_aut), orbit(B_aut, 1), orbits(B_aut)
collect(1:6) in B_aut
stabilizer(B_aut, 1), stabilizer(B_aut, [1, 2])
setwise_pair_stabilizer(B_aut, 1, 2)
rand(B_aut)
rng_trim = Random.MersenneTwister(1)
rand(rng_trim, B_aut)
buf_trim = Vector{Int}(undef, 6)
Random.rand!(rng_trim, buf_trim, B_aut)
Random.rand!(buf_trim, B_aut)
project_invariant(G_aut, Float64[1, 2, 3, 4, 5, 6])
project_invariant(B_aut, ComplexF64[1 + 0im, 2, 3, 4, 5, 6])
project_invariant(G_aut, reshape(Float64.(1:36), 6, 6))
project_invariant(B_aut, reshape(ComplexF64.(1:36), 6, 6))

B_riem = bsgs(
    4, [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]]; known_order=8, signs=[-1, -1, 1]
)
B_unk = bsgs(4, [[2, 1, 3, 4], [1, 2, 4, 3]]; signs=[-1, -1])
D_sym = DummySymmetry([(1, 2), (3, 4)])
D_asym = DummySymmetry([(1, 2)]; antisymmetric=true)
D_dir = DummySymmetry([(1, 2), (3, 4)], [1, 1], [false], [false])
D_empty = DummySymmetry()
show(devnull, D_sym)
double_coset_canonicalize(B_riem, D_sym, [1, 3, 2, 4])
double_coset_canonicalize(B_riem, D_empty, [2, 1, 3, 4])
double_coset_canonicalize(B_unk, D_asym, [1, 2, 3, 4])
double_coset_canonicalize(B_unk, D_dir, [1, 3, 2, 4])
# --- Physics pruning, fermion loops, and diagram calculus ---

scratch = PruningScratch()
constraints = GraphConstraints(;
    connectivity=Connected,
    max_multiplicity=4,
    allow_loops=true,
    tadpole_free=false,
    irreducibility=TwoPI,
    min_girth=0,
    max_degree=8,
)
for graphs in (undirected, directed), g in graphs
    symmetry_factor(g)
    is_tadpole_free(g), is_tadpole_free(scratch, g)
    is_1pi(g), is_1pi(scratch, g)
    is_2pi(g), is_2pi(scratch, g)
    satisfies_constraints(g, constraints), satisfies_constraints(scratch, g, constraints)
    cut_edges(g)
    nickel_index(g)
end

g_calc = ColoredGraph([1, 1], [1 => 2, 1 => 2, 1 => 2, 1 => 2])
g_legs = attach_legs(g_calc, [(1, 2), (2, 3)])
amputate(g_legs, [3, 4])
functional_derivative(
    [(g_calc, big(1) // symmetry_factor(g_calc))]; symmetry_convention=:real
)
functional_derivative(
    [(g_calc, big(1) // symmetry_factor(g_calc))]; symmetry_convention=:complex
)
functional_derivative([(ColoredDiGraph([1, 1], [1 => 2, 2 => 1]), big(1) // 2)])

p_fermion = PortMatching(ones(Int, 2, 1), ones(Int, 2, 1))
generate_graphs(p_fermion, AnyConnectivity, FermionLoopTransport(big(2)))
generate_graphs(p_fermion, AnyConnectivity, FermionLoopTransport(2.0, trues(1, 1)))
count_fermion_loops(ColoredDiGraph(2, [1 => 2, 2 => 1]))
count_fermion_loops(ColoredDiGraph(2, [1 => 2, 2 => 1]); edge_colors=[1])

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

foreach_graph(_ -> nothing, histogram, Connected)
foreach_graph(_ -> nothing, first(sequences), AnyConnectivity)
foreach_graph(_ -> nothing, first(matchings), Connected)
foreach_graph(_ -> nothing, signed, Connected, GC.MatchingSigns(signed))

# --- Dynamic canonicalization and lazy canonical cache ---

for g_dyn in (
    ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1]),
    ColoredDiGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
)
    st = DynamicCanonicalState(g_dyn)
    show(devnull, st)
    current_graph(st)
    canonicalize!(st)
    canonical_form(st)
    G_dyn = automorphism_group(st)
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
cache_stats(cache_u)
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
canonical_generate(r -> (ccp_count[] += 1), ccp_hist, Connected)
canonical_generate(r -> (ccp_count[] += 1), ccp_seq, Connected; irreducibility=OnePI)
canonical_generate(r -> (ccp_count[] += 1), ccp_hist, Connected; constraints=constraints)
canonical_generate(r -> (ccp_count[] += 1), ccp_hist, Connected; threads=true)
canonical_generate(r -> (ccp_count[] += 1), ccp_hist, Connected; shard=(0, 3))
canonical_generate(r -> (ccp_count[] += 1), ccp_port, Connected)
canonical_generate(r -> (ccp_count[] += 1), ccp_port, Connected, GC.MatchingSigns(ccp_port))
canonical_generate(
    r -> (ccp_count[] += 1), ccp_port, Connected, FermionLoopTransport(big(2))
)
canonical_generate(
    r -> (ccp_count[] += 1), ccp_port, Connected, GC.PrunedMultiplicities(TrimNoLoops())
)
generate_graphs(ccp_hist, Connected; irreducibility=TwoPI, threads=false)
generate_graphs(ccp_hist, Connected; irreducibility=TwoPI, threads=true)
generate_graphs(ccp_hist, Connected; tadpole_free=true, shard=(0, 2))
generate_graphs(ccp_port, Connected; constraints=constraints, threads=true, shard=(0, 2))
