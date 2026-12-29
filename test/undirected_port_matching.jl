using Test
using GraphCombinations
import GraphCombinations as GC
using Random: Xoshiro

# Brute-force labeled half-edge matching oracle for UndirectedPortMatching.
function brute_force_undirected_ports(
    p::UndirectedPortMatching;
    connectivity::Connectivity=AnyConnectivity,
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    boundary_vertices=GC.AutoBoundary(),
    keep_fn=(_, _) -> true,
    signed_ports::Vector{NTuple{2,Int}}=NTuple{2,Int}[],
)
    ports = vertex_ports(p)
    colors = vertex_colors(p)
    allowed = allowed_pairs(p)
    loops = allowed_loops(p)
    n, np = size(ports)

    # Expand all half-edges into labeled slots (v, port_color)
    slots = NTuple{2,Int}[]
    for v in 1:n, pc in 1:np, _ in 1:ports[v, pc]
        push!(slots, (v, pc))
    end
    total = length(slots)
    out = Dict{ColoredDiGraph,BigInt}()
    isodd(total) && return out

    # Build signed slot indices if signed_ports is non-empty
    has_signs = !isempty(signed_ports)
    signed_index = Dict{NTuple{2,Int},Int}()
    if has_signs
        for (idx, cell) in enumerate(signed_ports)
            haskey(signed_index, cell) && error("duplicate signed port in oracle")
            signed_index[cell] = idx
        end
    end

    # Resolve boundary vertices for constraints
    spec = GC.build_mixed_port_spec(
        p, constraints, GC.has_nontrivial_constraints(constraints), boundary_vertices
    )
    bnd = spec.boundary_vertices
    scratch = PruningScratch()

    used = falses(total)
    edges = GC.ColoredPortEdge[]
    rem_ports = copy(ports)

    function rec(start_i::Int)
        i = start_i
        while i <= total && used[i]
            i += 1
        end
        if i > total
            g_di = ColoredDiGraph(p, edges)
            if connectivity == Connected && !GC.weakly_connected(g_di)
                return nothing
            end
            if GC.has_nontrivial_constraints(constraints)
                # Build undirected underlying multigraph with exact multiplicities
                u_edges = NTuple{3,Int}[]
                for e in edges
                    u, v =
                        e.source <= e.target ? (e.source, e.target) : (e.target, e.source)
                    gamma = GC.undirected_port_pair_color(
                        np, e.source_port_color, e.target_port_color
                    )
                    push!(u_edges, (u, v, gamma))
                end
                g_u = ColoredGraph(colors, u_edges)
                satisfies_constraints(scratch, g_u, constraints; boundary_vertices=bnd) ||
                    return nothing
            end
            sgn = 1
            if has_signs
                seq = Int[]
                for e in edges
                    k1 = (e.source, e.source_port_color)
                    k2 = (e.target, e.target_port_color)
                    if haskey(signed_index, k1)
                        push!(seq, signed_index[k1])
                        push!(seq, signed_index[k2])
                    end
                end
                inv_cnt = 0
                for a in eachindex(seq), b in (a + 1):lastindex(seq)
                    seq[b] < seq[a] && (inv_cnt += 1)
                end
                sgn = iseven(inv_cnt) ? 1 : -1
            end
            cg = canonical_form(g_di)
            out[cg] = get(out, cg, big(0)) + sgn
            return nothing
        end
        used[i] = true
        vi, pi = slots[i]
        for j in (i + 1):total
            used[j] && continue
            vj, pj = slots[j]
            ok = if vi == vj
                loops[colors[vi], pi, pj]
            else
                allowed[colors[vi], pi, colors[vj], pj]
            end
            ok || continue
            u, v, p1, p2 = if pi < pj
                (vi, vj, pi, pj)
            elseif pj < pi
                (vj, vi, pj, pi)
            else
                vi <= vj ? (vi, vj, pi, pj) : (vj, vi, pj, pi)
            end
            edge = GC.ColoredPortEdge(u, v, p1, p2)
            used[j] = true
            rem_ports[u, p1] -= 1
            rem_ports[v, p2] -= 1
            push!(edges, edge)
            if keep_fn(GC.UndirectedPortState(edges, rem_ports), edge)
                rec(i + 1)
            end
            pop!(edges)
            rem_ports[u, p1] += 1
            rem_ports[v, p2] += 1
            used[j] = false
        end
        used[i] = false
        return nothing
    end

    rec(1)
    filter!(kv -> !iszero(kv.second), out)
    return out
end

# Causal DAG pruning rule for Keldysh (c = odd, q = even)
struct TestCausalRule
    n::Int
end

@inline function test_causal_arc(e::GC.ColoredPortEdge)
    p1, p2 = e.source_port_color, e.target_port_color
    if isodd(p1) && p2 == p1 + 1
        return (e.source, e.target)
    elseif iseven(p1) && p2 == p1 - 1
        return (e.target, e.source)
    end
    return (0, 0)
end

function test_has_causal_cycle(edges, n::Int, added::GC.ColoredPortEdge)
    u, v = test_causal_arc(added)
    u == 0 && return false
    u == v && return true
    seen = falses(n)
    stack = Int[v]
    seen[v] = true
    while !isempty(stack)
        cur = pop!(stack)
        for e in edges
            a, b = test_causal_arc(e)
            a == cur || continue
            b == u && return true
            seen[b] && continue
            seen[b] = true
            push!(stack, b)
        end
    end
    return false
end

function GC.keep(r::TestCausalRule, state::GC.ColoredPortState, added::GC.ColoredPortEdge)
    return !test_has_causal_cycle(GC.port_edges(state), r.n, added)
end

function GC.keep(
    r::TestCausalRule, state::GC.UndirectedPortState, added::GC.ColoredPortEdge
)
    return !test_has_causal_cycle(GC.port_edges(state), r.n, added)
end

struct GeneralCausalFermion <: GC.AbstractTransport{BigInt}
    signs::GC.MatchingSigns
    rule::TestCausalRule
end
function GC.initial_weight(t::GeneralCausalFermion, raw, canon, w)
    return GC.initial_weight(t.signs, raw, canon, w)
end
function GC.transport_weight(t::GeneralCausalFermion, pw, m, e, raw, canon, w)
    return GC.transport_weight(t.signs, pw, m, e, raw, canon, w)
end
GC.keep(t::GeneralCausalFermion, state, added) = GC.keep(t.rule, state, added)

@testset "PrunedMatchingSigns on edge_ccp" begin
    # Keldysh spin-1/2 Hubbard 3rd-order retarded propagator
    allowed_keldysh = Bool[
        1 1 0 0
        1 0 0 0
        0 0 1 1
        0 0 1 0
    ]
    p_hubbard = PortMatching(
        [1 0 0 0; 0 0 0 0; 1 0 1 0; 1 0 1 0; 1 0 1 0],
        [0 0 0 0; 0 1 0 0; 0 1 1 0; 0 1 1 0; 1 0 0 1],
        [1, 2, 3, 3, 4],
        allowed_keldysh,
    )
    rule = TestCausalRule(5)
    fast = generate_graphs(
        p_hubbard; connectivity=Connected, transport=GC.PrunedMatchingSigns(p_hubbard, rule)
    )
    oracle = generate_graphs(
        p_hubbard;
        connectivity=Connected,
        transport=GeneralCausalFermion(GC.MatchingSigns(p_hubbard), rule),
    )
    @test [(r.graph, r.weight) for r in fast] == [(r.graph, r.weight) for r in oracle]
    @test length(fast) == 12

    # Threaded and sharded parity
    fast_threaded = generate_graphs(
        p_hubbard;
        connectivity=Connected,
        transport=GC.PrunedMatchingSigns(p_hubbard, rule),
        threads=true,
    )
    @test fast_threaded == fast
    sharded = vcat(
        [
            generate_graphs(
                p_hubbard;
                connectivity=Connected,
                transport=GC.PrunedMatchingSigns(p_hubbard, rule),
                shard=(r, 3),
            ) for r in 0:2
        ]...,
    )
    sort!(sharded; by=r -> r.graph)
    @test sharded == fast

    # With 1PI constraint (min_edge_connectivity=2)
    fast_1pi = generate_graphs(
        p_hubbard;
        min_edge_connectivity=2,
        transport=GC.PrunedMatchingSigns(p_hubbard, rule),
    )
    oracle_1pi = generate_graphs(
        p_hubbard;
        min_edge_connectivity=2,
        transport=GeneralCausalFermion(GC.MatchingSigns(p_hubbard), rule),
    )
    @test [(r.graph, r.weight) for r in fast_1pi] == [(r.graph, r.weight) for r in oracle_1pi]
end

@testset "UndirectedPortMatching vs brute-force oracle" begin
    # 1. Keldysh real phi^4 (port 1 = phi_c, port 2 = phi_q; allowed: (1,1)=K, (1,2)=R, (2,1)=A)
    allowed_phi4 = Bool[1 1; 1 0]
    # Order 2 propagator: 2 external legs (c, q) + 2 bulk vertices (c^3 q, c^3 q)
    p_phi4_2 = UndirectedPortMatching([1 0; 0 1; 3 1; 3 1], [1, 2, 3, 3], allowed_phi4)
    for conn in (AnyConnectivity, Connected)
        res = generate_graphs(p_phi4_2; connectivity=conn)
        ref = brute_force_undirected_ports(p_phi4_2; connectivity=conn)
        @test Dict(r.graph => r.weight for r in res) == ref
        cf = combinatoric_factor(p_phi4_2)
        for r in res
            @test symmetry_factor(p_phi4_2, r) * r.weight == cf
            @test canonical_form(ColoredDiGraph(p_phi4_2, r.port_edges)) == r.graph
        end
    end

    # With online causal pruning + 1PI (min_edge_connectivity=2)
    rule4 = TestCausalRule(4)
    for min_ec in (0, 2)
        c = GraphConstraints(; connectivity=Connected, min_edge_connectivity=min_ec)
        res = generate_graphs(p_phi4_2, c; transport=GC.PrunedMultiplicities(rule4))
        ref = brute_force_undirected_ports(
            p_phi4_2;
            connectivity=Connected,
            constraints=c,
            keep_fn=(st, e) -> GC.keep(rule4, st, e),
        )
        @test Dict(r.graph => r.weight for r in res) == ref
    end

    # Order 3 vacuum 2PI (min_edge_connectivity=3): 3 identical vertices c^3 q + c q^3
    p_vac = UndirectedPortMatching([3 1; 3 1; 1 3], [1, 1, 2], allowed_phi4)
    c_2pi = GraphConstraints(; connectivity=Connected, min_edge_connectivity=3)
    res_2pi = generate_graphs(p_vac, c_2pi)
    ref_2pi = brute_force_undirected_ports(p_vac; connectivity=Connected, constraints=c_2pi)
    @test Dict(r.graph => r.weight for r in res_2pi) == ref_2pi

    # 2. Random multi-port undirected/mixed problems
    rng = Xoshiro(42)
    for _ in 1:40
        nv = rand(rng, 2:4)
        np = rand(rng, 1:3)
        ports = rand(rng, 0:2, nv, np)
        isodd(sum(ports)) && (ports[1, 1] += 1)
        sum(ports) == 0 && continue
        sum(ports) > 10 && continue
        colors = [1; rand(rng, 1:2, nv - 1)]
        C = maximum(colors)
        allowed = falses(C, np, C, np)
        for c1 in 1:C, p1 in 1:np, c2 in 1:C, p2 in 1:np
            if (c1, p1) <= (c2, p2)
                v = rand(rng, Bool)
                allowed[c1, p1, c2, p2] = v
                allowed[c2, p2, c1, p1] = v
            end
        end
        loops = falses(C, np, np)
        for c in 1:C, p1 in 1:np, p2 in p1:np
            v = rand(rng, Bool)
            loops[c, p1, p2] = v
            loops[c, p2, p1] = v
        end
        p = UndirectedPortMatching(ports, colors, allowed, loops)
        for conn in (AnyConnectivity, Connected)
            res = generate_graphs(p; connectivity=conn)
            ref = brute_force_undirected_ports(p; connectivity=conn)
            @test Dict(r.graph => r.weight for r in res) == ref
        end
    end
end

@testset "PfaffianSigns and PrunedPfaffianSigns (Majorana & Mixed Boson-Fermion)" begin
    # 1. Mixed Boson + Fermion (Yukawa / Migdal-Eliashberg):
    #    port 1 = phi_c (boson), port 2 = phi_q (boson),
    #    port 3 = e_1 (fermion), port 4 = bar_e_1 (fermion),
    #    port 5 = e_2 (fermion), port 6 = bar_e_2 (fermion)
    allowed_yuk = falses(6, 6)
    allowed_yuk[1, 1] = true
    allowed_yuk[1, 2] = allowed_yuk[2, 1] = true
    allowed_yuk[3, 4] = allowed_yuk[4, 3] = true
    allowed_yuk[3, 6] = allowed_yuk[6, 3] = true
    allowed_yuk[5, 4] = allowed_yuk[4, 5] = true
    # 2 identical Yukawa vertices (each: 1 phi_c, 1 e_1, 1 bar_e_2) + 2 external fermion legs
    ports_yuk = [
        0 0 1 0 0 0  # ext 1: e_1
        0 0 0 0 0 1  # ext 2: bar_e_2
        1 0 1 0 0 1  # bulk 1: phi_c * e_1 * bar_e_2
        1 0 1 0 0 1  # bulk 2: phi_c * e_1 * bar_e_2
    ]
    # Note: e_1 pairs with bar_e_2 (ports 3 and 6); make both vertices have 1 e_1 and 1 bar_e_2
    ports_yuk = [
        0 0 1 0 0 0
        0 0 0 1 0 0
        1 0 1 1 0 0
        1 0 1 1 0 0
    ]
    p_yuk = UndirectedPortMatching(ports_yuk, [1, 2, 3, 3], allowed_yuk)
    signed_yuk = [(1, 3), (2, 4), (3, 3), (3, 4), (4, 3), (4, 4)]
    res_yuk = generate_graphs(
        p_yuk; connectivity=Connected, transport=GC.PfaffianSigns(signed_yuk)
    )
    ref_yuk = brute_force_undirected_ports(
        p_yuk; connectivity=Connected, signed_ports=signed_yuk
    )
    @test Dict(r.graph => r.weight for r in res_yuk) == ref_yuk
    @test !isempty(res_yuk)

    # 2. Pure Majorana (undirected symmetric fermionic pairings with possible reversal cancellation!)
    # 4 Majorana ports per vertex (e.g. 2 species chi_1, chi_2 x (c, q))
    allowed_maj = Bool[
        1 1 0 0
        1 0 0 0
        0 0 1 1
        0 0 1 0
    ]
    ports_maj = [
        1 0 0 0  # ext 1: chi1_c
        0 1 0 0  # ext 2: chi1_q
        1 1 1 1  # bulk 1
        1 1 1 1  # bulk 2
    ]
    p_maj = UndirectedPortMatching(ports_maj, [1, 2, 3, 3], allowed_maj)
    signed_maj = GC.port_cells(ports_maj)
    res_maj = generate_graphs(
        p_maj; connectivity=Connected, transport=GC.PfaffianSigns(signed_maj)
    )
    ref_maj = brute_force_undirected_ports(
        p_maj; connectivity=Connected, signed_ports=signed_maj
    )
    @test Dict(r.graph => r.weight for r in res_maj) == ref_maj

    # With causal pruning via PrunedPfaffianSigns
    rule_maj = TestCausalRule(4)
    res_maj_p = generate_graphs(
        p_maj;
        connectivity=Connected,
        transport=GC.PrunedPfaffianSigns(GC.PfaffianSigns(signed_maj), rule_maj),
    )
    ref_maj_p = brute_force_undirected_ports(
        p_maj;
        connectivity=Connected,
        keep_fn=(st, e) -> GC.keep(rule_maj, st, e),
        signed_ports=signed_maj,
    )
    @test Dict(r.graph => r.weight for r in res_maj_p) == ref_maj_p

    # Majorana vacuum graph with automorphism reversal cancellation (2 identical vertices, 2 ports each)
    ports_cancel = [1 1; 1 1]
    p_cancel = UndirectedPortMatching(ports_cancel, [1, 1], Bool[1 0; 0 1])
    res_cancel = generate_graphs(
        p_cancel; connectivity=Connected, transport=GC.PfaffianSigns(p_cancel)
    )
    ref_cancel = brute_force_undirected_ports(
        p_cancel; connectivity=Connected, signed_ports=GC.port_cells(ports_cancel)
    )
    @test Dict(r.graph => r.weight for r in res_cancel) == ref_cancel
end
