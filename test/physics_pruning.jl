using Test
using GraphCombinations
import GraphCombinations as GC

# Independent brute-force oracle for 1-edge and 2-edge cuts on an undirected multigraph.
function _brute_connected(n::Int, edges::Vector{Tuple{Int,Int}}, skip1::Int=0, skip2::Int=0)
    n <= 1 && return true
    adj = [Int[] for _ in 1:n]
    for (idx, (u, v)) in enumerate(edges)
        (idx == skip1 || idx == skip2) && continue
        u == v && continue
        push!(adj[u], v)
        push!(adj[v], u)
    end
    seen = falses(n)
    seen[1] = true
    stack = [1]
    count = 1
    while !isempty(stack)
        u = pop!(stack)
        for v in adj[u]
            if !seen[v]
                seen[v] = true
                count += 1
                push!(stack, v)
            end
        end
    end
    return count == n
end

function _brute_internal_1pi(g::GC.ColoredMultigraph, ext::Vector{Int})
    n = num_vertices(g)
    all_edges = [(u, v) for (u, v, _) in expanded_edges(g)]
    _brute_connected(n, all_edges) || return false
    deg = zeros(Int, n)
    for (u, v) in all_edges
        deg[u] += 1
        deg[v] += 1
    end
    ext_set = Set(ext)
    kept = [v for v in 1:n if !(v in ext_set && deg[v] == 1)]
    length(kept) <= 1 && return true
    idx_map = Dict(v => i for (i, v) in enumerate(kept))
    int_edges = Tuple{Int,Int}[]
    for (u, v) in all_edges
        haskey(idx_map, u) && haskey(idx_map, v) || continue
        push!(int_edges, (idx_map[u], idx_map[v]))
    end
    m = length(kept)
    _brute_connected(m, int_edges) || return false
    for i in eachindex(int_edges)
        _brute_connected(m, int_edges, i) || return false
    end
    return true
end

function _brute_internal_2pi(g::GC.ColoredMultigraph, ext::Vector{Int})
    _brute_internal_1pi(g, ext) || return false
    n = num_vertices(g)
    all_edges = [(u, v) for (u, v, _) in expanded_edges(g)]
    deg = zeros(Int, n)
    for (u, v) in all_edges
        deg[u] += 1
        deg[v] += 1
    end
    ext_set = Set(ext)
    stubs = Set(v for v in ext if deg[v] == 1)
    attached = Set(v for v in ext if deg[v] != 1)
    for (u, v) in all_edges
        if u in stubs && !(v in stubs)
            push!(attached, v)
        elseif v in stubs && !(u in stubs)
            push!(attached, u)
        end
    end
    vmap = Dict{Int,Int}()
    m = 0
    if !isempty(attached)
        m = 1
        for v in 1:n
            v in stubs && continue
            if v in attached
                vmap[v] = 1
            else
                m += 1
                vmap[v] = m
            end
        end
    else
        for v in 1:n
            v in stubs && continue
            m += 1
            vmap[v] = m
        end
    end
    m <= 1 && return true
    edges = Tuple{Int,Int}[]
    for (u, v) in all_edges
        haskey(vmap, u) && haskey(vmap, v) || continue
        u2, v2 = vmap[u], vmap[v]
        u2 == v2 && continue
        push!(edges, (u2, v2))
    end
    _brute_connected(m, edges) || return false
    for i in eachindex(edges)
        _brute_connected(m, edges, i) || return false
        for j in (i + 1):length(edges)
            _brute_connected(m, edges, i, j) || return false
        end
    end
    return true
end

@testset "symmetry_factor and combinatoric_factor" begin
    # Direct ColoredGraph and ColoredDiGraph symmetry factors
    fig8 = ColoredGraph([1], [1 => 1, 1 => 1])
    @test symmetry_factor(fig8) == 8
    basketball = ColoredGraph([1, 1], [1 => 2, 1 => 2, 1 => 2, 1 => 2])
    @test symmetry_factor(basketball) == 48
    double_scoop = ColoredGraph([1, 1], [1 => 1, 1 => 2, 1 => 2, 2 => 2])
    @test symmetry_factor(double_scoop) == 16
    sunset = ColoredGraph([1, 2, 3, 3], [1 => 3, 2 => 4, 3 => 4, 3 => 4, 3 => 4])
    @test symmetry_factor(sunset) == 6

    # Directed loops carry no 2^m factor
    dir_loop2 = ColoredDiGraph([1], [1 => 1, 1 => 1])
    @test symmetry_factor(dir_loop2) == 2
    dir_cycle = ColoredDiGraph([1, 1], [1 => 2, 2 => 1])
    @test symmetry_factor(dir_cycle) == 2
    dir_multi = ColoredDiGraph([1, 1], [1 => 2, 1 => 2, 2 => 1, 2 => 1])
    @test symmetry_factor(dir_multi) == 8

    # Agreement with DegreeHistogram / DegreeSequence
    for p in (
        DegreeHistogram([2, 0, 0, 1]),
        DegreeHistogram([2, 0, 0, 2]),
        DegreeHistogram([0, 0, 0, 3]),
        DegreeSequence([3, 3, 2, 2, 2]),
        DegreeSequence([2, 2, 2, 2], [1, 1, 2, 2], Bool[0 1; 1 0]),
    )
        for conn in (Connected, AnyConnectivity)
            for r in generate_graphs(p, conn)
                @test symmetry_factor(r.graph) == symmetry_factor(p, r)
                @test symmetry_factor(p, r) * r.weight == combinatoric_factor(p)
            end
        end
    end

    # Exact identity symmetry_factor(p, r) * r.weight == combinatoric_factor(p) for PortMatching
    port_problems = (
        PortMatching(ones(Int, 2, 1), ones(Int, 2, 1)),
        PortMatching(ones(Int, 3, 1), ones(Int, 3, 1)),
        PortMatching(reshape([2, 0], 2, 1), reshape([0, 2], 2, 1), [1, 1]),
        PortMatching(reshape([1, 2, 0], 3, 1), reshape([0, 0, 3], 3, 1), [1, 1, 2]),
        PortMatching([2 0; 0 2; 1 1], [1 1; 1 1; 1 1], [1, 1, 2]),
        PortMatching([2 0; 0 2; 1 1], [1 1; 1 1; 1 1], [1, 1, 2], Bool[1 0; 0 1]),
        PortMatching([1 1; 1 1], [1 1; 1 1], [1, 1], Bool[1 0; 0 1]),
        PortMatching(ones(Int, 3, 1), ones(Int, 3, 1), [1, 1, 1], AllPairs(), falses(1, 1)),
        PortMatching(zeros(Int, 2, 1), zeros(Int, 2, 1), [1, 1]),
    )
    for p in port_problems
        cf = combinatoric_factor(p)
        for conn in (Connected, AnyConnectivity)
            for r in generate_graphs(p, conn)
                @test symmetry_factor(p, r) == symmetry_factor(r.graph)
                @test symmetry_factor(p, r) * r.weight == cf
            end
        end
    end
end

@testset "phi-four vacuum and 2-point irreducibility" begin
    # Vacuum phi^4 at 2, 3, 4, 5 loops (V = 1, 2, 3, 4)
    expected_vac_2pi = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2)
    expected_vac_1pi = Dict(1 => 1, 2 => 2, 3 => 4, 4 => 10)
    scratch = PruningScratch()
    for V in 1:4
        p = DegreeHistogram([0, 0, 0, V])
        results = generate_graphs(p, Connected)
        n_1pi = 0
        n_2pi = 0
        for r in results
            g = r.graph
            b1 = is_1pi(scratch, g)
            b2 = is_2pi(scratch, g)
            @test b1 == is_1pi(g) == _brute_internal_1pi(g, Int[])
            @test b2 == is_2pi(g) == _brute_internal_2pi(g, Int[])
            @test b2 <= b1
            n_1pi += Int(b1)
            n_2pi += Int(b2)
        end
        @test n_1pi == expected_vac_1pi[V]
        @test n_2pi == expected_vac_2pi[V]
    end

    # 2-point phi^4 self-energy at 1, 2, 3, 4 loops (V = 1, 2, 3, 4)
    expected_se_1pi = Dict(1 => 1, 2 => 2, 3 => 5, 4 => 18)
    expected_se_2pi = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 3)
    for V in 1:4
        p = DegreeHistogram([2, 0, 0, V])
        results = generate_graphs(p, Connected)
        n_1pi = 0
        n_2pi = 0
        for r in results
            g = r.graph
            b1 = is_1pi(scratch, g; external_vertices=[1, 2])
            b2 = is_2pi(scratch, g; external_vertices=[1, 2])
            @test b1 == _brute_internal_1pi(g, [1, 2])
            @test b2 == _brute_internal_2pi(g, [1, 2])
            @test b2 <= b1
            n_1pi += Int(b1)
            n_2pi += Int(b2)
        end
        @test n_1pi == expected_se_1pi[V]
        @test n_2pi == expected_se_2pi[V]
    end

    # Tadpole-free checks: 1PR chain without self-loops is tadpole-free, tadpole lobe is not
    chain_1pr = ColoredGraph(
        [1, 2, 3, 3, 3, 3], [1 => 3, 3 => 4, 3 => 4, 4 => 5, 5 => 6, 5 => 6, 6 => 2]
    )
    @test is_tadpole_free(chain_1pr; external_vertices=[1, 2])
    @test !is_1pi(chain_1pr; external_vertices=[1, 2])
    @test !is_tadpole_free(chain_1pr) # Vacuum view: bridge 4--5 is a tadpole

    tadpole_lobe = ColoredGraph(
        [1, 2, 3, 3, 3], [1 => 3, 2 => 3, 3 => 4, 4 => 5, 4 => 5, 4 => 5]
    )
    @test !is_tadpole_free(tadpole_lobe; external_vertices=[1, 2])
    @test !is_1pi(tadpole_lobe; external_vertices=[1, 2])

    # Snowman has self-loop -> 1PI but NOT tadpole-free and NOT 2PI
    snowman = ColoredGraph([1, 2, 3, 3], [1 => 3, 2 => 3, 3 => 4, 3 => 4, 4 => 4])
    @test is_1pi(snowman; external_vertices=[1, 2])
    @test !is_tadpole_free(snowman; external_vertices=[1, 2])
    @test !is_2pi(snowman; external_vertices=[1, 2])

    # True Type-2 2-edge cut: two double-edged triangles joined by 2 single edges (no Type-1 cut)
    type2_cut = ColoredGraph(
        6,
        [
            1 => 2,
            1 => 2,
            2 => 3,
            2 => 3,
            3 => 1,
            3 => 1,
            4 => 5,
            4 => 5,
            5 => 6,
            5 => 6,
            6 => 4,
            6 => 4,
            2 => 4,
            3 => 5,
        ],
    )
    @test is_1pi(type2_cut)
    @test !is_2pi(type2_cut)
    @test _brute_internal_2pi(type2_cut, Int[]) == false

    # Adding a 3rd bridge between the two triangles makes it 2PI!
    type2_fixed = ColoredGraph(
        6,
        [
            1 => 2,
            1 => 2,
            2 => 3,
            2 => 3,
            3 => 1,
            3 => 1,
            4 => 5,
            4 => 5,
            5 => 6,
            5 => 6,
            6 => 4,
            6 => 4,
            2 => 4,
            3 => 5,
            1 => 6,
        ],
    )
    @test is_2pi(type2_fixed)
    @test _brute_internal_2pi(type2_fixed, Int[]) == true

    # Directed multigraphs with opposite edges and multiple colors
    dir_2edge = ColoredDiGraph([1, 1], [(1, 2, 1), (2, 1, 2)])
    @test is_1pi(dir_2edge)
    @test !is_2pi(dir_2edge)
    dir_3edge = ColoredDiGraph([1, 1], [(1, 2, 1), (2, 1, 2), (1, 2, 2)])
    @test is_2pi(dir_3edge)
end

@testset "GraphConstraints and zero-allocation PruningScratch" begin
    k4 = ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4, 2 => 3, 2 => 4, 3 => 4])
    c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
    fig8 = ColoredGraph([1], [1 => 1, 1 => 1])

    @test satisfies_constraints(k4, GraphConstraints(; irreducibility=TwoPI, min_girth=3))
    @test !satisfies_constraints(k4, GraphConstraints(; min_girth=4))
    @test satisfies_constraints(c4, GraphConstraints(; irreducibility=OnePI, min_girth=4))
    @test !satisfies_constraints(c4, GraphConstraints(; irreducibility=TwoPI))
    @test !satisfies_constraints(fig8, GraphConstraints(; allow_loops=false))
    @test !satisfies_constraints(fig8, GraphConstraints(; max_multiplicity=1))
    @test !satisfies_constraints(k4, GraphConstraints(; max_degree=2))
    @test satisfies_constraints(k4, GraphConstraints(; max_degree=3))

    @test_throws ArgumentError GraphConstraints(; max_multiplicity=-1)
    @test_throws ArgumentError GraphConstraints(; min_girth=-1)
    @test_throws ArgumentError GraphConstraints(; max_degree=-1)

    # Zero-allocation reuse of PruningScratch after warmup
    scratch = PruningScratch()
    constraints = GraphConstraints(;
        irreducibility=TwoPI, tadpole_free=true, min_girth=3, max_degree=4
    )
    is_tadpole_free(scratch, k4)
    is_1pi(scratch, k4)
    is_2pi(scratch, k4)
    satisfies_constraints(scratch, k4, constraints)
    @test (@allocated is_tadpole_free(scratch, k4)) == 0
    @test (@allocated is_1pi(scratch, k4)) == 0
    @test (@allocated is_2pi(scratch, k4)) == 0
    @test (@allocated satisfies_constraints(scratch, k4, constraints)) == 0
end

@testset "monotone partial-state pruning helpers" begin
    scratch = PruningScratch()

    # Exact agreement on complete graphs (remaining_degrees == 0)
    for V in 1:3
        for p in (DegreeHistogram([0, 0, 0, V]), DegreeHistogram([2, 0, 0, V]))
            ext = p == DegreeHistogram([2, 0, 0, V]) ? [1, 2] : Int[]
            for r in generate_graphs(p, AnyConnectivity)
                g = r.graph
                zeros_rem = zeros(Int, num_vertices(g))
                @test GC._prune_partial_connectivity(scratch, g, zeros_rem) ==
                    !GC._is_weakly_connected!(scratch, g)
                @test GC._prune_partial_1pi(scratch, g, zeros_rem; external_vertices=ext) ==
                    !is_1pi(g; external_vertices=ext)
                @test GC._prune_partial_2pi(scratch, g, zeros_rem; external_vertices=ext) ==
                    !is_2pi(g; external_vertices=ext)
            end
        end
    end

    # Soundness: never prune any partial subgraph of a valid 1PI / 2PI graph
    for (p, ext) in (
        (DegreeHistogram([0, 0, 0, 3]), Int[]),
        (DegreeHistogram([2, 0, 0, 2]), [1, 2]),
        (DegreeHistogram([2, 0, 0, 3]), [1, 2]),
    )
        for r in generate_graphs(p, Connected)
            g = r.graph
            g_1pi = is_1pi(g; external_vertices=ext)
            g_2pi = is_2pi(g; external_vertices=ext)
            edges = expanded_edges(g)
            n = num_vertices(g)
            full_deg = zeros(Int, n)
            for (u, v, _) in edges
                full_deg[u] += 1
                full_deg[v] += 1
            end
            # Check every prefix of edges as a partial state
            for k in 0:length(edges)
                partial = ColoredGraph(vertex_colors(g), edges[1:k])
                rem = copy(full_deg)
                for i in 1:k
                    u, v, _ = edges[i]
                    rem[u] -= 1
                    rem[v] -= 1
                end
                @test !GC._prune_partial_connectivity(scratch, partial, rem)
                g_1pi && @test !GC._prune_partial_1pi(
                    scratch, partial, rem; external_vertices=ext
                )
                g_2pi && @test !GC._prune_partial_2pi(
                    scratch, partial, rem; external_vertices=ext
                )
            end
        end
    end

    # Infeasible partial states ARE pruned
    # 1. Closed disconnected component
    g_disc = ColoredGraph(4, [1 => 2])
    @test GC._prune_partial_connectivity(scratch, g_disc, [0, 0, 2, 2])
    # 2. Insufficient edge budget to connect 3 components (only 1 edge left)
    @test GC._prune_partial_connectivity(scratch, g_disc, [0, 1, 1, 0])
    # 3. Eswaran-Tarjan budget: 2 isolated blocks with only 1 remaining edge cannot be 1PI
    @test GC._prune_partial_1pi(scratch, ColoredGraph(2, Tuple{Int,Int}[]), [1, 1])
    # 4. Closed 2-edge cut cannot be repaired to 2PI even with open vertices elsewhere
    g_bad2pi = ColoredGraph(4, [1 => 2, 1 => 2, 2 => 3, 2 => 4, 3 => 4])
    @test GC._prune_partial_2pi(scratch, g_bad2pi, [0, 0, 2, 2])
end
