```@meta
EditURL = "../../../examples/keldysh_fermionic_diagrams.jl"
```

# 2PI Vacuum Diagrams, Diagram Calculus, and Causal Keldysh Fermions

This example demonstrates four workflows from many-body quantum field theory built directly
on top of `GraphCombinations.jl`'s pure graph-theory core:

1. Native in-flight 3-edge-connected (2PI) pruning via
   [`generate_graphs`](@ref)`(p, Connected; min_edge_connectivity=3)` and
   [`GraphConstraints`](@ref) for the Luttinger-Ward vacuum functional $\Phi[G]$
   [Luttinger1960, Cornwall1974](@cite) from two through six loops, serialized with a compact
   Nickel-index helper [Batkovich2014](@cite) over [`canonical_form`](@ref).
2. Symbolic diagram calculus: computing the skeleton self-energy $\Sigma[G] = 2 \delta\Phi/\delta G$
   and 2PI four-point kernel $\Gamma_{\text{2PI}}^{(4)}[G] = \delta\Sigma/\delta G$ directly
   from [`edge_orbits`](@ref) and [`symmetry_factor`](@ref).
3. Direct $(-N_f)^L$ fermion-loop weighting via a compact user-defined
   [`GraphCombinations.AbstractTransport`](@ref) and exact Grassmann parity cancellation via
   [`GraphCombinations.MatchingSigns`](@ref).
4. Online causal pruning of directed spin-$\frac{1}{2}$ Keldysh Hubbard diagrams through a
   custom [`GraphCombinations.AbstractTransport`](@ref).

````@example keldysh_fermionic_diagrams
using GraphCombinations
import GraphCombinations as GC
````

## 1. Native In-Flight 2PI Pruning for $\Phi[G]$ (2 to 6 Loops)

A vacuum diagram of $\phi^4$ theory with $k$ quartic interaction vertices has $2k$ edges
and $L = 2k - k + 1 = k + 1$ loops. It belongs to the 2-particle irreducible (2PI)
Luttinger-Ward functional $\Phi[G]$ [Luttinger1960, Cornwall1974](@cite) if it is
connected and cannot be disconnected by cutting any one or two propagators (3-edge-connected;
on a single vertex, the 2-loop figure-eight double tadpole is vacuously 3-edge-connected).

Instead of enumerating all connected diagrams and filtering afterwards, passing
`min_edge_connectivity=3` invokes McKay's edge-augmentation canonical construction path
[McKay1998](@cite) with sound monotone in-flight 3-edge-connectivity pruning. We serialize
each canonical topology with a short Nickel-index helper [Batkovich2014](@cite), verify
exact agreement against post-hoc [`satisfies_constraints`](@ref) filtering through 5 loops
($k = 1..4$), and extend to 6 loops ($k = 5$) in milliseconds.

````@example keldysh_fermionic_diagrams
function nickel_index(g::GC.ColoredMultigraph)
    canon = canonical_form(g)
    io = IOBuffer()
    g isa ColoredDiGraph && print(io, "d:")
    adj = [Int[] for _ in 1:num_vertices(canon)]
    for (u, v, _) in expanded_edges(canon)
        push!(adj[u], v - 1)
    end
    for nbrs in adj
        for v in nbrs
            print(io, v < 10 ? Char('0' + v) : Char('A' + v - 10))
        end
        print(io, '|')
    end
    return String(take!(io))
end

two_pi_constraints = GraphConstraints(; connectivity=Connected, min_edge_connectivity=3)
scratch = PruningScratch()

lw_table = NamedTuple[]
phi_terms_to_5loop = Tuple{ColoredGraph,Rational{BigInt}}[]

for k in 1:5
    p = DegreeHistogram([0, 0, 0, k])
    two_pi = generate_graphs(p, Connected; min_edge_connectivity=3)
    conn_count = if k <= 4
        conn = generate_graphs(p, Connected)
        post_filtered = filter(
            r -> satisfies_constraints(scratch, r.graph, two_pi_constraints), conn
        )
        @assert [(r.graph, r.weight) for r in two_pi] == [(r.graph, r.weight) for r in post_filtered]
        length(conn)
    else
        missing
    end
    sym_factors = sort!([symmetry_factor(p, r) for r in two_pi])
    nickels = [nickel_index(r.graph) for r in two_pi]
    if k <= 4
        for r in two_pi
            push!(phi_terms_to_5loop, (r.graph, 1 // symmetry_factor(p, r)))
        end
    end
    push!(
        lw_table,
        (;
            loops=k + 1,
            vertices=k,
            connected=conn_count,
            two_pi=length(two_pi),
            symmetry_factors=sym_factors,
            nickel_indices=nickels,
        ),
    )
end

@assert [row.two_pi for row in lw_table] == [1, 1, 1, 2, 4]
@assert [row.symmetry_factors for row in lw_table] == [BigInt[8], BigInt[48], BigInt[48], BigInt[32, 128], BigInt[16, 32, 120, 320]]
@assert lw_table[1].nickel_indices == ["00|"]
@assert lw_table[2].nickel_indices == ["1111||"]
lw_table
````

## 2. Symbolic Diagram Calculus: $\Phi[G] \to \Sigma[G] \to \Gamma_{\text{2PI}}^{(4)}[G]$

Differentiating the Luttinger-Ward functional $\Phi[G]$ with respect to the full propagator
$G$ produces the exact skeleton self-energy expansion $\Sigma[G] = 2 \delta\Phi/\delta G$,
and a second functional derivative produces the 2PI four-point Bethe-Salpeter kernel
$\Gamma_{\text{2PI}}^{(4)}[G] = \delta\Sigma/\delta G$.

Using [`edge_orbits`](@ref), [`canonical_form`](@ref), and [`symmetry_factor`](@ref), we
write a compact orbit-cutting functional derivative directly in user code:

````@example keldysh_fermionic_diagrams
function external_stubs(g::ColoredGraph)
    deg = zeros(Int, num_vertices(g))
    for (u, v, _) in expanded_edges(g)
        deg[u] += 1
        deg[v] += 1
    end
    cols = vertex_colors(g)
    return [v for v in 1:num_vertices(g) if deg[v] == 1 && count(==(cols[v]), cols) == 1]
end

function cut_one_edge_per_orbit(g::ColoredGraph; skip_vertices::Vector{Int}=Int[])
    n = num_vertices(g)
    skip = Set(skip_vertices)
    cmax = maximum(vertex_colors(g); init=0)
    new_cols = vcat(vertex_colors(g), [cmax + 1, cmax + 2])
    merged = Dict{ColoredGraph,Int}()
    for orb in edge_orbits(g)
        u, v, ec = first(orb)
        (u in skip || v in skip) && continue
        mult_orb = sum(multiplicity(g, a, b, c) for (a, b, c) in orb)
        base_edges = collect(expanded_edges(g))
        deleteat!(base_edges, findfirst(==((u, v, ec)), base_edges))
        orientations =
            u == v ? ((u, u, 2 * mult_orb),) : ((u, v, mult_orb), (v, u, mult_orb))
        for (a, b, m) in orientations
            cut_g = canonical_form(
                ColoredGraph(new_cols, vcat(base_edges, [(a, n + 1, ec), (b, n + 2, ec)]))
            )
            merged[cut_g] = get(merged, cut_g, 0) + m
        end
    end
    return sort!(collect(merged); by=first)
end

function functional_derivative(diagrams; factor::Rational{BigInt}=1 // 1)
    accum = Dict{ColoredGraph,Rational{BigInt}}()
    for (g, w) in diagrams
        for (g_cut, mult_orbit) in
            cut_one_edge_per_orbit(g; skip_vertices=external_stubs(g))
            accum[g_cut] = get(accum, g_cut, 0 // 1) + factor * w * (mult_orbit // 2)
        end
    end
    return sort!(collect(accum); by=first)
end
````

First we verify the exact orbit symmetry-factor identity
$M_{\text{orbit}} / S(g) = 1 / S(g_{\text{cut}})$ across every 2PI vacuum diagram up to
5 loops:

````@example keldysh_fermionic_diagrams
for (g, inv_S) in phi_terms_to_5loop
    for (g_cut, mult_orbit) in cut_one_edge_per_orbit(g)
        @assert mult_orbit * inv_S == 1 // symmetry_factor(g_cut)
    end
end
````

Now we chain `functional_derivative` directly from $\Phi[G]$ to $\Sigma[G]$ (`factor = 2`
for real scalar fields) and then to $\Gamma_{\text{2PI}}^{(4)}[G]$ (`factor = 1`). Every
self-energy diagram obtained by cutting one propagator of a 3-edge-connected vacuum graph
is guaranteed to be 2-edge-connected (1PI, [`is_2edge_connected`](@ref)), and those without
self-loops are also [`is_bridge_free`](@ref):

````@example keldysh_fermionic_diagrams
sigma_terms = functional_derivative(phi_terms_to_5loop; factor=big(2) // 1)
@assert all(
    is_2edge_connected(scratch, g; boundary_vertices=external_stubs(g)) for
    (g, _) in sigma_terms
)
@assert is_bridge_free(
    scratch, sigma_terms[2][1]; boundary_vertices=external_stubs(sigma_terms[2][1])
)

# Check exact 1-loop tadpole (w = 1/2) and 2-loop sunset (w = 1/6) self-energy weights:
sigma_by_vertices = Dict{Int,Vector{Rational{BigInt}}}()
for (g, w) in sigma_terms
    n_int = num_vertices(g) - 2
    push!(get!(Vector{Rational{BigInt}}, sigma_by_vertices, n_int), w)
end
@assert sort!(sigma_by_vertices[1]) == Rational{BigInt}[1 // 2]
@assert sort!(sigma_by_vertices[2]) == Rational{BigInt}[1 // 6]
@assert sort!(sigma_by_vertices[3]) == Rational{BigInt}[1 // 4]

# Second functional derivative on the 1-to-3-vertex self-energy diagrams -> 2PI 4-point kernel:
sigma_low = filter(pair -> num_vertices(pair[1]) <= 5, sigma_terms)
gamma4_terms = functional_derivative(sigma_low; factor=big(1) // 1)

(;
    phi_vacuum_diagrams=length(phi_terms_to_5loop),
    sigma_skeleton_diagrams=length(sigma_terms),
    sigma_weights_by_order=sort!(collect(pairs(sigma_by_vertices)); by=first),
    gamma4_2pi_diagrams=length(gamma4_terms),
    gamma4_weights=sort!([w for (_, w) in gamma4_terms]),
)
````

## 3. Fermion Loop Weighting via `AbstractTransport` and Parity Cancellation

Downstream physics packages can attach $(-N_f)^L$ closed fermion-loop weights directly
during port-matching generation by subtyping [`GraphCombinations.AbstractTransport`](@ref).
Each time a newly added directed edge closes a cycle in the partial matching,
`transport_weight` multiplies the accumulated weight by $-N_f$:

````@example keldysh_fermionic_diagrams
struct FermionLoopTransport <: GC.AbstractTransport{BigInt}
    nf::BigInt
end

function closes_directed_cycle(edges, added::GC.ColoredPortEdge)
    added.source == added.target && return true
    cur = added.target
    for _ in 1:(length(edges) - 1)
        idx = findfirst(e -> e.source == cur, view(edges, 1:(length(edges) - 1)))
        idx === nothing && return false
        cur = edges[idx].target
        cur == added.source && return true
    end
    return false
end

function GC.transport_weight(
    t::FermionLoopTransport, parent_weight::BigInt, mult::Int, added, raw_child, _, _
)
    w = parent_weight * mult
    return closes_directed_cycle(GC.port_edges(raw_child), added) ? (-t.nf) * w : w
end

function count_directed_cycles(g::ColoredDiGraph)
    next_v = zeros(Int, num_vertices(g))
    for (u, v, _) in expanded_edges(g)
        next_v[u] = v
    end
    seen = zeros(Int, num_vertices(g))
    loops = 0
    for s in 1:num_vertices(g)
        (seen[s] != 0 || next_v[s] == 0) && continue
        cur = s
        while cur != 0 && seen[cur] == 0
            seen[cur] = s
            cur = next_v[cur]
        end
        cur != 0 && seen[cur] == s && (loops += 1)
    end
    return loops
end
````

Consider a 3-vertex vacuum problem where every vertex has one outgoing and one incoming
fermion port (`nf = 2` for spin-$\frac{1}{2}$). Comparing `FermionLoopTransport(BigInt(2))`
against [`GraphCombinations.Multiplicities`](@ref) verifies exact $(-N_f)^L$ weighting on
every topology:

````@example keldysh_fermionic_diagrams
p_loops = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
nf = BigInt(2)
loop_plain = generate_graphs(p_loops, AnyConnectivity)
loop_weighted = generate_graphs(p_loops, AnyConnectivity, FermionLoopTransport(nf))

plain_by_graph = Dict(r.graph => r.weight for r in loop_plain)
loop_rows = NamedTuple[]
for r in loop_weighted
    L = count_directed_cycles(r.graph)
    expected = (-nf)^L * plain_by_graph[r.graph]
    @assert r.weight == expected
    push!(
        loop_rows,
        (;
            nickel=nickel_index(r.graph),
            fermion_loops=L,
            multiplicity=plain_by_graph[r.graph],
            weighted=r.weight,
        ),
    )
end
@assert length(loop_rows) == 3
loop_rows
````

Next, in the real-time Keldysh formalism in the classical/quantum ($c, q$) basis, a
spin-$\frac{1}{2}$ fermion carries four port colors:

- `1`: $c_\uparrow$ (classical, spin up),
- `2`: $q_\uparrow$ (quantum, spin up),
- `3`: $c_\downarrow$ (classical, spin down),
- `4`: $q_\downarrow$ (quantum, spin down).

A directed contraction from a source port ($\psi$) to a target port ($\bar{\psi}$) conserves
spin and produces three non-vanishing Keldysh Green's functions per spin species:
$G^K = (c \to c)$, $G^R = (c \to q)$, and $G^A = (q \to c)$. The purely quantum contraction
$(q \to q)$ vanishes identically by causality and is excluded in the `allowed` matrix.

````@example keldysh_fermionic_diagrams
allowed_keldysh = falses(4, 4)
for offset in (0, 2)
    allowed_keldysh[offset + 1, offset + 1] = true  # G^K
    allowed_keldysh[offset + 1, offset + 2] = true  # G^R
    allowed_keldysh[offset + 2, offset + 1] = true  # G^A
end
````

When a vertex carries two interchangeable fermionic ports of the same color (as in a
spinless interaction $\bar{\psi}_c \bar{\psi}_c \psi_c \psi_q$), bosonic `Multiplicities()`
keeps all 15 connected topologies while `MatchingSigns` cancels every single class to
weight zero by Pauli exclusion.

````@example keldysh_fermionic_diagrams
src_pauli = [1 0; 0 0; 2 0; 1 1]
tgt_pauli = [0 0; 0 1; 1 1; 1 1]
allowed_spinless = Bool[true true; true false]
p_pauli = PortMatching(src_pauli, tgt_pauli, [1, 2, 3, 4], allowed_spinless)

pauli_bosonic = generate_graphs(p_pauli, Connected)
pauli_fermionic = generate_graphs(p_pauli, Connected, GC.MatchingSigns(p_pauli))
@assert length(pauli_bosonic) == 15
@assert isempty(pauli_fermionic)
(;
    bosonic_classes=length(pauli_bosonic),
    fermionic_after_cancellation=length(pauli_fermionic),
)
````

## 4. Online Causal Pruning with `AbstractTransport{BigInt}`

For a physical spin-$\frac{1}{2}$ Hubbard interaction on the Keldysh contour, every
interaction vertex carries an odd number of quantum fields (one $q$ port and three $c$
ports), and all four spin-Keldysh ports on a vertex have distinct colors. Consider the
third-order contribution to the retarded spin-up propagator
$G^R_\uparrow(1, 2) = -i\langle \psi_{c,\uparrow}(1)\,\bar{\psi}_{q,\uparrow}(2)\rangle$
built from two $V_{R,\uparrow}$ vertices (color 3) and one $V_{R,\downarrow}$ vertex
(color 4).

````@example keldysh_fermionic_diagrams
src_hubbard = [
    1 0 0 0  # external leg 1: c_up source
    0 0 0 0  # external leg 2: q_up target
    1 0 1 0  # V_{R,up}
    1 0 1 0  # V_{R,up}
    1 0 1 0  # V_{R,dn}
]
tgt_hubbard = [
    0 0 0 0  # external leg 1
    0 1 0 0  # external leg 2
    0 1 1 0  # V_{R,up}: one q_up target
    0 1 1 0  # V_{R,up}: one q_up target
    1 0 0 1  # V_{R,dn}: one q_dn target
]
vertex_cols = [1, 2, 3, 3, 4]
p_hubbard = PortMatching(src_hubbard, tgt_hubbard, vertex_cols, allowed_keldysh)
````

Each retarded edge $G^R(u, v)$ enforces $t_u > t_v$ (causal arrow $u \to v$) and each
advanced edge $G^A(u, v)$ enforces $t_v > t_u$ (causal arrow $v \to u$), whereas $G^K$
imposes no time ordering. Any diagram containing a closed directed cycle of causal arrows
(including equal-time retarded or advanced self-loops) integrates to zero by causality.
Because containing a causal cycle is both automorphism-invariant and monotone under adding
edges, we can prune it online inside `keep` while delegating fermionic signs to
`MatchingSigns`.

````@example keldysh_fermionic_diagrams
struct CausalFermionTransport <: GC.AbstractTransport{BigInt}
    signs::GC.MatchingSigns
end

function GC.initial_weight(t::CausalFermionTransport, raw, canon, witness)
    return GC.initial_weight(t.signs, raw, canon, witness)
end

function GC.transport_weight(
    t::CausalFermionTransport, parent_weight, mult, added, raw, canon, witness
)
    return GC.transport_weight(t.signs, parent_weight, mult, added, raw, canon, witness)
end

function causal_arrow(e::GC.ColoredPortEdge)
    if (e.source_port_color == 1 && e.target_port_color == 2) ||
        (e.source_port_color == 3 && e.target_port_color == 4)
        return (e.source, e.target)
    elseif (e.source_port_color == 2 && e.target_port_color == 1) ||
        (e.source_port_color == 4 && e.target_port_color == 3)
        return (e.target, e.source)
    end
    return (0, 0)
end

function has_causal_cycle(edges, n::Int, added::GC.ColoredPortEdge)
    u, v = causal_arrow(added)
    u == 0 && return false
    u == v && return true
    visited = falses(n)
    stack = Int[v]
    visited[v] = true
    while !isempty(stack)
        cur = pop!(stack)
        for e in edges
            a, b = causal_arrow(e)
            a == cur || continue
            b == u && return true
            if !visited[b]
                visited[b] = true
                push!(stack, b)
            end
        end
    end
    return false
end

function GC.keep(
    ::CausalFermionTransport, state::GC.ColoredPortState, added::GC.ColoredPortEdge
)
    n = size(GC.source_port_counts(state), 1)
    return !has_causal_cycle(GC.port_edges(state), n, added)
end
````

Comparing `generation_statistics` for unpruned `MatchingSigns` versus
`CausalFermionTransport` shows that online causal pruning eliminates 44 invalid transitions
before canonicalization, cutting canonicalization calls by more than 2.5x while retaining
the exact 12 physical causal topologies and their signed fermionic weights.

````@example keldysh_fermionic_diagrams
unpruned, stats_unpruned = GC.generation_statistics(
    p_hubbard, Connected, GC.MatchingSigns(p_hubbard)
)
causal, stats_causal = GC.generation_statistics(
    p_hubbard, Connected, CausalFermionTransport(GC.MatchingSigns(p_hubbard))
)

function is_causally_acyclic(edges, n::Int)
    for (idx, e) in enumerate(edges)
        has_causal_cycle(view(edges, 1:idx), n, e) && return false
    end
    return true
end

post_filtered = filter(r -> is_causally_acyclic(r.port_edges, 5), unpruned)
@assert [(r.graph, r.weight) for r in causal] == [(r.graph, r.weight) for r in post_filtered]
@assert length(unpruned) == 39
@assert length(causal) == 12
@assert stats_causal.canonicalization_calls < stats_unpruned.canonicalization_calls

(;
    unpruned_diagrams=length(unpruned),
    causal_diagrams=length(causal),
    unpruned_canon_calls=stats_unpruned.canonicalization_calls,
    causal_canon_calls=stats_causal.canonicalization_calls,
    pruned_transitions=stats_causal.pruned_transitions,
    call_reduction_factor=round(
        stats_unpruned.canonicalization_calls / stats_causal.canonicalization_calls;
        digits=2,
    ),
    causal_weights=[r.weight for r in causal],
)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

