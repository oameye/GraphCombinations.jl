```@meta
EditURL = "../../../examples/keldysh_fermionic_diagrams.jl"
```

# 2PI Vacuum Diagrams and Causal Keldysh Fermions

This example demonstrates two workflows from many-body quantum field theory:

1. Enumerating the 2-particle irreducible (2PI) Luttinger-Ward vacuum topologies
   $\Phi[G]$ [Luttinger1960, Cornwall1974](@cite) of scalar $\phi^4$ theory from two
   through five loops.
2. Generating directed fermionic Keldysh diagrams via [`PortMatching`](@ref), combining
   exact Grassmann parity cancellation ([`GraphCombinations.MatchingSigns`](@ref)) with
   online causal pruning through a custom [`GraphCombinations.AbstractTransport`](@ref).

````@example keldysh_fermionic_diagrams
using GraphCombinations
import GraphCombinations as GC
````

## 2PI Luttinger-Ward Vacuum Topologies ($\Phi[G]$)

A vacuum diagram of $\phi^4$ theory with $k$ quartic interaction vertices has $2k$ edges
and $L = 2k - k + 1 = k + 1$ loops. A connected vacuum diagram belongs to the 2PI
Luttinger-Ward functional $\Phi[G]$ [Luttinger1960, Cornwall1974](@cite) if it cannot be
disconnected by cutting any one propagator (no bridges) or any two propagators (no
two-edge cut). On a single vertex ($k = 1$), the two-loop figure-eight double tadpole is
trivially 2PI because deleting any edges leaves a single connected vertex.

````@example keldysh_fermionic_diagrams
function is_connected_after_cut(n::Int, edges, skip1::Int, skip2::Int)
    n <= 1 && return true
    parent = collect(1:n)
    function root(v::Int)
        while parent[v] != v
            parent[v] = parent[parent[v]]
            v = parent[v]
        end
        return v
    end
    for (idx, (u, v, _)) in enumerate(edges)
        (idx == skip1 || idx == skip2) && continue
        ru, rv = root(u), root(v)
        ru != rv && (parent[ru] = rv)
    end
    r1 = root(1)
    return all(v -> root(v) == r1, 1:n)
end

function is_2pi(g::ColoredGraph)
    n = num_vertices(g)
    n <= 1 && return true
    edges = expanded_edges(g)
    m = length(edges)
    for i in 1:m
        is_connected_after_cut(n, edges, i, 0) || return false
        for j in (i + 1):m
            is_connected_after_cut(n, edges, i, j) || return false
        end
    end
    return true
end
````

We generate all connected $\phi^4$ vacuum topologies for $k = 1, 2, 3, 4$ ($L = 2, 3, 4, 5$
loops), filter for 2PI topologies, and check their exact symmetry factors against the
textbook values ($S = 8$ at 2 loops, $48$ at 3 loops, $48$ at 4 loops, and $32, 128$ at
5 loops).

````@example keldysh_fermionic_diagrams
lw_table = NamedTuple[]
for k in 1:4
    p = DegreeHistogram([0, 0, 0, k])
    conn = generate_graphs(p, Connected)
    two_pi = filter(r -> is_2pi(r.graph), conn)
    sym_factors = sort!([symmetry_factor(p, r) for r in two_pi])
    push!(
        lw_table,
        (;
            loops=k + 1,
            vertices=k,
            connected=length(conn),
            two_pi=length(two_pi),
            symmetry_factors=sym_factors,
        ),
    )
end
@assert [row.two_pi for row in lw_table] == [1, 1, 1, 2]
@assert [row.symmetry_factors for row in lw_table] == [BigInt[8], BigInt[48], BigInt[48], BigInt[32, 128]]
lw_table
````

## Keldysh Fermionic `PortMatching` and Parity Cancellation

In the real-time Keldysh formalism in the classical/quantum ($c, q$) basis, a spin-$\frac{1}{2}$
fermion carries four port colors:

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

First, we observe exact weight-0 Grassmann parity cancellation with `MatchingSigns`. If a
vertex carries two interchangeable fermionic ports of the same color (as in a spinless
interaction $\bar{\psi}_c \bar{\psi}_c \psi_c \psi_q$), bosonic `Multiplicities()` keeps
all 15 connected topologies while `MatchingSigns` cancels every single class to weight zero
by Pauli exclusion.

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

## Online Causal Pruning with `AbstractTransport{BigInt}`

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
````

Cross-check: filtering the unpruned results post-hoc for causal acyclicity matches the
online-pruned diagrams and signed weights identically.

````@example keldysh_fermionic_diagrams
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

