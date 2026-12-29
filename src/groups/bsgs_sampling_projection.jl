# --- Exact uniform random sampling along the stabilizer chain ---

# Replaces `out` with `u_1^{-1} * ... * u_L^{-1} = (u_L * ... * u_1)^{-1}`, where each
# coset representative `u_lvl` is sampled uniformly and independently along the stabilizer chain.
# Since inversion is a bijection on `G`, `out` is uniformly distributed on `G` with 0 B allocations.
"""
    sample_permutation!(out::Vector{Int}, G::PermutationBSGS, pick_fn) -> Vector{Int}

Extension hook that samples a uniformly random permutation from `G` into `out` using
`pick_fn(k)::Int` (returning an integer in `1:k`), with zero allocations.
"""
function sample_permutation!(
    out::Vector{Int}, G::PermutationBSGS, pick_fn::F
)::Vector{Int} where {F}
    n = G.n
    length(out) == n || throw(
        DimensionMismatch(
            "rand!: output buffer length $(length(out)) does not match group degree $n"
        ),
    )
    @inbounds for v in 1:n
        out[v] = v
    end
    L = length(G.base)
    L == 0 && return out

    goff = G.gen_offsets
    gdom = G.gen_domain
    gimg = G.gen_images
    ioff = G.inv_offsets
    idom = G.inv_domain
    iimg = G.inv_images
    sgen = G.schreier_gen
    sprev = G.schreier_prev

    @inbounds for lvl in 1:L
        lo = G.orbit_offsets[lvl]
        hi = G.orbit_offsets[lvl + 1] - 1
        ol = hi - lo + 1
        choice = pick_fn(ol)::Int
        pt = Int(G.orbit_pts[lo + choice - 1])
        base_pt = Int(G.base[lvl])
        pt == base_pt && continue
        off = (lvl - 1) * n
        cur = pt
        while cur != base_pt
            step = Int(sgen[off + cur])
            if step > 0
                sparse_perm_apply_right!(out, ioff, idom, iimg, n, step)
            else
                sparse_perm_apply_right!(out, goff, gdom, gimg, n, -step)
            end
            cur = Int(sprev[off + cur])
        end
    end
    return out
end

function Base.rand(G::PermutationBSGS)::Vector{Int}
    out = Vector{Int}(undef, G.n)
    return sample_permutation!(out, G, k -> Base.rand(1:k))
end

# --- Differentiable Reynolds orbit-averaging projection ---

function project_vector_by_orbits(orb::AbstractVector{Int}, x::AbstractVector)
    n = length(orb)
    length(x) == n || throw(
        DimensionMismatch(
            "project_invariant: vector length $(length(x)) does not match group degree $n",
        ),
    )
    T = eltype(x)
    R = typeof(zero(T) / 1)
    n == 0 && return Vector{R}()

    sums = fill(zero(R), n)
    counts = zeros(Int, n)
    @inbounds for i in 1:n
        rep = orb[i]
        sums[rep] = sums[rep] + x[i]
        counts[rep] += 1
    end
    out = Vector{R}(undef, n)
    @inbounds for i in 1:n
        rep = orb[i]
        out[i] = sums[rep] / counts[rep]
    end
    return out
end

function project_matrix_by_generators(
    n::Int, gens::AbstractVector{<:AbstractVector{<:Integer}}, M::AbstractMatrix
)
    (size(M, 1) == n && size(M, 2) == n) || throw(
        DimensionMismatch(
            "project_invariant: matrix size $(size(M)) does not match ($n, $n)"
        ),
    )
    T = eltype(M)
    R = typeof(zero(T) / 1)
    out = Matrix{R}(undef, n, n)
    n == 0 && return out
    if isempty(gens)
        @inbounds for j in 1:n, i in 1:n
            out[i, j] = M[i, j] / 1
        end
        return out
    end

    visited = falses(n, n)
    queue_u = Vector{Int}(undef, n * n)
    queue_v = Vector{Int}(undef, n * n)
    @inbounds for j0 in 1:n, i0 in 1:n
        visited[i0, j0] && continue
        visited[i0, j0] = true
        queue_u[1] = i0
        queue_v[1] = j0
        qhead = 1
        qtail = 1
        acc = zero(R) + M[i0, j0]
        while qhead <= qtail
            u = queue_u[qhead]
            v = queue_v[qhead]
            qhead += 1
            for g in gens
                gu = g[u]
                gv = g[v]
                if !visited[gu, gv]
                    visited[gu, gv] = true
                    qtail += 1
                    queue_u[qtail] = gu
                    queue_v[qtail] = gv
                    acc = acc + M[gu, gv]
                end
            end
        end
        avg = acc / qtail
        for idx in 1:qtail
            out[queue_u[idx], queue_v[idx]] = avg
        end
    end
    return out
end

function bsgs_dense_generators(G::PermutationBSGS)::Vector{Vector{Int}}
    n = G.n
    num_gens = length(G.gen_offsets) - 1
    gens = Vector{Vector{Int}}(undef, num_gens)
    @inbounds for gen_id in 1:num_gens
        p = collect(1:n)
        lo = G.gen_offsets[gen_id]
        hi = G.gen_offsets[gen_id + 1] - 1
        for k in lo:hi
            p[Int(G.gen_domain[k])] = Int(G.gen_images[k])
        end
        gens[gen_id] = p
    end
    return gens
end

"""
    project_invariant(G::Union{AutomorphismGroup,PermutationBSGS}, x::AbstractVector)
    project_invariant(G::Union{AutomorphismGroup,PermutationBSGS}, M::AbstractMatrix)

Project a vector `x` onto the `G`-invariant vertex-orbit subspace, or an ``n \\times n`` matrix
`M` onto the `G`-invariant 2-orbit subspace, via exact Reynolds orbit averaging.

Each entry is replaced by the average over its orbit under `G`:
- ``(P_G x)_i = \\frac{1}{|G \\cdot i|} \\sum_{j \\in G \\cdot i} x_j``
- ``(P_G M)_{i,j} = \\frac{1}{|G \\cdot (i, j)|} \\sum_{(u, v) \\in G \\cdot (i, j)} M_{u, v}``

Preserves generic element types (including `Float64`, `ComplexF64`, and forward-mode dual
numbers).

# Examples

```jldoctest
julia> G = automorphism_group(ColoredGraph([1, 2, 1], [1 => 2, 2 => 3]));

julia> project_invariant(G, [1.0, 4.0, 3.0])
3-element Vector{Float64}:
 2.0
 4.0
 2.0
```

See also [`orbits`](@ref), [`vertex_orbits`](@ref), [`AutomorphismGroup`](@ref),
[`PermutationBSGS`](@ref).
"""
function project_invariant(G::AutomorphismGroup, x::AbstractVector)
    return project_vector_by_orbits(orbits(G), x)
end

function project_invariant(G::PermutationBSGS, x::AbstractVector)
    return project_vector_by_orbits(orbits(G), x)
end

function project_invariant(G::AutomorphismGroup, M::AbstractMatrix)
    return project_matrix_by_generators(length(orbits(G)), generators(G), M)
end

function project_invariant(G::PermutationBSGS, M::AbstractMatrix)
    return project_matrix_by_generators(G.n, bsgs_dense_generators(G), M)
end
