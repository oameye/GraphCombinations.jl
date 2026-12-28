module PermutationGroupsExt

import GraphCombinations as GC
import PermutationGroups as PG

function PG.PermGroup(G::GC.AutomorphismGroup)
    gens = GC.generators(G)
    if isempty(gens)
        return PG.PermGroup(PG.Perm{Int}[PG.Perm{Int}(Int[])])
    end
    n = length(first(gens))
    perms = Vector{PG.Perm{Int}}(undef, length(gens))
    @inbounds for i in eachindex(gens)
        p = gens[i]
        dense = Vector{Int}(undef, n)
        for v in 1:n
            dense[v] = v
        end
        dom = GC.support_domain(p)
        img = GC.support_images(p)
        for k in eachindex(dom)
            dense[Int(dom[k])] = Int(img[k])
        end
        perms[i] = PG.Perm{Int}(dense)
    end
    return PG.PermGroup(perms)
end

function PG.PermGroup(B::GC.PermutationBSGS)
    ng = length(B.gen_offsets) - 1
    if ng <= 0
        return PG.PermGroup(PG.Perm{Int}[PG.Perm{Int}(Int[])])
    end
    n = B.n
    perms = Vector{PG.Perm{Int}}(undef, ng)
    @inbounds for i in 1:ng
        dense = Vector{Int}(undef, n)
        for v in 1:n
            dense[v] = v
        end
        for k in B.gen_offsets[i]:(B.gen_offsets[i + 1] - 1)
            dense[Int(B.gen_domain[k])] = Int(B.gen_images[k])
        end
        perms[i] = PG.Perm{Int}(dense)
    end
    return PG.PermGroup(perms)
end

function PG.Perm(c::GC.Canonicalization)
    return PG.Perm{Int}(collect(Int, GC.canonical_permutation(c)))
end

function GC.relabel(g::GC.ColoredMultigraph, p::PG.AbstractPermutation)
    n = GC.num_vertices(g)
    perm = Vector{Int}(undef, n)
    @inbounds for i in 1:n
        img = Int(i^p)
        1 <= img <= n ||
            throw(ArgumentError("Permutation maps vertex $i to $img, outside 1:$n."))
        perm[i] = img
    end
    return GC.relabel(g, perm)
end

end
