module PermutationGroupsExt

import GraphCombinations as GC
import PermutationGroups as PG

function PG.PermGroup(G::GC.AutomorphismGroup)
    gens = GC.generators(G)
    if isempty(gens)
        return PG.PermGroup(PG.Perm{Int}[PG.Perm{Int}(Int[])])
    end
    perms = Vector{PG.Perm{Int}}(undef, length(gens))
    @inbounds for i in eachindex(gens)
        perms[i] = PG.Perm{Int}(copy(gens[i]))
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
