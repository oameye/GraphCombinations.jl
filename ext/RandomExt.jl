module RandomExt

using Random: Random
import GraphCombinations as GC

function Random.rand(rng::Random.AbstractRNG, G::GC.PermutationBSGS)::Vector{Int}
    out = Vector{Int}(undef, G.n)
    return GC._bsgs_rand_perm!(out, G, k -> Random.rand(rng, 1:k))
end

function Random.rand!(
    rng::Random.AbstractRNG, out::Vector{Int}, G::GC.PermutationBSGS
)::Vector{Int}
    return GC._bsgs_rand_perm!(out, G, k -> Random.rand(rng, 1:k))
end

function Random.rand!(out::Vector{Int}, G::GC.PermutationBSGS)::Vector{Int}
    return Random.rand!(Random.default_rng(), out, G)
end

end
