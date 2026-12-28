module RandomExt

using Random: Random
import GraphCombinations as GC

Random.gentype(::Type{GC.PermutationBSGS}) = Vector{Int}

function Random.Sampler(
    ::Type{<:Random.AbstractRNG}, G::GC.PermutationBSGS, ::Random.Repetition
)
    return Random.SamplerTrivial(G)
end

function Random.rand(
    rng::Random.AbstractRNG, sp::Random.SamplerTrivial{GC.PermutationBSGS}
)::Vector{Int}
    G = sp[]
    out = Vector{Int}(undef, GC.group_degree(G))
    return GC.sample_permutation!(out, G, k -> Random.rand(rng, 1:k))
end

function Random.rand!(
    rng::Random.AbstractRNG, out::Vector{Int}, G::GC.PermutationBSGS
)::Vector{Int}
    return GC.sample_permutation!(out, G, k -> Random.rand(rng, 1:k))
end

function Random.rand!(out::Vector{Int}, G::GC.PermutationBSGS)::Vector{Int}
    return Random.rand!(Random.default_rng(), out, G)
end

end
