# # Common patterns in a large network
#
# Which local patterns appear most often in a large network?
#
# To answer this we look at every vertex together with its neighbors, and count how often each
# pattern appears. Two vertices have the same pattern if their neighborhoods are isomorphic.
# Comparing all neighborhoods with each other would take very long: for 20,000 vertices there
# are about 200 million pairs. Instead we compute a hash for each neighborhood, a number that is
# the same for isomorphic graphs. Then we only have to look for equal numbers.
#
# ## The network
#
# As an example we take a small-world network [WattsStrogatz1998](@cite). It starts as a ring
# in which each vertex is connected to its four nearest neighbors. Then each connection is moved
# to a random vertex with a probability of 25%.

using GraphCombinations, Graphs

network = watts_strogatz(20_000, 4, 0.25; seed=42)
pattern(v) = first(induced_subgraph(network, neighborhood(network, v, 1)))

pattern(1)

# The function `pattern` returns the graph of a vertex, its neighbors, and all connections
# between them.
#
# ## Counting
#
# [`canonical_hash128!`](@ref) computes the hash. It works directly on graphs from Graphs.jl.
# The [`CanonicalizationWorkspace`](@ref) holds the memory it needs, so that this memory can be
# used again for the next graph. For each hash we store the vertices where it was found.

workspace = CanonicalizationWorkspace()
found_at = Dict{UInt128,Vector{Int}}()
for v in vertices(network)
    hash = canonical_hash128!(workspace, pattern(v))
    push!(get!(found_at, hash, Int[]), v)
end

(; neighborhoods=nv(network), different_patterns=length(found_at))

# Two different graphs could in principle have the same hash, but with 128 bits this is
# extremely unlikely. If you want to be sure, you can compare the graphs themselves with
# [`is_isomorphic!`](@ref):

all(values(found_at)) do group
    return all(v -> is_isomorphic!(workspace, pattern(group[1]), pattern(v)), group)
end

# ## The most common patterns
#
# We sort the patterns by how often they appear and draw the first six.

most_common = first(sort!(collect(values(found_at)); by=length, rev=true), 6)

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

draw_graphs(
    [pattern(group[1]) for group in most_common];
    titles=["$(length(group)) times" for group in most_common],
    columns=3,
)

# For larger networks you can spread the work over several threads. Each task then needs a
# workspace of its own, see [Workspaces and performance](../manual/performance.md).
