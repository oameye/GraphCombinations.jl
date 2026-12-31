# # From small clusters to an infinite lattice
#
# How can we compute a property of an infinite lattice if we can only solve small clusters?
#
# The numerical linked-cluster expansion [Rigol2006, Tang2013](@cite) does this by adding up the
# contributions of all small clusters that fit on the lattice. Clusters with the same graph have
# the same properties, so we only have to solve each graph once. Here we compute the partition
# function of the Ising model on the square lattice and compare it with the exact solution.
#
# ## The idea
#
# Let ``P(c)`` be a property of a cluster ``c``, such as the logarithm of its partition function.
# Part of ``P(c)`` comes from smaller clusters inside ``c``. What is left when we subtract these
# parts is the weight ``W(c)``,
#
# ```math
# W(c) = P(c) - \sum_{s \subset c} W(s) .
# ```
#
# The property per site of the infinite lattice is the sum of the weights,
#
# ```math
# \frac{P}{N} = \sum_c L(c) \, W(c) ,
# ```
#
# where ``L(c)`` is the number of clusters per site that have the graph ``c``. We stop the sum at
# a maximum cluster size, which is called the order of the expansion.
#
# ## Finding the clusters
#
# We build the clusters site by site. To each cluster we add every free neighboring site, and we
# keep a cluster only once if two of them differ by a shift.

using GraphCombinations, DataFrames, CairoMakie

steps = ((1, 0), (-1, 0), (0, 1), (0, -1))

function shift_to_origin(cluster)
    corner = (minimum(first, cluster), minimum(last, cluster))
    return sort([site .- corner for site in cluster])
end

function add_one_site(clusters)
    return unique(
        shift_to_origin([cluster; [site .+ step]]) for cluster in clusters for
        site in cluster for step in steps if !(site .+ step in cluster)
    )
end

clusters = [[[(0, 0)]]]
for size in 2:6
    push!(clusters, add_one_site(clusters[end]))
end

# Next we turn each cluster into a graph, with an edge between neighboring sites. The canonical
# form of this graph tells us which clusters are equivalent. Counting them gives ``L(c)``.

function cluster_graph(cluster)
    n = length(cluster)
    are_neighbors(i, j) = cluster[i] .- cluster[j] in steps
    edges = Pair{Int,Int}[i => j for i in 1:n for j in (i + 1):n if are_neighbors(i, j)]
    return ColoredGraph(n, edges)
end

L = Dict{ColoredGraph,Int}()
example = Dict{ColoredGraph,Vector{Tuple{Int,Int}}}()
for cluster in Iterators.flatten(clusters)
    c = canonical_form(cluster_graph(cluster))
    L[c] = get(L, c, 0) + 1
    example[c] = cluster
end
graphs = sort!(collect(keys(L)); by=num_vertices)

DataFrame(;
    sites=1:6,
    clusters=length.(clusters),
    different_graphs=[count(g -> num_vertices(g) == n, graphs) for n in 1:6],
)

# With six sites there are 216 clusters, but only ten different graphs. These are the only ones
# we have to solve. We draw one cluster for each of them, and write above it how many clusters
# have the same graph:

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

six_sites = filter(g -> num_vertices(g) == 6, graphs)
draw_graphs(
    [cluster_graph(example[g]) for g in six_sites];
    titles=["$(L[g]) clusters" for g in six_sites],
    positions=[example[g] for g in six_sites],
    columns=5,
)

# ## Subtracting the smaller clusters
#
# For the weights we need to know how often a smaller graph appears inside a larger one. This is
# what [`count_embeddings`](@ref) returns. For example, a bond appears four times in a square:

bond = ColoredGraph(2, [1 => 2])
square = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
count_embeddings(bond, square)

# We count this once for all pairs of graphs. The weights then follow from the smallest graph to
# the largest.

copies = [
    num_vertices(s) < num_vertices(c) ? Int(count_embeddings(s, c)) : 0 for
    s in graphs, c in graphs
]

function expansion(property; order)
    W = zeros(length(graphs))
    for (i, c) in enumerate(graphs)
        W[i] = property(c) - sum(copies[j, i] * W[j] for j in 1:(i - 1); init=0.0)
    end
    return sum(L[c] * W[i] for (i, c) in enumerate(graphs) if num_vertices(c) <= order)
end
nothing #hide

# ## The Ising model
#
# In the Ising model each site has a spin ``s_i = \pm 1``, and neighboring spins prefer to point
# in the same direction. We measure the inverse temperature ``\beta`` in units of the coupling. The
# partition function of a cluster is a sum over all its spin configurations,
#
# ```math
# Z = \sum_{\{s\}} \exp\Big(\beta \sum_{\langle i, j \rangle} s_i s_j\Big) .
# ```
#
# For the infinite square lattice the exact solution is known from Onsager [Onsager1944](@cite).

function log_Z(c::ColoredGraph, beta)
    spins = Iterators.product(ntuple(_ -> (-1, 1), num_vertices(c))...)
    bonds = edge_entries(c)
    return log(
        sum(exp(beta * sum(s[b.src] * s[b.dst] for b in bonds; init=0)) for s in spins)
    )
end

function log_Z_exact(beta; points=1000)
    k = 2 * sinh(2beta) / cosh(2beta)^2
    angles = ((1:points) .- 0.5) .* (pi / points)
    average = sum(a -> log((1 + sqrt(1 - (k * sin(a))^2)) / 2), angles) / points
    return log(2 * cosh(2beta)) + average / 2
end

beta = 0.2
approximation = [expansion(c -> log_Z(c, beta); order) for order in 1:6]
error = abs.(approximation .- log_Z_exact(beta))
DataFrame(; order=1:6, log_Z_per_site=approximation, error)

# With six sites the result is correct to four digits. Orders 3 and 5 do not improve it. Without
# a magnetic field, a site that hangs on a cluster by a single bond adds nothing new, so beyond
# the single bond only clusters with closed loops matter. The smallest one is the square with
# four sites, and the next one has six sites.
#
# The expansion works best at high temperature, where distant spins hardly influence each other.
# The dotted line marks the phase transition at ``\beta_c = \ln(1 + \sqrt{2}) / 2 \approx 0.44``.
# There the correlations extend over the whole lattice, and small clusters are no longer enough.

betas = 0.05:0.01:0.44
fig = Figure(; size=(560, 340))
ax = Axis(
    fig[1, 1];
    xlabel="inverse temperature β",
    ylabel="error of log Z per site",
    yscale=log10,
    yticks=LogTicks(-9:2:-1),
)
for order in (2, 4, 6)
    errors = [
        abs(expansion(c -> log_Z(c, beta); order) - log_Z_exact(beta)) for beta in betas
    ]
    lines!(ax, betas, errors; label="order $order", linewidth=2)
end
vlines!(ax, log(1 + sqrt(2)) / 2; color=:gray, linestyle=:dot)
axislegend(ax; position=:rb)
fig

# For the triangular lattice you only have to add ``(1, -1)`` and ``(-1, 1)`` to `steps`. If the
# lattice has different kinds of bonds, as in the Kitaev model [Kitaev2006](@cite), you can give the edges of a
# [`ColoredGraph`](@ref) different colors.
