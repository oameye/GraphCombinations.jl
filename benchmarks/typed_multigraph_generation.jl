import GraphCombinations as GC

function loopless_allowed(num_vertices::Int)
    allowed = trues(num_vertices, num_vertices)
    @inbounds for vertex in 1:num_vertices
        allowed[vertex, vertex] = false
    end
    return allowed
end

function loopless_typed_problem(num_vertices::Int)
    return GC.TypedMultigraphProblem(
        fill(2, num_vertices), fill(1, num_vertices); allowed=loopless_allowed(num_vertices)
    )
end

function bipartite_typed_problem(num_per_color::Int)
    num_vertices = 2 * num_per_color
    allowed = falses(num_vertices, num_vertices)
    @inbounds for left in 1:num_per_color
        for right in (num_per_color + 1):num_vertices
            allowed[left, right] = true
            allowed[right, left] = true
        end
    end
    return GC.TypedMultigraphProblem(
        fill(2, num_vertices), vcat(fill(1, num_per_color), fill(2, num_per_color)); allowed
    )
end

function fixed_species_typed_problem()
    allowed = trues(6, 6)
    @inbounds for vertex in 1:6
        allowed[vertex, vertex] = false
    end
    @inbounds for vertex in 5:6
        allowed[1, vertex] = false
        allowed[vertex, 1] = false
    end
    @inbounds for vertex in 3:4
        allowed[2, vertex] = false
        allowed[vertex, 2] = false
    end
    return GC.TypedMultigraphProblem(
        [1, 1, 3, 3, 3, 3], [10, 11, 1, 1, 2, 2]; num_fixed=2, allowed
    )
end

function loop_subset_typed_problem()
    allowed = trues(6, 6)
    @inbounds for vertex in 4:6
        allowed[vertex, vertex] = false
    end
    return GC.TypedMultigraphProblem(fill(2, 6), [1, 1, 1, 2, 2, 2]; allowed)
end

function identity_group_typed_problem()
    return GC.TypedMultigraphProblem(fill(2, 6), collect(1:6); allowed=loopless_allowed(6))
end

function typed_multigraph_generation!(SUITE)
    problem5 = loopless_typed_problem(5)
    bipartite8 = bipartite_typed_problem(4)
    fixed_species6 = fixed_species_typed_problem()
    loop_subset6 = loop_subset_typed_problem()
    identity_group6 = identity_group_typed_problem()

    SUITE["Typed multigraph generation"]["Generate: loopless n5"]["production"] = @benchmarkable GC.generate_multigraphs(
        $problem5
    ) seconds = 1.0 samples = 50
    SUITE["Typed multigraph generation"]["Generate: identity group n6"]["production"] = @benchmarkable GC.generate_multigraphs(
        $identity_group6
    ) seconds = 1.0 samples = 50
    SUITE["Typed multigraph generation"]["Generate: bipartite n8"]["production"] = @benchmarkable GC.generate_multigraphs(
        $bipartite8
    ) seconds = 1.0 samples = 50
    SUITE["Typed multigraph generation"]["Generate: fixed species n6"]["production"] = @benchmarkable GC.generate_multigraphs(
        $fixed_species6
    ) seconds = 1.0 samples = 50
    SUITE["Typed multigraph generation"]["Generate: loop subset n6"]["production"] = @benchmarkable GC.generate_multigraphs(
        $loop_subset6
    ) seconds = 1.0 samples = 50

    return nothing
end
