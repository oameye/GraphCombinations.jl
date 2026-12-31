# Worker of `compare.jl`. Reads requests `suite <tab> graph <tab> task <tab> solver` from stdin
# and runs that solver on three vertex orderings of the graph. Prints a line `@{...}` that describes
# the graph and, for every ordering, a line `@start` right before solving, so that only solving
# counts towards the time limit, and a line `@{...}` with the result.

using JSON: json

include(joinpath(@__DIR__, "corpora.jl"))
include(joinpath(@__DIR__, "solvers.jl"))

const LIB_DIR = get(ENV, "SOLVER_LIB_DIR", joinpath(@__DIR__, "native_libs"))

function load_orderings(suite, graph)
    g = if suite == "library"
        read_dimacs_graph(graph; family=Symbol(basename(dirname(graph))))
    elseif suite == "everyday"
        everyday_corpus()[parse(Int, graph)]
    else
        edge_colored_corpus()[parse(Int, graph)]
    end
    orderings = [g, (relabel_random(g, MersenneTwister(seed)) for seed in 1:2)...]
    return [(ordering, _prepare_c_arrays(ordering)) for ordering in orderings]
end

function run_request(lib, orderings, task, solver)
    g = first(first(orderings))
    println("@", json((; g.name, g.family, g.n, m=length(g.edges), g.directed)))
    first_form = nothing
    for (g, c_arrays) in orderings
        println("@start")
        flush(stdout)
        # Calls longer than half a second are timed once, for every solver.
        result, form = run_solver(
            solver,
            lib,
            g,
            task;
            timing_secs=0.05,
            timeout_secs=0.5,
            want_form=true,
            c_arrays=c_arrays,
        )
        first_form === nothing && (first_form = form)
        ok = result.status === :ok
        reply = (;
            result.status,
            time_us=ok ? result.time_us : nothing,
            log10_aut=isfinite(result.log10_aut) ? result.log10_aut : nothing,
            same_form=form == first_form,
        )
        println("@", json(reply))
        flush(stdout)
    end
    return nothing
end

function main()
    lib = open_native_solvers(LIB_DIR)
    # Compile everything before the first request, so that no solver is timed while compiling.
    for g in [core_corpus(); edge_colored_corpus()], task in (:canon, :aut)
        run_solver(:gc, lib, g, task; timing_secs=0.0, want_form=true)
    end
    for solver in ALL_SOLVERS, g in everyday_corpus()[1:8], task in (:canon, :aut)
        run_solver(solver, lib, g, task; timing_secs=0.0, want_form=true)
    end
    println("@ready")
    flush(stdout)
    loaded = ("", "")
    orderings = load_orderings("everyday", "1")
    for line in eachline(stdin)
        suite, graph, task, solver = split(line, '\t')
        if loaded != (suite, graph)
            orderings = load_orderings(suite, graph)
            loaded = (suite, graph)
        end
        run_request(lib, orderings, Symbol(task), Symbol(solver))
    end
    return nothing
end

main()
