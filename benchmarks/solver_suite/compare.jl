#!/usr/bin/env julia
# The benchmark behind the comparison page of the documentation.
#
# Every graph is one A/B test: all solvers run on it one after the other in the same process, on
# the same three vertex orderings. Different graphs can therefore run on different machines, as
# long as only the ratios between solvers are used. A solver that needs more than `--limit-secs`
# for one of the orderings is stopped and recorded as a timeout.
#
# Usage:
#   julia --project=benchmarks/solver_suite benchmarks/solver_suite/compare.jl \
#       --output=results.json [--library=PATH] [--shard=1/1] [--limit-secs=10]
#   julia ... compare.jl --merge --output=results.json shard1.json shard2.json ...
#
# `--library` is the directory written by `fetch_library.sh`. Without it only the small built-in
# graphs run, which takes about a minute.

using JSON: json, parse as parse_json, parsefile

include(joinpath(@__DIR__, "corpora.jl"))

# dejavu and sassy find automorphisms only, so they do not compete in canonical labeling.
const CANON_SOLVERS = ["gc", "densenauty", "sparsenauty", "traces", "bliss"]
const SOLVERS = Dict(
    "canon" => CANON_SOLVERS,
    "aut" => [CANON_SOLVERS; "dejavu"; "sassy_traces"; "sassy_nauty"; "sassy_bliss"],
)
const GRAPHS_PER_FAMILY = 6
const MAX_VERTICES = 50_000
const MAX_EDGES = 1_000_000
const SETUP_SECS = 600.0

function graph_size(path)
    for line in eachline(path)
        startswith(line, "p") || continue
        parts = split(line)
        return parse(Int, parts[3]), parse(Int, parts[4])
    end
    return typemax(Int), typemax(Int)
end

# Up to `GRAPHS_PER_FAMILY` graphs per family, evenly spaced in size, so that the selection
# never depends on timings.
function select_library_graphs(dir)
    selected = String[]
    for family in sort(filter(isdir, readdir(dir; join=true)))
        sized = [(graph_size(path)..., path) for path in readdir(family; join=true)]
        filter!(((n, m, _),) -> n <= MAX_VERTICES && m <= MAX_EDGES, sized)
        isempty(sized) && continue
        sort!(sized)
        number = min(GRAPHS_PER_FAMILY, length(sized))
        append!(selected, last.(sized[round.(Int, range(1, length(sized); length=number))]))
    end
    return selected
end

struct Worker
    process::Base.Process
    replies::Channel{String}
end

function start_worker()
    script = joinpath(@__DIR__, "compare_worker.jl")
    process = open(
        `$(Base.julia_cmd()) --project=$(Base.active_project()) --startup-file=no -t1 $script`,
        "r+",
    )
    replies = Channel{String}(Inf)
    @async begin
        for line in eachline(process)
            startswith(line, "@") && put!(replies, line[2:end])
        end
        close(replies)
    end
    worker = Worker(process, replies)
    reply = next_reply(worker, SETUP_SECS)
    reply == "ready" || error("the worker did not start: $reply")
    return worker
end

# The next reply of the worker, or "timeout" or "error" if there is none.
function next_reply(worker, seconds)
    timedwait(
        () -> isready(worker.replies) || !isopen(worker.replies), seconds; pollint=0.02
    )
    isready(worker.replies) && return take!(worker.replies)
    return isopen(worker.replies) ? "timeout" : "error"
end

# The description of the graph and the results of the three orderings. After a timeout or a
# crash the remaining orderings get that status.
function run_solver_on(worker, request, limit_secs)
    println(worker.process, join(request, '\t'))
    reply = next_reply(worker, SETUP_SECS)
    reply in ("timeout", "error") && error("could not load $request")
    graph = parse_json(reply)
    results = [Dict{String,Any}() for _ in 1:3]
    for i in 1:3
        reply = next_reply(worker, SETUP_SECS)
        reply == "start" && (reply = next_reply(worker, limit_secs))
        if reply in ("timeout", "error")
            foreach(result -> result["status"] = reply, results[i:3])
            return graph, results
        end
        merge!(results[i], parse_json(reply))
    end
    return graph, results
end

function run_graph!(results, worker, suite, graph, task, limit_secs)
    entries = [Dict{String,Any}() for _ in 1:3]
    for (i, entry) in enumerate(entries)
        merge!(entry, Dict("suite" => suite, "task" => task, "relabeling" => i))
        entry["solvers"] = Dict{String,Any}()
    end
    for solver in SOLVERS[task]
        description, solved = run_solver_on(
            worker, (suite, graph, task, solver), limit_secs
        )
        for (entry, result) in zip(entries, solved)
            merge!(entry, description)
            entry["solvers"][solver] = result
        end
        status = last(solved)["status"]
        if status in ("timeout", "error")
            println("  $solver: $status")
            kill(worker.process, Base.SIGKILL)
            worker = start_worker()
        end
    end
    append!(results, entries)
    return worker
end

function group_orders_agree(entry)
    orders = [
        r["log10_aut"] for
        r in values(entry["solvers"]) if get(r, "log10_aut", nothing) !== nothing
    ]
    return isempty(orders) || maximum(orders) - minimum(orders) < 1e-3
end

function write_results(path, results, metadata)
    verification = Dict(
        "mismatches" => count(!group_orders_agree, results),
        "canonical_invariance_failures" =>
            count(e -> !get(e["solvers"]["gc"], "same_form", true), results),
    )
    write(path, json((; metadata, verification, results)))
    return verification
end

function main(args)
    options = Dict("shard" => "1/1", "limit-secs" => "10")
    for arg in filter(startswith("--"), args)
        name, value = split(arg[3:end] * "=", "=")
        options[name] = value
    end
    output = options["output"]
    if haskey(options, "merge")
        shards = [parsefile(arg) for arg in args if !startswith(arg, "--")]
        numbers = sort([shard["metadata"]["shard"] for shard in shards])
        numbers == 1:first(shards)["metadata"]["shards"] || error("shards are missing")
        # Fails if the shards ran on different processors, Julia versions, or limits.
        metadata = only(unique(delete!(shard["metadata"], "shard") for shard in shards))
        results = reduce(vcat, shard["results"] for shard in shards)
        println(write_results(output, results, metadata))
        return nothing
    end
    graphs = [
        [("everyday", string(i)) for i in eachindex(everyday_corpus())]
        [("edge_colored", string(i)) for i in eachindex(edge_colored_corpus())]
    ]
    if haskey(options, "library")
        append!(graphs, [("library", g) for g in select_library_graphs(options["library"])])
    end
    shard, shards = parse.(Int, split(options["shard"], "/"))
    limit_secs = parse(Float64, options["limit-secs"])
    metadata = Dict(
        "suite" => "comparison",
        "julia_version" => string(VERSION),
        "cpu_model" => strip(first(Sys.cpu_info()).model),
        "relabelings" => 3,
        "timeout_secs" => limit_secs,
        "shard" => shard,
        "shards" => shards,
    )
    results = Dict{String,Any}[]
    # Written first, because there may be more shards than graphs.
    write_results(output, results, metadata)
    worker = start_worker()
    for (suite, graph) in graphs[shard:shards:end], task in ("canon", "aut")
        seconds = @elapsed worker = run_graph!(
            results, worker, suite, graph, task, limit_secs
        )
        println(suite, " ", basename(graph), " ", task, " ", round(seconds; digits=1), " s")
        flush(stdout)
        write_results(output, results, metadata)
    end
    close(worker.process)
    return nothing
end

main(ARGS)
