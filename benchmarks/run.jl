# Run the benchmark suite and write one entry per benchmark in the customSmallerIsBetter
# format of github-action-benchmark (`name`, `value`, `unit`, `extra`), with the CPU model
# recorded in `extra`.
#
# Pull requests, the main tracker, and `make benchmark` all run this script with the same
# flags:
#     julia --project=benchmarks --threads=2 --gcthreads=1 benchmarks/run.jl [--filter=names.txt] [output.json]
#
# The suite is loaded from the active project directory (`dirname(Base.active_project())`),
# so a PR comparison runs `base`'s own suite through `head`'s runner. Without an output
# path, entries are saved under `benchmarks/results/` and compared against the previous run.

using BenchmarkTools: BenchmarkGroup, BenchmarkTools, allocs, gctime, leaves, median, memory
using Dates: format, now
using JSON: JSON

const SUITE_DIRECTORY = dirname(Base.active_project())
include(joinpath(@__DIR__, "compare.jl"))

function _parse_run_args(args::Vector{String})
    filter_path = nothing
    output_path = nothing
    for arg in args
        if startswith(arg, "--filter=")
            filter_path = String(split(arg, '='; limit=2)[2])
        elseif output_path === nothing
            output_path = arg
        else
            throw(ArgumentError("Unexpected argument: $arg"))
        end
    end
    return filter_path, output_path
end

function _filter_suite!(
    group::BenchmarkGroup, allowed::Set{String}, prefix::String=""
)::Bool
    for key in collect(keys(group))
        name = isempty(prefix) ? string(key) : string(prefix, "/", key)
        val = group[key]
        if val isa BenchmarkGroup
            _filter_suite!(val, allowed, name) || delete!(group, key)
        elseif !(name in allowed)
            delete!(group, key)
        end
    end
    return !isempty(group)
end

function benchmark_entries(estimates)
    cpu = Sys.cpu_info()[1].model
    return map(sort(collect(leaves(estimates)); by=first)) do (path, est)
        extra = "gctime=$(gctime(est))\nmemory=$(memory(est))\nallocs=$(allocs(est))\ncpu=$(cpu)"
        return Dict{String,Any}(
            "name" => join(path, "/"),
            "value" => BenchmarkTools.time(est),
            "unit" => "ns",
            "extra" => extra,
        )
    end
end

filter_path, output_path = _parse_run_args(copy(ARGS))
allowed_names = if filter_path !== nothing
    Set{String}(strip(line) for line in eachline(filter_path) if !isempty(strip(line)))
else
    nothing
end

estimates = if isfile(joinpath(SUITE_DIRECTORY, "benchmarks.jl"))
    include(joinpath(SUITE_DIRECTORY, "benchmarks.jl"))
    if allowed_names !== nothing
        _filter_suite!(SUITE, allowed_names)
    end
    if isempty(SUITE)
        BenchmarkGroup()
    else
        BenchmarkTools.tune!(SUITE)
        median(BenchmarkTools.run(SUITE; verbose=false))
    end
else
    # Older base revisions define and execute SUITE inside runbenchmarks.jl.
    include(joinpath(SUITE_DIRECTORY, "runbenchmarks.jl"))
    median(results)
end

entries = benchmark_entries(estimates)
if allowed_names !== nothing
    entries = filter(e -> e["name"] in allowed_names, entries)
end

const RESULTS = joinpath(@__DIR__, "results")

function previous_entries()
    isdir(RESULTS) || return Dict{String,Any}()
    files = sort(
        filter(
            f -> occursin(r"^\d{4}-\d{2}-\d{2}_\d{6}_.*\.json$", basename(f)),
            readdir(RESULTS; join=true),
        ),
    )
    return isempty(files) ? Dict{String,Any}() : read_entries(last(files))
end

if output_path === nothing
    previous = previous_entries()
    commit = readchomp(Cmd(`git rev-parse --short HEAD`; dir=SUITE_DIRECTORY))
    mkpath(RESULTS)
    write(
        joinpath(RESULTS, format(now(), "yyyy-mm-dd_HHMMSS") * "_" * commit * ".json"),
        JSON.json(entries),
    )
    print(
        comparison(previous, Dict{String,Any}(entry["name"] => entry for entry in entries))
    )
else
    write(output_path, JSON.json(entries))
    print(
        comparison(
            Dict{String,Any}(),
            Dict{String,Any}(entry["name"] => entry for entry in entries),
        ),
    )
end
