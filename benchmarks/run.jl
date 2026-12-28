# Run the benchmark suite and write one entry per benchmark in the customSmallerIsBetter
# format of github-action-benchmark (`name`, `value`, `unit`, `extra`), with the CPU model
# recorded in `extra`.
#
# Pull requests, the main tracker, and `make benchmark` all run this script with the same
# flags:
#     julia --project=benchmarks --threads=2 --gcthreads=1 benchmarks/run.jl [output.json]
#
# The suite is loaded from the active project directory (`dirname(Base.active_project())`),
# so a PR comparison runs `base`'s own suite through `head`'s runner. Without an argument,
# entries are saved under `benchmarks/results/` and compared against the previous run.

using BenchmarkTools: BenchmarkTools, allocs, gctime, leaves, median, memory
using Dates: format, now
using JSON: JSON

const SUITE_DIRECTORY = dirname(Base.active_project())
include(joinpath(@__DIR__, "compare.jl"))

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

estimates = if isfile(joinpath(SUITE_DIRECTORY, "benchmarks.jl"))
    include(joinpath(SUITE_DIRECTORY, "benchmarks.jl"))
    BenchmarkTools.tune!(SUITE)
    median(BenchmarkTools.run(SUITE; verbose=false))
else
    # Older base revisions define and execute SUITE inside runbenchmarks.jl.
    include(joinpath(SUITE_DIRECTORY, "runbenchmarks.jl"))
    median(results)
end
entries = benchmark_entries(estimates)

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

if isempty(ARGS)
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
    write(ARGS[1], JSON.json(entries))
    print(
        comparison(
            Dict{String,Any}(),
            Dict{String,Any}(entry["name"] => entry for entry in entries),
        ),
    )
end
