# Compare two runs of `benchmarks/run.jl` as a Markdown table: every benchmark with its
# value in both runs and the `head / base` ratio. Report only.
# Usage: julia --project=benchmarks benchmarks/compare.jl base.json head.json

using BenchmarkTools: prettytime
using JSON: JSON

function read_entries(path)
    return Dict{String,Any}(entry["name"] => entry for entry in JSON.parsefile(path))
end

function extra_fields(entry)
    fields = Dict{String,String}()
    for line in split(entry["extra"], '\n'; keepempty=false)
        parts = split(line, '='; limit=2)
        length(parts) == 2 && (fields[parts[1]] = parts[2])
    end
    return fields
end

function format_value(entry)
    unit, value = entry["unit"], entry["value"]
    unit == "ns" && return prettytime(value)
    unit == "s" && return prettytime(1.0e9 * value)
    return string(round(Int, value), " ", unit)
end

function cpu_model(entries)
    isempty(entries) && return "none"
    fields = extra_fields(first(values(entries)))
    return get(fields, "cpu", "unknown")
end

function comparison(base, head)
    io = IOBuffer()
    println(io, "CPU: base $(cpu_model(base)), head $(cpu_model(head))\n")
    println(io, "| benchmark | base | head | head / base |")
    println(io, "|:--|--:|--:|--:|")
    for name in sort(collect(union(keys(base), keys(head))))
        b = haskey(base, name) ? format_value(base[name]) : ""
        h = haskey(head, name) ? format_value(head[name]) : ""
        r = if haskey(base, name) && haskey(head, name)
            string(round(head[name]["value"] / base[name]["value"]; digits=3))
        else
            ""
        end
        println(io, "| $name | $b | $h | $r |")
    end
    return String(take!(io))
end

if abspath(PROGRAM_FILE) == @__FILE__
    print(comparison(read_entries(ARGS[1]), read_entries(ARGS[2])))
end
