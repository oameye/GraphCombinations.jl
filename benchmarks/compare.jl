# Compare two runs of `benchmarks/run.jl` as a Markdown table: every benchmark with its
# value in both runs and the `head / base` ratio. Optionally writes flagged regressions
# (`head / base > fail_ratio` and `head - base >= min_delta_ns`) and gates exit status
# after an optional reverse-order confirmation pass (`--confirm-base` / `--confirm-head`).
#
# Usage:
#   julia --project=benchmarks benchmarks/compare.jl [options] base.json head.json
# Options:
#   --fail-ratio=1.35          Ratio threshold for flagging regressions (default: 1.35)
#   --min-delta-ns=1000        Minimum absolute slowdown in ns (default: 1000.0 = 1 us)
#   --write-flagged=FILE       Write flagged benchmark names (one per line) to FILE
#   --confirm-base=FILE        Reverse-order confirmation base JSON
#   --confirm-head=FILE        Reverse-order confirmation head JSON
#   --check                    Exit with status 1 if any confirmed regression is present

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

function value_ns(entry)::Float64
    unit, value = entry["unit"], Float64(entry["value"])
    unit == "ns" && return value
    unit == "s" && return 1.0e9 * value
    return value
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

function is_regression_pair(
    b_entry, h_entry, fail_ratio::Float64, min_delta_ns::Float64
)::Bool
    b_ns = value_ns(b_entry)
    h_ns = value_ns(h_entry)
    b_ns > 0.0 || return false
    return (h_ns / b_ns > fail_ratio) && ((h_ns - b_ns) >= min_delta_ns)
end

function flagged_benchmarks(
    base::Dict{String,Any},
    head::Dict{String,Any};
    fail_ratio::Float64=1.35,
    min_delta_ns::Float64=1000.0,
)::Vector{String}
    flagged = String[]
    for name in sort(collect(intersect(keys(base), keys(head))))
        if is_regression_pair(base[name], head[name], fail_ratio, min_delta_ns)
            push!(flagged, name)
        end
    end
    return flagged
end

function comparison_report(
    base::Dict{String,Any},
    head::Dict{String,Any};
    fail_ratio::Float64=1.35,
    min_delta_ns::Float64=1000.0,
    confirm_base::Union{Nothing,Dict{String,Any}}=nothing,
    confirm_head::Union{Nothing,Dict{String,Any}}=nothing,
)
    io = IOBuffer()
    println(io, "CPU: base $(cpu_model(base)), head $(cpu_model(head))\n")
    has_confirm = confirm_base !== nothing && confirm_head !== nothing
    if has_confirm
        println(io, "| benchmark | base | head | head / base | confirm | status |")
        println(io, "|:--|--:|--:|--:|--:|:--|")
    else
        println(io, "| benchmark | base | head | head / base | status |")
        println(io, "|:--|--:|--:|--:|:--|")
    end

    confirmed_regressions = String[]
    for name in sort(collect(union(keys(base), keys(head))))
        has_both = haskey(base, name) && haskey(head, name)
        b_str = haskey(base, name) ? format_value(base[name]) : ""
        h_str = haskey(head, name) ? format_value(head[name]) : ""
        r_str = if has_both && value_ns(base[name]) > 0.0
            string(round(value_ns(head[name]) / value_ns(base[name]); digits=3))
        else
            ""
        end

        flagged1 =
            has_both && is_regression_pair(base[name], head[name], fail_ratio, min_delta_ns)
        c_str = ""
        status = ""
        if flagged1
            if has_confirm && haskey(confirm_base, name) && haskey(confirm_head, name)
                cb = confirm_base[name]
                ch = confirm_head[name]
                c_str = if value_ns(cb) > 0.0
                    string(round(value_ns(ch) / value_ns(cb); digits=3))
                else
                    ""
                end
                if is_regression_pair(cb, ch, fail_ratio, min_delta_ns)
                    status = "REGRESSION"
                    push!(confirmed_regressions, name)
                else
                    status = "noise (unconfirmed)"
                end
            else
                status = "REGRESSION"
                push!(confirmed_regressions, name)
            end
        elseif has_both &&
            value_ns(base[name]) > 0.0 &&
            (value_ns(head[name]) / value_ns(base[name]) < inv(fail_ratio)) &&
            ((value_ns(base[name]) - value_ns(head[name])) >= min_delta_ns)
            status = "faster"
        end

        if has_confirm
            println(io, "| $name | $b_str | $h_str | $r_str | $c_str | $status |")
        else
            println(io, "| $name | $b_str | $h_str | $r_str | $status |")
        end
    end

    if !isempty(confirmed_regressions)
        println(
            io,
            "\nConfirmed warm regressions (> $(fail_ratio)x and >= $(prettytime(min_delta_ns)) delta): $(length(confirmed_regressions))",
        )
    end
    return String(take!(io)), confirmed_regressions
end

function comparison(base, head)
    table, _ = comparison_report(base, head)
    return table
end

function _main_compare(args::Vector{String})
    fail_ratio = 1.35
    min_delta_ns = 1000.0
    write_flagged = nothing
    confirm_base_path = nothing
    confirm_head_path = nothing
    do_check = false
    positional = String[]

    for arg in args
        if startswith(arg, "--fail-ratio=")
            fail_ratio = parse(Float64, split(arg, '='; limit=2)[2])
        elseif startswith(arg, "--min-delta-ns=")
            min_delta_ns = parse(Float64, split(arg, '='; limit=2)[2])
        elseif startswith(arg, "--write-flagged=")
            write_flagged = String(split(arg, '='; limit=2)[2])
        elseif startswith(arg, "--confirm-base=")
            confirm_base_path = String(split(arg, '='; limit=2)[2])
        elseif startswith(arg, "--confirm-head=")
            confirm_head_path = String(split(arg, '='; limit=2)[2])
        elseif arg == "--check"
            do_check = true
        else
            push!(positional, arg)
        end
    end

    length(positional) == 2 || error("Expected 2 positional arguments: base.json head.json")
    base = read_entries(positional[1])
    head = read_entries(positional[2])

    if write_flagged !== nothing
        flagged = flagged_benchmarks(base, head; fail_ratio, min_delta_ns)
        write(write_flagged, isempty(flagged) ? "" : join(flagged, '\n') * "\n")
        return 0
    end

    confirm_base = confirm_base_path !== nothing ? read_entries(confirm_base_path) : nothing
    confirm_head = confirm_head_path !== nothing ? read_entries(confirm_head_path) : nothing
    table, regressions = comparison_report(
        base, head; fail_ratio, min_delta_ns, confirm_base, confirm_head
    )
    print(table)
    if do_check && !isempty(regressions)
        println(stderr, "Confirmed warm runtime regressions:")
        for name in regressions
            println(stderr, "  - ", name)
        end
        return 1
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(_main_compare(copy(ARGS)))
end
