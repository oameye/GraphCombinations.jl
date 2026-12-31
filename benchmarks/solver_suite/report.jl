#!/usr/bin/env julia
# Generate Markdown comparison tables and Dolan-More performance profiles from results.json.
#
# Usage:
#   julia --project=benchmarks/solver_suite benchmarks/solver_suite/report.jl results.json \
#       [--task=canon|aut] [--profile-csv=profile.csv] [--par2-timeout-us=2000000] [--out=report.md]

using JSON: parsefile
using Printf: @sprintf
using Statistics: mean

const CANON_REFS = ("densenauty", "sparsenauty", "traces", "bliss")
const ALL_REFS = (
    "densenauty",
    "sparsenauty",
    "traces",
    "bliss",
    "dejavu",
    "sassy_traces",
    "sassy_nauty",
    "sassy_bliss",
)

function gmean(xs::AbstractVector{Float64})
    isempty(xs) && return NaN
    return exp(mean(log, xs))
end

function fmt_ratio(r::Float64)
    isnan(r) && return "-"
    return @sprintf("%.2fx", r)
end

function fmt_us(x::Float64)
    isnan(x) && return "-"
    if x >= 1e6
        return @sprintf("%.2f s", x * 1e-6)
    elseif x >= 1e3
        return @sprintf("%.2f ms", x * 1e-3)
    else
        return @sprintf("%.1f us", x)
    end
end

function parse_report_args(args::Vector{String})
    isempty(args) && error(
        "Usage: report.jl <results.json> [--task=canon|aut] [--profile-csv=...] " *
        "[--par2-timeout-us=...] [--out=...]",
    )
    input_path = args[1]
    task_filter = ""
    profile_csv = ""
    par2_timeout_us = NaN
    out_path = ""
    for arg in args[2:end]
        if startswith(arg, "--task=")
            task_filter = String(split(arg, "="; limit=2)[2])
        elseif startswith(arg, "--profile-csv=")
            profile_csv = String(split(arg, "="; limit=2)[2])
        elseif startswith(arg, "--par2-timeout-us=")
            par2_timeout_us = parse(Float64, split(arg, "="; limit=2)[2])
        elseif startswith(arg, "--out=")
            out_path = String(split(arg, "="; limit=2)[2])
        else
            error("Unknown option: $arg")
        end
    end
    return (
        input_path=input_path,
        task_filter=task_filter,
        profile_csv=profile_csv,
        par2_timeout_us=par2_timeout_us,
        out_path=out_path,
    )
end

function extract_solver_time(entry, solver::String)
    solvers = get(entry, "solvers", nothing)
    solvers === nothing && return (NaN, "missing")
    rec = get(solvers, solver, nothing)
    rec === nothing && return (NaN, "missing")
    status = String(get(rec, "status", "error"))
    t = get(rec, "time_us", nothing)
    if status == "ok" && t !== nothing
        val = Float64(t)
        isfinite(val) && val > 0 && return (val, "ok")
    end
    return (NaN, status)
end

function compute_par2(entries::Vector, solver::String, timeout_us::Float64)
    # Graphs a solver does not support are left out, not counted as timeouts.
    total = 0.0
    attempted = 0
    for e in entries
        t, status = extract_solver_time(e, solver)
        status in ("skipped", "missing") && continue
        attempted += 1
        if status == "ok" && isfinite(t) && t <= timeout_us
            total += t
        else
            total += 2.0 * timeout_us
        end
    end
    return attempted == 0 ? NaN : total / attempted
end

function build_task_section(
    io::IO, entries::Vector, task::String, par2_timeout_us::Float64; profile_csv::String=""
)
    println(io, "## Task: `", task, "` (", length(entries), " graph runs)")
    println(io)

    # Determine which solvers appeared with at least one :ok run
    present_solvers = String[]
    for s in ("gc", ALL_REFS...)
        if any(e -> extract_solver_time(e, s)[2] == "ok", entries)
            push!(present_solvers, s)
        end
    end
    ref_solvers = filter(s -> s != "gc", present_solvers)

    # Overall summary table
    if "gc" in present_solvers && !isempty(ref_solvers)
        println(io, "### Overall comparison against GraphCombinations (`gc`)")
        println(io)
        println(
            io,
            "| Reference solver | Common graphs | Geomean (`GC / ref`) | Speedup (`ref / GC`) | Wins (`GC < ref`) | Worst ratio | Only GC / only ref finishes | Ref PAR-2 |",
        )
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|")

        for ref in ref_solvers
            ratios = Float64[]
            only_gc = only_ref = 0
            for e in entries
                t_gc, s_gc = extract_solver_time(e, "gc")
                t_r, s_r = extract_solver_time(e, ref)
                if s_gc == "ok" && s_r == "ok"
                    push!(ratios, t_gc / t_r)
                end
                only_gc += s_gc == "ok" && s_r in ("timeout", "error")
                only_ref += s_r == "ok" && s_gc in ("timeout", "error")
            end
            isempty(ratios) && continue
            gm = gmean(ratios)
            wins = count(<(1.0), ratios)
            worst = maximum(ratios)
            par2 = compute_par2(entries, ref, par2_timeout_us)
            println(
                io,
                @sprintf(
                    "| `%s` | %d | **%.2fx** | %.2fx | %d / %d | %.2fx | %d / %d | %s |",
                    ref,
                    length(ratios),
                    gm,
                    1.0 / gm,
                    wins,
                    length(ratios),
                    worst,
                    only_gc,
                    only_ref,
                    fmt_us(par2),
                ),
            )
        end

        # Best canonicalizer and best overall reference rows
        for (label, pool) in
            (("best_canon", collect(CANON_REFS)), ("best_all", collect(ALL_REFS)))
            ratios = Float64[]
            for e in entries
                t_gc, s_gc = extract_solver_time(e, "gc")
                s_gc == "ok" || continue
                best_t = Inf
                for ref in pool
                    t_r, s_r = extract_solver_time(e, ref)
                    if s_r == "ok" && t_r < best_t
                        best_t = t_r
                    end
                end
                isfinite(best_t) && push!(ratios, t_gc / best_t)
            end
            isempty(ratios) && continue
            gm = gmean(ratios)
            wins = count(<(1.0), ratios)
            worst = maximum(ratios)
            println(
                io,
                @sprintf(
                    "| `%s` | %d | **%.2fx** | %.2fx | %d / %d | %.2fx | - | - |",
                    label,
                    length(ratios),
                    gm,
                    1.0 / gm,
                    wins,
                    length(ratios),
                    worst,
                ),
            )
        end
        println(io)
    end

    # Standalone solver timing + PAR-2 summary (useful even when only gc ran)
    println(
        io,
        "### Per-solver runtime and PAR-2 summary (timeout = ",
        fmt_us(par2_timeout_us),
        ")",
    )
    println(io)
    println(io, "| Solver | Solved | Geomean time | Median time | PAR-2 |")
    println(io, "|---|---:|---:|---:|---:|")
    for s in present_solvers
        times = Float64[]
        for e in entries
            t, st = extract_solver_time(e, s)
            st == "ok" && push!(times, t)
        end
        sort!(times)
        med = isempty(times) ? NaN : times[(length(times) + 1) ÷ 2]
        par2 = compute_par2(entries, s, par2_timeout_us)
        println(
            io,
            @sprintf(
                "| `%s` | %d / %d | %s | %s | %s |",
                s,
                length(times),
                length(entries),
                fmt_us(gmean(times)),
                fmt_us(med),
                fmt_us(par2),
            ),
        )
    end
    println(io)

    # Per-family geometric mean table
    families = String[]
    for e in entries
        fam = String(get(e, "family", "unknown"))
        fam in families || push!(families, fam)
    end

    println(io, "### Per-family geometric means")
    println(io)
    if "gc" in present_solvers && !isempty(ref_solvers)
        cols = ["Family", "Count", "`gc` (geomean)"]
        for ref in ref_solvers
            push!(cols, "`gc / $ref`")
        end
        push!(cols, "`gc / best`")
        println(io, "| ", join(cols, " | "), " |")
        println(io, "|---|---:", repeat("|---:", length(cols) - 2), "|")
        for fam in families
            sub = filter(e -> String(get(e, "family", "unknown")) == fam, entries)
            gc_times = Float64[]
            for e in sub
                t, st = extract_solver_time(e, "gc")
                st == "ok" && push!(gc_times, t)
            end
            row = [fam, string(length(sub)), fmt_us(gmean(gc_times))]
            for ref in ref_solvers
                rs = Float64[]
                for e in sub
                    t_gc, s_gc = extract_solver_time(e, "gc")
                    t_r, s_r = extract_solver_time(e, ref)
                    if s_gc == "ok" && s_r == "ok"
                        push!(rs, t_gc / t_r)
                    end
                end
                push!(row, fmt_ratio(gmean(rs)))
            end
            best_rs = Float64[]
            for e in sub
                t_gc, s_gc = extract_solver_time(e, "gc")
                s_gc == "ok" || continue
                bt = Inf
                for ref in ref_solvers
                    t_r, s_r = extract_solver_time(e, ref)
                    if s_r == "ok" && t_r < bt
                        bt = t_r
                    end
                end
                isfinite(bt) && push!(best_rs, t_gc / bt)
            end
            push!(row, fmt_ratio(gmean(best_rs)))
            println(io, "| ", join(row, " | "), " |")
        end
    else
        println(io, "| Family | Count | `gc` geomean |")
        println(io, "|---|---:|---:|")
        for fam in families
            sub = filter(e -> String(get(e, "family", "unknown")) == fam, entries)
            gc_times = Float64[]
            for e in sub
                t, st = extract_solver_time(e, "gc")
                st == "ok" && push!(gc_times, t)
            end
            println(io, "| ", fam, " | ", length(sub), " | ", fmt_us(gmean(gc_times)), " |")
        end
    end
    println(io)

    # Dolan-More performance profile (when >= 2 solvers are present)
    if length(present_solvers) >= 2
        best_per_entry = Float64[]
        for e in entries
            bt = Inf
            for s in present_solvers
                t, st = extract_solver_time(e, s)
                if st == "ok" && t < bt
                    bt = t
                end
            end
            push!(best_per_entry, bt)
        end

        taus_table = [1.0, 1.25, 1.5, 2.0, 4.0, 10.0, 50.0]
        println(
            io, "### Dolan-More performance profile (fraction solved within `tau * best`)"
        )
        println(io)
        header = ["Solver"; [@sprintf("`tau=%.2g`", t) for t in taus_table]]
        println(io, "| ", join(header, " | "), " |")
        println(io, "|---", repeat("|---:", length(taus_table)), "|")

        n_total = length(entries)
        for s in present_solvers
            ratios = Float64[]
            for (idx, e) in enumerate(entries)
                bt = best_per_entry[idx]
                t, st = extract_solver_time(e, s)
                if st == "ok" && isfinite(bt)
                    push!(ratios, t / bt)
                else
                    push!(ratios, Inf)
                end
            end
            vals = [
                @sprintf("%.3f", count(r -> r <= tau, ratios) / n_total) for
                tau in taus_table
            ]
            println(io, "| `", s, "` | ", join(vals, " | "), " |")
        end
        println(io)

        if !isempty(profile_csv)
            taus_csv = [10.0^x for x in range(0.0, 2.5; length=101)]
            open(profile_csv, "w") do csv_io
                println(csv_io, join(["tau"; present_solvers], ","))
                solver_ratios = Dict{String,Vector{Float64}}()
                for s in present_solvers
                    rs = Float64[]
                    for (idx, e) in enumerate(entries)
                        bt = best_per_entry[idx]
                        t, st = extract_solver_time(e, s)
                        push!(rs, (st == "ok" && isfinite(bt)) ? (t / bt) : Inf)
                    end
                    solver_ratios[s] = rs
                end
                for tau in taus_csv
                    row = [@sprintf("%.6f", tau)]
                    for s in present_solvers
                        frac = count(r -> r <= tau, solver_ratios[s]) / n_total
                        push!(row, @sprintf("%.6f", frac))
                    end
                    println(csv_io, join(row, ","))
                end
            end
        end
    end
end

function generate_report(
    input_path::String;
    task_filter::String="",
    profile_csv::String="",
    par2_timeout_us::Float64=NaN,
    out_path::String="",
)
    data = parsefile(input_path)
    meta = get(data, "metadata", Dict{String,Any}())
    verif = get(data, "verification", Dict{String,Any}())
    results = get(data, "results", Any[])

    timeout_us = if isfinite(par2_timeout_us)
        par2_timeout_us
    else
        Float64(get(meta, "timeout_secs", 2.0)) * 1e6
    end

    buf = IOBuffer()
    println(buf, "# Solver Suite Benchmark Report")
    println(buf)
    println(buf, "- **Suite**: `", get(meta, "suite", "unknown"), "`")
    println(buf, "- **Timestamp (UTC)**: `", get(meta, "timestamp_utc", "unknown"), "`")
    println(buf, "- **Julia**: `", get(meta, "julia_version", "unknown"), "`")
    println(
        buf,
        "- **CPU**: ",
        get(meta, "cpu_model", "unknown"),
        " (",
        get(meta, "arch", "unknown"),
        ")",
    )
    println(
        buf,
        "- **Git commit**: `",
        get(meta, "git_commit", "unknown"),
        "` (`",
        get(meta, "git_branch", "unknown"),
        "`)",
    )
    println(buf, "- **Relabelings per graph**: ", get(meta, "relabelings", 1))
    println(
        buf,
        "- **Verification**: ",
        get(verif, "mismatches", 0),
        " `log10(|Aut|)` mismatches, ",
        get(verif, "canonical_invariance_failures", 0),
        " canonical invariance failures, ",
        get(verif, "nonzero_warm_allocs", 0),
        " non-zero warmed `canonicalize!` allocations",
    )
    println(buf)

    # Suites are never averaged together.
    suite_of(r) = String(get(r, "suite", get(meta, "suite", "unknown")))
    task_of(r) = String(get(r, "task", "canon"))
    isempty(task_filter) || filter!(r -> task_of(r) == task_filter, results)
    sections = unique((suite_of(r), task_of(r)) for r in results)
    for (suite, task) in sections
        sub = filter(r -> (suite_of(r), task_of(r)) == (suite, task), results)
        base, ext = splitext(profile_csv)
        csv = if isempty(base) || length(sections) == 1
            profile_csv
        else
            "$(base)_$(suite)_$(task)$(ext)"
        end
        println(buf, "# Suite: `", suite, "`\n")
        build_task_section(buf, sub, task, timeout_us; profile_csv=csv)
        println(buf)
    end

    md = String(take!(buf))
    if !isempty(out_path)
        write(out_path, md)
    else
        print(md)
    end
    return md
end

function main(args::Vector{String})
    opts = parse_report_args(args)
    generate_report(
        opts.input_path;
        task_filter=opts.task_filter,
        profile_csv=opts.profile_csv,
        par2_timeout_us=opts.par2_timeout_us,
        out_path=opts.out_path,
    )
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
