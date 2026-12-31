#!/usr/bin/env julia
# Multi-solver benchmark runner with automated log10(|Aut|) cross-verification.
#
# Usage:
#   julia --project=benchmarks/solver_suite benchmarks/solver_suite/run_suite.jl \
#       --suite=core|frontier|everyday|mz_aug|edge_colored|dimacs [--dimacs-dir=...] [--directed] \
#       --task=canon|aut|both --solvers=all|gc,... --relabelings=1 \
#       [--seed=20260101] [--filter=REGEX] [--max-graphs=0] \
#       [--timing-secs=0.25] [--timeout-secs=2.0] [--lib-dir=...] \
#       [--verify] [--output=results.json]

using Dates: UTC, format, now
using JSON: json
using Printf: @printf, @sprintf
using Random: MersenneTwister
using Statistics: mean

include(joinpath(@__DIR__, "corpora.jl"))
include(joinpath(@__DIR__, "solvers.jl"))

struct SuiteConfig
    suite::Symbol
    dimacs_dir::String
    directed::Bool
    tasks::Vector{Symbol}
    solvers::Vector{Symbol}
    relabelings::Int
    seed::Int
    filter_rx::Union{Nothing,Regex}
    max_graphs::Int
    timing_secs::Float64
    timeout_secs::Float64
    lib_dir::String
    verify::Bool
    output_path::String
end

function parse_cli_args(args::Vector{String})
    suite = :core
    dimacs_dir = ""
    directed = false
    task_str = "canon"
    solvers_str = "all"
    relabelings = 1
    seed = 20260101
    filter_rx = nothing
    max_graphs = 0
    timing_secs = 0.25
    timeout_secs = 2.0
    lib_dir = get(ENV, "SOLVER_LIB_DIR", joinpath(@__DIR__, "native_libs"))
    verify = false
    output_path = ""

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--verify"
            verify = true
        elseif arg == "--directed"
            directed = true
        elseif arg == "--suite" && i < length(args)
            i += 1
            suite = Symbol(args[i])
            suite in (:core, :frontier, :everyday, :mz_aug, :edge_colored, :dimacs) ||
                error(
                    "Invalid --suite=$suite (expected core, frontier, everyday, mz_aug, edge_colored, or dimacs)",
                )
        elseif startswith(arg, "--suite=")
            suite = Symbol(split(arg, "="; limit=2)[2])
            suite in (:core, :frontier, :everyday, :mz_aug, :edge_colored, :dimacs) ||
                error(
                    "Invalid --suite=$suite (expected core, frontier, everyday, mz_aug, edge_colored, or dimacs)",
                )
        elseif startswith(arg, "--dimacs-dir=")
            dimacs_dir = split(arg, "="; limit=2)[2]
        elseif startswith(arg, "--task=")
            task_str = split(arg, "="; limit=2)[2]
        elseif startswith(arg, "--solvers=")
            solvers_str = split(arg, "="; limit=2)[2]
        elseif startswith(arg, "--relabelings=")
            relabelings = parse(Int, split(arg, "="; limit=2)[2])
            relabelings >= 1 || error("--relabelings must be >= 1")
        elseif startswith(arg, "--seed=")
            seed = parse(Int, split(arg, "="; limit=2)[2])
        elseif startswith(arg, "--filter=")
            pat = split(arg, "="; limit=2)[2]
            filter_rx = isempty(pat) ? nothing : Regex(pat)
        elseif startswith(arg, "--max-graphs=")
            max_graphs = parse(Int, split(arg, "="; limit=2)[2])
        elseif startswith(arg, "--timing-secs=")
            timing_secs = parse(Float64, split(arg, "="; limit=2)[2])
        elseif startswith(arg, "--timeout-secs=")
            timeout_secs = parse(Float64, split(arg, "="; limit=2)[2])
        elseif startswith(arg, "--lib-dir=")
            lib_dir = split(arg, "="; limit=2)[2]
        elseif startswith(arg, "--output=")
            output_path = split(arg, "="; limit=2)[2]
        elseif arg in ("-h", "--help")
            println(
                """
                Usage: run_suite.jl [options]
                  --suite=core|frontier|everyday|mz_aug|edge_colored|dimacs
                                                 Benchmark corpus (default: core)
                  --dimacs-dir=PATH              Directory of DIMACS/bliss files (for --suite=dimacs)
                  --directed                     Interpret DIMACS inputs as directed graphs
                  --task=canon|aut|both          Task to run (default: canon)
                  --solvers=all|gc,...           Comma-separated solvers (default: all)
                  --relabelings=K                Labelings per graph (default: 1)
                  --seed=N                       RNG seed for relabelings (default: 20260101)
                  --filter=REGEX                 Only run graphs whose name matches REGEX
                  --max-graphs=N                 Cap number of graphs (0 = unlimited)
                  --timing-secs=T                Timing budget per graph/solver (default: 0.25)
                  --timeout-secs=T               Single-call threshold (default: 2.0)
                  --lib-dir=PATH                 Native solver .so directory
                  --verify                       Strict cross-verification and 0 B warmed alloc check
                  --output=FILE                  Write structured JSON results to FILE
                """,
            )
            exit(0)
        else
            error("Unknown argument: $arg")
        end
        i += 1
    end

    tasks = if task_str == "canon"
        [:canon]
    elseif task_str == "aut"
        [:aut]
    elseif task_str == "both"
        [:canon, :aut]
    else
        error("Invalid --task=$task_str (expected canon, aut, or both)")
    end

    solvers = if solvers_str == "all"
        collect(ALL_SOLVERS)
    else
        syms = [Symbol(strip(s)) for s in split(solvers_str, ",") if !isempty(strip(s))]
        for s in syms
            s in ALL_SOLVERS ||
                error("Unknown solver '$s'. Valid: $(join(ALL_SOLVERS, ", "))")
        end
        syms
    end

    if suite === :dimacs && isempty(dimacs_dir)
        error("--dimacs-dir=PATH is required when --suite=dimacs")
    end

    return SuiteConfig(
        suite,
        dimacs_dir,
        directed,
        tasks,
        solvers,
        relabelings,
        seed,
        filter_rx,
        max_graphs,
        timing_secs,
        timeout_secs,
        lib_dir,
        verify,
        output_path,
    )
end

function _git_info(repo_dir::String)
    commit = try
        strip(read(Cmd(`git rev-parse --short=12 HEAD`; dir=repo_dir), String))
    catch
        "unknown"
    end
    branch = try
        strip(read(Cmd(`git rev-parse --abbrev-ref HEAD`; dir=repo_dir), String))
    catch
        "unknown"
    end
    dirty = try
        !isempty(strip(read(Cmd(`git status --porcelain`; dir=repo_dir), String)))
    catch
        false
    end
    return (commit=commit, branch=branch, dirty=dirty)
end

function _cpu_model()
    info = Sys.cpu_info()
    return isempty(info) ? "unknown" : strip(info[1].model)
end

function _result_to_dict(r::SolverResult)
    return Dict{String,Any}(
        "status" => String(r.status),
        "time_us" => isfinite(r.time_us) ? r.time_us : nothing,
        "log10_aut" => isfinite(r.log10_aut) ? r.log10_aut : nothing,
        "warm_bytes" => r.warm_bytes >= 0 ? r.warm_bytes : nothing,
        "cold_bytes" => r.cold_bytes >= 0 ? r.cold_bytes : nothing,
        "nodes" => r.nodes >= 0 ? r.nodes : nothing,
        "message" => r.message,
    )
end

function _fmt_us_col(x::Float64)
    isnan(x) && return "        -"
    if x >= 1e5
        return @sprintf("%9.0f", x)
    elseif x >= 1e3
        return @sprintf("%9.1f", x)
    else
        return @sprintf("%9.2f", x)
    end
end

function load_corpus(cfg::SuiteConfig)
    graphs = if cfg.suite === :core
        core_corpus()
    elseif cfg.suite === :frontier
        frontier_corpus()
    elseif cfg.suite === :everyday
        everyday_corpus()
    elseif cfg.suite === :mz_aug
        mz_aug_corpus()
    elseif cfg.suite === :edge_colored
        edge_colored_corpus()
    else
        dimacs_corpus(cfg.dimacs_dir; directed=cfg.directed)
    end
    if cfg.filter_rx !== nothing
        graphs = filter(g -> occursin(cfg.filter_rx, g.name), graphs)
    end
    if cfg.max_graphs > 0 && length(graphs) > cfg.max_graphs
        graphs = graphs[1:cfg.max_graphs]
    end
    return graphs
end

function run_benchmark_suite(cfg::SuiteConfig)
    graphs = load_corpus(cfg)
    lib = open_native_solvers(cfg.lib_dir; requested=cfg.solvers)
    active_solvers = [s for s in cfg.solvers if s in lib.available]

    entries = Dict{String,Any}[]
    mismatches = 0
    canon_inv_failures = 0
    nonzero_warm_allocs = 0

    try
        for task in cfg.tasks
            println(
                "=== Suite: $(cfg.suite) | Task: $(task) | Graphs: $(length(graphs)) | Relabelings: $(cfg.relabelings) ===",
            )
            println("Active solvers: ", join(active_solvers, ", "))

            # Print header
            @printf("%-18s %5s %6s %3s %8s", "Graph", "n", "m", "dir", "log10Aut")
            for s in active_solvers
                @printf(" | %9s", string(s))
            end
            if :gc in active_solvers
                @printf(" | %5s", "wB")
            end
            println()
            println(
                "-"^(48 + 12 * length(active_solvers) + (:gc in active_solvers ? 8 : 0))
            )
            flush(stdout)

            ratios_by_solver = Dict{Symbol,Vector{Float64}}(
                s => Float64[] for s in active_solvers if s !== :gc
            )
            rng = MersenneTwister(cfg.seed)

            for g0 in graphs
                ref_canon_form = nothing
                for r_idx in 1:cfg.relabelings
                    g = r_idx == 1 ? g0 : relabel_random(g0, rng)
                    c_arrays = _prepare_c_arrays(g)

                    solver_results = Dict{Symbol,SolverResult}()
                    ref_log10 = NaN
                    ref_solver = :none

                    for s in active_solvers
                        want_form = (
                            s === :gc &&
                            task === :canon &&
                            cfg.verify &&
                            cfg.relabelings > 1
                        )
                        res, cform = run_solver(
                            s,
                            lib,
                            g,
                            task;
                            timing_secs=cfg.timing_secs,
                            timeout_secs=cfg.timeout_secs,
                            want_form=want_form,
                            c_arrays=c_arrays,
                        )
                        solver_results[s] = res

                        if s === :gc && res.status === :ok
                            if res.warm_bytes != 0
                                nonzero_warm_allocs += 1
                                @warn "Non-zero warmed GC allocation" task graph = g.name warm_bytes =
                                    res.warm_bytes
                            end
                            if task === :canon && want_form && cform !== nothing
                                if r_idx == 1
                                    ref_canon_form = cform
                                elseif cform != ref_canon_form
                                    canon_inv_failures += 1
                                    @warn "Canonical form invariance failure across relabeling" graph =
                                        g.name relabeling = r_idx
                                end
                            end
                        end

                        if res.status === :ok && isfinite(res.log10_aut)
                            if isnan(ref_log10)
                                ref_log10 = res.log10_aut
                                ref_solver = s
                            elseif abs(res.log10_aut - ref_log10) > 1e-3
                                mismatches += 1
                                @warn "log10(|Aut|) mismatch" graph = g.name relabeling =
                                    r_idx ref_solver ref_log10 solver = s got_log10 =
                                    res.log10_aut
                            end
                        end
                    end

                    # Record ratios against GC
                    if haskey(solver_results, :gc) && solver_results[:gc].status === :ok
                        t_gc = solver_results[:gc].time_us
                        for s in active_solvers
                            s === :gc && continue
                            r = solver_results[s]
                            if r.status === :ok && isfinite(r.time_us) && r.time_us > 0
                                push!(ratios_by_solver[s], t_gc / r.time_us)
                            end
                        end
                    end

                    # Print row
                    label = cfg.relabelings == 1 ? g.name : "$(g.name)#$r_idx"
                    lg_str = isnan(ref_log10) ? "       -" : @sprintf("%8.3f", ref_log10)
                    @printf(
                        "%-18s %5d %6d %3s %s",
                        label,
                        g.n,
                        length(g.edges),
                        g.directed ? "dir" : "und",
                        lg_str,
                    )
                    for s in active_solvers
                        r = solver_results[s]
                        @printf(" | %s", _fmt_us_col(r.status === :ok ? r.time_us : NaN))
                    end
                    if :gc in active_solvers
                        wb = solver_results[:gc].warm_bytes
                        @printf(" | %5d", wb)
                    end
                    println()
                    flush(stdout)

                    # Store JSON entry
                    push!(
                        entries,
                        Dict{String,Any}(
                            "name" => g.name,
                            "relabeling" => r_idx,
                            "family" => String(g.family),
                            "n" => g.n,
                            "m" => length(g.edges),
                            "directed" => g.directed,
                            "task" => String(task),
                            "log10_aut" => isfinite(ref_log10) ? ref_log10 : nothing,
                            "solvers" => Dict{String,Any}(
                                string(s) => _result_to_dict(solver_results[s]) for
                                s in active_solvers
                            ),
                        ),
                    )
                end
            end

            # Task summary
            println("-"^80)
            for s in active_solvers
                s === :gc && continue
                rs = ratios_by_solver[s]
                isempty(rs) && continue
                gm = exp(mean(log, rs))
                wins = count(<(1.0), rs)
                @printf(
                    "GC vs %-12s: geomean %5.2fx | wins %3d/%3d | max %6.2fx\n",
                    string(s),
                    gm,
                    wins,
                    length(rs),
                    maximum(rs),
                )
            end
            println()
        end
    finally
        close_native_solvers(lib)
    end

    println(
        "Verification summary: mismatches=$mismatches | " *
        "canonical_invariance_failures=$canon_inv_failures | " *
        "nonzero_warm_allocs=$nonzero_warm_allocs",
    )

    repo_dir = normpath(joinpath(@__DIR__, "..", ".."))
    ginfo = _git_info(repo_dir)
    payload = Dict{String,Any}(
        "metadata" => Dict{String,Any}(
            "timestamp_utc" => format(now(UTC), "yyyy-mm-ddTHH:MM:SSZ"),
            "julia_version" => string(VERSION),
            "os" => string(Sys.KERNEL),
            "arch" => string(Sys.ARCH),
            "cpu_model" => _cpu_model(),
            "cpu_threads" => Sys.CPU_THREADS,
            "git_commit" => ginfo.commit,
            "git_branch" => ginfo.branch,
            "git_dirty" => ginfo.dirty,
            "suite" => String(cfg.suite),
            "dimacs_dir" => cfg.dimacs_dir,
            "tasks" => [String(t) for t in cfg.tasks],
            "solvers_requested" => [String(s) for s in cfg.solvers],
            "solvers_available" => [String(s) for s in active_solvers],
            "relabelings" => cfg.relabelings,
            "seed" => cfg.seed,
            "timing_secs" => cfg.timing_secs,
            "timeout_secs" => cfg.timeout_secs,
        ),
        "verification" => Dict{String,Any}(
            "verified" => cfg.verify,
            "mismatches" => mismatches,
            "canonical_invariance_failures" => canon_inv_failures,
            "nonzero_warm_allocs" => nonzero_warm_allocs,
        ),
        "results" => entries,
    )

    if !isempty(cfg.output_path)
        open(cfg.output_path, "w") do io
            return write(io, json(payload, 2))
        end
        println("Wrote JSON results to: ", cfg.output_path)
    end

    if cfg.verify && (mismatches > 0 || canon_inv_failures > 0 || nonzero_warm_allocs > 0)
        error(
            "Verification failed: mismatches=$mismatches, " *
            "canonical_invariance_failures=$canon_inv_failures, " *
            "nonzero_warm_allocs=$nonzero_warm_allocs",
        )
    end
    return payload
end

function main(args::Vector{String})
    cfg = parse_cli_args(args)
    run_benchmark_suite(cfg)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
