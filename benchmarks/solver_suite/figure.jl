#!/usr/bin/env julia
# Draw the figure of the comparison page from the result file of `compare.jl`.
# Needs CairoMakie and JSON in the active environment.
#
# Usage: julia figure.jl results.json comparison.svg

using CairoMakie
using JSON: parsefile
using Printf: @sprintf
using Statistics: mean

const RIVALS = [
    (key="traces", name="Traces", color=colorant"#d1495b"),
    (key="sparsenauty", name="nauty (sparse)", color=colorant"#e08e2b"),
    (key="densenauty", name="nauty (dense)", color=colorant"#b5892e"),
    (key="bliss", name="bliss", color=colorant"#4a7fb5"),
    (key="dejavu", name="dejavu*", color=colorant"#7b5ea7"),
    (key="sassy_traces", name="sassy + Traces*", color=colorant"#8a8f98"),
    (key="sassy_nauty", name="sassy + nauty*", color=colorant"#8a8f98"),
    (key="sassy_bliss", name="sassy + bliss*", color=colorant"#8a8f98"),
]
const FASTER = colorant"#1f9e89"
const SLOWER = colorant"#d1495b"
const INK = colorant"#1d2733"
const MUTED = colorant"#6b7685"
const GRID = colorant"#e3e7ec"

geometric_mean(values) = exp(mean(log, values))

factor_label(x) = x >= 10 ? @sprintf("%.0f×", x) : @sprintf("%.1f×", x)

# dejavu and sassy find automorphisms only, so they are compared on that task.
rival_task(name) = endswith(name, "*") ? "aut" : "canon"

is_solved(run, solver) = run["solvers"][solver]["status"] == "ok"

# Speedup over every rival for each graph of a suite, averaged over its vertex orderings. Runs that
# one of the two does not finish are left out. Also returns the number of graphs that
# GraphCombinations.jl does not label within the time limit.
function graph_speedups(file, suite)
    runs = Dict{String,Vector{Any}}()
    for run in parsefile(file)["results"]
        run["suite"] == suite || continue
        push!(get!(runs, joinpath(run["family"], run["name"]), []), run)
    end
    speedups = Dict{String,Dict{String,Float64}}()
    unfinished = 0
    for (graph, graph_runs) in runs
        unfinished += !any(r -> r["task"] == "canon" && is_solved(r, "gc"), graph_runs)
        own = Dict{String,Float64}()
        for (; key, name) in RIVALS
            ratios = [
                r["solvers"][key]["time_us"] / r["solvers"]["gc"]["time_us"] for
                r in graph_runs if
                r["task"] == rival_task(name) && is_solved(r, "gc") && is_solved(r, key)
            ]
            isempty(ratios) || (own[key] = geometric_mean(ratios))
        end
        speedups[graph] = own
    end
    return speedups, unfinished
end

function finished_speedups(speedups, key)
    return sort([s[key] for s in values(speedups) if haskey(s, key)])
end

# Vertical offsets that keep points with nearly equal speedup apart. The fullest column fills
# the row.
function spread(ratios; bin=0.055)
    columns = round.(Int, log10.(ratios) ./ bin)
    fullest = maximum(count(==(column), columns) for column in unique(columns))
    step = min(0.11, 0.8 / fullest)
    levels = Dict{Int,Int}()
    return map(columns) do column
        level = levels[column] = get(levels, column, -1) + 1
        return (isodd(level) ? 1 : -1) * cld(level, 2) * step
    end
end

function plain_axis(position; kwargs...)
    ax = Axis(
        position;
        xgridcolor=GRID,
        ygridcolor=GRID,
        xticksvisible=false,
        yticksvisible=false,
        xticklabelcolor=MUTED,
        xticklabelsize=12,
        kwargs...,
    )
    hidespines!(ax)
    return ax
end

function bold!(ax, x, y, text, fontsize; color=INK, align=:center, offset=(0, 0))
    return text!(
        ax, x, y; text, fontsize, color, offset, align=(align, :center), font=:bold
    )
end

# One row per rival, one dot per graph.
function draw_rivals!(position, side_position, library, everyday)
    rows = length(RIVALS)
    speedups = merge(library, everyday)
    all_speedups = reduce(vcat, finished_speedups(speedups, r.key) for r in RIVALS)
    lowest, highest = extrema(all_speedups)
    ax = plain_axis(
        position;
        xscale=log10,
        yreversed=true,
        limits=((min(0.075, lowest / 1.5), 1.5 * highest), (0.5, rows + 0.5)),
        xticks=(
            [0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000],
            ["1000×", "100×", "10×", "equal", "10×", "100×", "1000×", "10000×"],
        ),
        yticks=(1:rows, [r.name for r in RIVALS]),
        yticklabelfont=:bold,
        yticklabelsize=15,
        yticklabelcolor=INK,
        ygridvisible=false,
    )
    vspan!(ax, 1, 1e9; color=(FASTER, 0.06))
    hlines!(ax, 1.5:(rows - 0.5); color=GRID, linewidth=1)
    vlines!(ax, 1; color=INK, linewidth=1.8)
    side = plain_axis(side_position; yreversed=true, limits=((0, 1), (0.5, rows + 0.5)))
    hidedecorations!(side)
    for (row, rival) in enumerate(RIVALS)
        finished = finished_speedups(speedups, rival.key)
        colors = [(ratio < 1 ? SLOWER : FASTER, 0.72) for ratio in finished]
        scatter!(ax, finished, row .+ spread(finished); color=colors, markersize=6)
        for (suite, x, color) in ((everyday, 0.78, MUTED), (library, 0.25, INK))
            average = geometric_mean(finished_speedups(suite, rival.key))
            lines!(ax, [average, average], [row - 0.4, row + 0.4]; color, linewidth=3.5)
            bold!(side, x, row, factor_label(average), 19; color)
        end
    end
    return ax
end

function draw_rivals_header!(position, side_position, limits)
    ax = plain_axis(position; xscale=log10, limits=(limits, (0, 1)), height=20)
    side = plain_axis(side_position; limits=((0, 1), (0, 1)), height=20)
    foreach(hidedecorations!, (ax, side))
    text!(ax, 0.88, 0.5; text="◀ other solver faster", color=MUTED, align=(:right, :center))
    bold!(ax, 1.14, 0.5, "GraphCombinations.jl faster ▶", 13; color=FASTER, align=:left)
    bold!(side, 0.25, 0.5, "library", 13)
    bold!(side, 0.78, 0.5, "small", 13; color=MUTED)
    return nothing
end

# Canonical labeling on all graphs, sorted by the speedup over the fastest rival on each.
function draw_ranking!(position, legend_position, speedups, unfinished)
    labelers = [r.key for r in RIVALS if rival_task(r.name) == "canon"]
    labeled = [graph => filter(p -> p.first in labelers, own) for (graph, own) in speedups]
    ranked = map(filter(!isempty ∘ last, labeled)) do (graph, rivals)
        ratio, key = findmin(rivals)
        return (; ratio, key, name=basename(graph))
    end
    sort!(ranked; by=r -> -r.ratio)
    total = length(ranked)
    best, worst = first(ranked), last(ranked)
    ax = plain_axis(
        position;
        limits=((0.3, total + 0.7), (log2(worst.ratio) - 0.7, log2(best.ratio) + 1.6)),
        yticks=([8, 4, 0, -4, -8], ["256×", "16×", "equal", "16×", "256×"]),
        yticklabelcolor=MUTED,
        yticklabelsize=12,
        xgridvisible=false,
    )
    hidexdecorations!(ax)
    colors = Dict(r.key => r.color for r in RIVALS)
    barplot!(
        ax,
        1:total,
        [log2(r.ratio) for r in ranked];
        color=[r.ratio >= 1 ? FASTER : colors[r.key] for r in ranked],
        gap=total > 200 ? 0 : 0.2,
    )
    hlines!(ax, 0; color=INK, linewidth=1.8)
    wins = count(r -> r.ratio >= 1, ranked)
    # Graphs that only GraphCombinations.jl finishes have no bar, but it is the fastest on them.
    fastest = wins + length(speedups) - unfinished - total
    summary = "fastest on $fastest of $(length(speedups)) graphs"
    bold!(ax, wins / 2, -1.2, summary, 17; color=FASTER)
    bold!(ax, (wins + total) / 2, 1, "another solver wins", 14; color=MUTED)
    best_label = "$(best.name)  $(factor_label(best.ratio))"
    bold!(ax, 1, log2(best.ratio), best_label, 13; align=:left, offset=(0, 12))
    worst_label = "$(worst.name)  $(factor_label(1 / worst.ratio))"
    bold!(ax, total, log2(worst.ratio), worst_label, 13; align=:right, offset=(-10, 6))
    winners = filter(r -> any(x -> x.ratio < 1 && x.key == r.key, ranked), RIVALS)
    Legend(
        legend_position,
        [PolyElement(; color=r.color) for r in winners],
        [r.name for r in winners],
        "Won by:";
        orientation=:horizontal,
        titleposition=:left,
        titlefont=:regular,
        titlecolor=MUTED,
        framevisible=false,
        patchsize=(12, 12),
        halign=:left,
        padding=(0, 0, 0, 0),
        labelsize=13,
        titlesize=13,
    )
    return nothing
end

function heading!(position, title, subtitle; size)
    content = rich(
        rich(title; font=:bold, fontsize=size, color=INK),
        "\n",
        rich(subtitle; fontsize=14, color=MUTED),
    )
    return Label(position, content; halign=:left, justification=:left, lineheight=1.25)
end

function draw_figure((library, unfinished), (everyday, unfinished_everyday))
    set_theme!(; fontsize=13)
    figure = Figure(; size=(1000, 960), figure_padding=(28, 24, 22, 26))
    heading!(
        figure[1, 1:2],
        "GraphCombinations.jl against the C/C++ solvers",
        "Speedup for canonical labeling on $(length(library)) graphs of the nauty and Traces library and $(length(everyday)) small random graphs.\nEvery dot is one graph. The bars are the geometric means of the library (black) and of the small graphs (gray).";
        size=23,
    )
    rivals = draw_rivals!(figure[3, 1], figure[3, 2], library, everyday)
    draw_rivals_header!(figure[2, 1], figure[2, 2], rivals.limits[][1])
    heading!(
        figure[4, 1:2],
        "Canonical labeling against the fastest other solver on each graph",
        "From the largest win to the largest loss.";
        size=18,
    )
    unfinished += unfinished_everyday
    draw_ranking!(figure[5, 1:2], figure[6, 1:2], merge(library, everyday), unfinished)
    Label(
        figure[7, 1:2],
        "* compared on finding automorphisms, because it does not compute a canonical labeling.";
        color=MUTED,
        fontsize=12,
        halign=:left,
    )
    colsize!(figure.layout, 2, Fixed(130))
    rowsize!(figure.layout, 5, Relative(0.27))
    colgap!(figure.layout, 6)
    rowgap!(figure.layout, 10)
    rowgap!(figure.layout, 2, 2)
    rowgap!(figure.layout, 3, 24)
    return figure
end

suites = [graph_speedups(ARGS[1], suite) for suite in ("library", "everyday")]
save(ARGS[2], draw_figure(suites...))
