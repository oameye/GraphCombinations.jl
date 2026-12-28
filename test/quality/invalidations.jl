# Gate on method invalidations triggered by loading `GraphCombinations`
# (and its weak-dependency extensions).
#
# All weak dependencies are preloaded first so the measurement isolates
# invalidations caused by `GraphCombinations` itself, without adding a test
# dependency on `SnoopCompileCore`.

using Test

const REPO_ROOT = dirname(dirname(@__DIR__))
const REPO_SRC = joinpath(REPO_ROOT, "src", "")
const REPO_EXT = joinpath(REPO_ROOT, "ext", "")
const MAX_TOTAL_INVALIDATIONS = 0

struct InvalidationGroup
    method::Method
    reason::String
    roots::Vector{Core.MethodInstance}
    backedges::Vector{Core.MethodInstance}
end

function is_package_owned(m::Method)::Bool
    raw = string(m.file)
    isabspath(raw) || return false
    file = normpath(raw)
    return startswith(file, REPO_SRC) || startswith(file, REPO_EXT)
end

function parse_invalidations(raw::Vector{Any})
    groups = InvalidationGroup[]
    pending_roots = Core.MethodInstance[]
    pending_backedges = Core.MethodInstance[]
    i = 1
    n = length(raw)
    while i <= n
        item = raw[i]
        if i < n
            tag = raw[i + 1]
            if item isa Core.MethodInstance && tag isa Integer
                push!(pending_backedges, item)
                i += 2
                continue
            elseif item isa Core.MethodInstance && tag isa AbstractString
                push!(pending_roots, item)
                i += 2
                continue
            elseif item isa Method && tag isa AbstractString
                if !isempty(pending_roots) || !isempty(pending_backedges)
                    push!(
                        groups,
                        InvalidationGroup(
                            item, String(tag), copy(pending_roots), copy(pending_backedges)
                        ),
                    )
                    empty!(pending_roots)
                    empty!(pending_backedges)
                end
                i += 2
                continue
            elseif tag isa AbstractString
                i += 2
                continue
            end
        end
        i += 1
    end
    return (;
        groups, unattributed_roots=pending_roots, unattributed_backedges=pending_backedges
    )
end

function preload_dependencies(proj::Dict{String,Any})::Nothing
    for section in ("deps", "weakdeps")
        haskey(proj, section) || continue
        for (name, uuid) in sort!(collect(proj[section]); by=first)
            Base.require(Base.PkgId(Base.UUID(uuid), name))
        end
    end
    return nothing
end

function capture_load_invalidations()::Vector{Any}
    proj = Base.parsed_toml(joinpath(REPO_ROOT, "Project.toml"))
    pkg_id = Base.PkgId(Base.UUID(proj["uuid"]), proj["name"])
    haskey(Base.loaded_modules, pkg_id) && error(
        "GraphCombinations is already loaded; run test/quality/invalidations.jl in a fresh Julia session",
    )
    preload_dependencies(proj)
    raw = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
    try
        @eval using GraphCombinations
    finally
        ccall(:jl_debug_method_invalidation, Any, (Cint,), 0)
    end
    return raw::Vector{Any}
end

const RAW_INVALIDATIONS = capture_load_invalidations()
const PARSED = parse_invalidations(RAW_INVALIDATIONS)

@testset "Load-time method invalidation ceiling" begin
    pkg_groups = filter(g -> is_package_owned(g.method), PARSED.groups)
    pkg_invalidations = sum(g -> length(g.backedges), pkg_groups; init=0)
    total_invalidations =
        sum(g -> length(g.backedges), PARSED.groups; init=0) +
        length(PARSED.unattributed_backedges)
    total_roots =
        sum(g -> length(g.roots), PARSED.groups; init=0) + length(PARSED.unattributed_roots)

    if !isempty(pkg_groups) || total_invalidations > MAX_TOTAL_INVALIDATIONS
        for g in PARSED.groups
            @info "load invalidation group" method = string(g.method) file = string(
                g.method.file
            ) package_owned = is_package_owned(g.method) roots = length(g.roots) backedges = length(
                g.backedges
            )
        end
    end

    @test isempty(pkg_groups)
    @test pkg_invalidations == 0
    @test isempty(PARSED.unattributed_backedges)
    @test isempty(PARSED.unattributed_roots)
    @test total_invalidations <= MAX_TOTAL_INVALIDATIONS
    @test total_roots <= MAX_TOTAL_INVALIDATIONS
end
