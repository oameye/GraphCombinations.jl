# Permanent codebase hygiene gate:
# 1. Zero `Union{Nothing, ...}` / `Union{..., Nothing}` patterns across `src/`, `ext/`, `cabi/src/`.
# 2. Zero leading-underscore (`_*`) top-level definitions or struct fields across `src/`, `ext/`, `cabi/src/`.
# 3. Every `GraphCombinations` symbol referenced from `ext/*.jl` must be `export`ed or `public`.

using Test
using GraphCombinations

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const SCAN_DIRS = ("src", "ext", "cabi/src")
const UNION_NOTHING_REGEX = r"\bUnion\{[^}]*\bNothing\b[^}]*\}"

function collect_julia_files(root::String, dirs)::Vector{String}
    files = String[]
    for rel in dirs
        dir = joinpath(root, rel)
        isdir(dir) || continue
        for (cur, _, names) in walkdir(dir)
            for name in names
                endswith(name, ".jl") && push!(files, joinpath(cur, name))
            end
        end
    end
    sort!(files)
    return files
end

is_leading_underscore(sym::Symbol)::Bool = begin
    s = String(sym)
    startswith(s, "_") && s != "_"
end

function extract_defined_symbol(ex)
    if ex isa Symbol
        return ex
    elseif ex isa Expr
        if ex.head == :where || ex.head == :curly || ex.head == :(::) || ex.head == :(<:)
            return extract_defined_symbol(ex.args[1])
        elseif ex.head == :call
            return extract_defined_symbol(ex.args[1])
        elseif ex.head == :.
            # Qualified name like `Base.foo` or `GC.foo` -> check the final member symbol.
            rhs = ex.args[end]
            return rhs isa QuoteNode ? rhs.value : extract_defined_symbol(rhs)
        end
    end
    return nothing
end

function check_union_nothing_ast!(violations::Vector{String}, relpath::String, ex)::Nothing
    ex isa Expr || return nothing
    if ex.head == :curly && !isempty(ex.args)
        head_sym = ex.args[1]
        is_union =
            head_sym === :Union || (
                head_sym isa Expr &&
                head_sym.head == :. &&
                head_sym.args[end] == QuoteNode(:Union)
            )
        if is_union
            for arg in ex.args[2:end]
                if arg === :Nothing ||
                    (arg isa Expr && arg.head == :. && arg.args[end] == QuoteNode(:Nothing))
                    push!(violations, "$relpath: AST contains $(ex)")
                    break
                end
            end
        end
    end
    for arg in ex.args
        check_union_nothing_ast!(violations, relpath, arg)
    end
    return nothing
end

function check_struct_fields!(
    violations::Vector{String}, relpath::String, struct_name, body
)::Nothing
    body isa Expr && body.head == :block || return nothing
    for stmt in body.args
        stmt isa LineNumberNode && continue
        if stmt isa Symbol
            if is_leading_underscore(stmt)
                push!(violations, "$relpath: struct $struct_name field `$stmt`")
            end
        elseif stmt isa Expr
            if stmt.head == :(::) && !isempty(stmt.args) && stmt.args[1] isa Symbol
                fname = stmt.args[1]::Symbol
                if is_leading_underscore(fname)
                    push!(violations, "$relpath: struct $struct_name field `$fname`")
                end
            elseif stmt.head == :const && !isempty(stmt.args)
                inner = stmt.args[1]
                fname = if inner isa Symbol
                    inner
                elseif inner isa Expr && inner.head == :(::) && inner.args[1] isa Symbol
                    inner.args[1]
                else
                    nothing
                end
                if fname isa Symbol && is_leading_underscore(fname)
                    push!(violations, "$relpath: struct $struct_name field `$fname`")
                end
            end
        end
    end
    return nothing
end

function check_toplevel_defs!(violations::Vector{String}, relpath::String, ex)::Nothing
    ex isa Expr || return nothing
    head = ex.head
    if head == :toplevel || head == :block
        for arg in ex.args
            check_toplevel_defs!(violations, relpath, arg)
        end
    elseif head == :module
        check_toplevel_defs!(violations, relpath, ex.args[end])
    elseif head == :if || head == :elseif
        for arg in ex.args[2:end]
            check_toplevel_defs!(violations, relpath, arg)
        end
    elseif head == :macrocall
        # Unwrap `@inline`, `@noinline`, `@doc`, `Base.@constprop`, etc.
        for arg in ex.args[2:end]
            arg isa LineNumberNode && continue
            check_toplevel_defs!(violations, relpath, arg)
        end
    elseif head == :function
        if !isempty(ex.args)
            sym = extract_defined_symbol(ex.args[1])
            if sym isa Symbol && is_leading_underscore(sym)
                push!(violations, "$relpath: function `$sym`")
            end
        end
    elseif head == :(=)
        if length(ex.args) == 2
            lhs = ex.args[1]
            # Short-form function definition: `f(...) = ...` or `(f(...) where T) = ...`
            is_short_fn =
                lhs isa Expr && (
                    lhs.head == :call ||
                    (lhs.head == :where && lhs.args[1] isa Expr) ||
                    (lhs.head == :(::) && lhs.args[1] isa Expr && lhs.args[1].head == :call)
                )
            if is_short_fn
                sym = extract_defined_symbol(lhs)
                if sym isa Symbol && is_leading_underscore(sym)
                    push!(violations, "$relpath: short-form function `$sym`")
                end
            end
        end
    elseif head == :struct
        if length(ex.args) >= 3
            sym = extract_defined_symbol(ex.args[2])
            if sym isa Symbol && is_leading_underscore(sym)
                push!(violations, "$relpath: struct `$sym`")
            end
            check_struct_fields!(violations, relpath, sym, ex.args[3])
        end
    elseif head == :abstract || head == :primitive
        if !isempty(ex.args)
            sym = extract_defined_symbol(ex.args[1])
            if sym isa Symbol && is_leading_underscore(sym)
                push!(violations, "$relpath: $(head) type `$sym`")
            end
        end
    elseif head == :const
        if !isempty(ex.args)
            inner = ex.args[1]
            if inner isa Expr && inner.head == :(=)
                lhs = inner.args[1]
                sym = lhs isa Symbol ? lhs : extract_defined_symbol(lhs)
                if sym isa Symbol && is_leading_underscore(sym)
                    push!(violations, "$relpath: const `$sym`")
                end
            elseif inner isa Symbol && is_leading_underscore(inner)
                push!(violations, "$relpath: const `$inner`")
            end
        end
    elseif head == :macro
        if !isempty(ex.args)
            sym = extract_defined_symbol(ex.args[1])
            if sym isa Symbol && is_leading_underscore(sym)
                push!(violations, "$relpath: macro `$sym`")
            end
        end
    end
    return nothing
end

@testset "Codebase Hygiene" begin
    files = collect_julia_files(REPO_ROOT, SCAN_DIRS)
    @test !isempty(files)

    union_nothing_violations = String[]
    underscore_violations = String[]

    for path in files
        rel = relpath(path, REPO_ROOT)
        src = read(path, String)
        if occursin(UNION_NOTHING_REGEX, src)
            for (lineno, line) in enumerate(eachline(IOBuffer(src)))
                if occursin(UNION_NOTHING_REGEX, line)
                    push!(union_nothing_violations, "$rel:$lineno: $(strip(line))")
                end
            end
        end
        ast = Meta.parseall(src; filename=rel)
        check_union_nothing_ast!(union_nothing_violations, rel, ast)
        check_toplevel_defs!(underscore_violations, rel, ast)
    end

    if !isempty(union_nothing_violations)
        @error "Found Union{Nothing, ...} violations" violations = union_nothing_violations
    end
    if !isempty(underscore_violations)
        @error "Found leading-underscore definitions or struct fields" violations =
            underscore_violations
    end

    @test isempty(union_nothing_violations)
    @test isempty(underscore_violations)
end

function is_gc_module_expr(ex)::Bool
    return ex === :GraphCombinations || (
        ex isa Expr &&
        ex.head == :. &&
        !isempty(ex.args) &&
        ex.args[end] === :GraphCombinations
    )
end

function collect_gc_aliases!(aliases::Set{Symbol}, ex)::Nothing
    ex isa Expr || return nothing
    if ex.head == :as && length(ex.args) == 2
        if is_gc_module_expr(ex.args[1]) && ex.args[2] isa Symbol
            push!(aliases, ex.args[2]::Symbol)
        end
    elseif ex.head == :(=) && length(ex.args) == 2
        lhs, rhs = ex.args[1], ex.args[2]
        if lhs isa Symbol && (is_gc_module_expr(rhs) || (rhs isa Symbol && rhs in aliases))
            push!(aliases, lhs)
        end
    end
    for arg in ex.args
        collect_gc_aliases!(aliases, arg)
    end
    return nothing
end

function is_getfield_or_getproperty(fn)::Bool
    if fn === :getfield || fn === :getproperty
        return true
    elseif fn isa Expr && fn.head == :. && length(fn.args) == 2
        rhs = fn.args[2]
        return rhs == QuoteNode(:getfield) || rhs == QuoteNode(:getproperty)
    end
    return false
end

function check_ext_public_boundary!(
    violations::Vector{String}, relpath::String, ex, aliases::Set{Symbol}
)::Nothing
    ex isa Expr || return nothing
    if ex.head == :. && length(ex.args) == 2
        lhs, rhs = ex.args[1], ex.args[2]
        if lhs isa Symbol && lhs in aliases && rhs isa QuoteNode && rhs.value isa Symbol
            sym = rhs.value::Symbol
            if !(
                Base.isexported(GraphCombinations, sym) ||
                Base.ispublic(GraphCombinations, sym)
            )
                push!(violations, "$relpath: non-public reference `$(lhs).$(sym)`")
            end
        end
    elseif ex.head == :call &&
        length(ex.args) >= 3 &&
        is_getfield_or_getproperty(ex.args[1])
        target = ex.args[2]
        field = ex.args[3]
        if target isa Symbol && target in aliases
            if field isa QuoteNode && field.value isa Symbol
                sym = field.value::Symbol
                if !(
                    Base.isexported(GraphCombinations, sym) ||
                    Base.ispublic(GraphCombinations, sym)
                )
                    push!(
                        violations,
                        "$relpath: non-public reflective access `$(ex.args[1])($(target), :$(sym))`",
                    )
                end
            else
                push!(
                    violations,
                    "$relpath: dynamic reflective access `$(ex.args[1])($(target), $(field))`",
                )
            end
        end
    elseif ex.head == :(:) && length(ex.args) >= 2
        mod_expr = ex.args[1]
        if mod_expr isa Expr &&
            mod_expr.head == :. &&
            !isempty(mod_expr.args) &&
            mod_expr.args[end] === :GraphCombinations
            for item in ex.args[2:end]
                sym = if item isa Expr && item.head == :. && length(item.args) == 1
                    item.args[1]
                elseif item isa Expr &&
                    item.head == :as &&
                    !isempty(item.args) &&
                    item.args[1] isa Expr &&
                    item.args[1].head == :. &&
                    length(item.args[1].args) == 1
                    item.args[1].args[1]
                else
                    nothing
                end
                if sym isa Symbol && !(
                    Base.isexported(GraphCombinations, sym) ||
                    Base.ispublic(GraphCombinations, sym)
                )
                    push!(
                        violations,
                        "$relpath: non-public import `GraphCombinations: $(sym)`",
                    )
                end
            end
        end
    end
    for arg in ex.args
        check_ext_public_boundary!(violations, relpath, arg, aliases)
    end
    return nothing
end

@testset "Extension Public-Only Boundary" begin
    ext_files = collect_julia_files(REPO_ROOT, ("ext",))
    @test !isempty(ext_files)
    ext_violations = String[]
    for path in ext_files
        rel = relpath(path, REPO_ROOT)
        src = read(path, String)
        ast = Meta.parseall(src; filename=rel)
        aliases = Set{Symbol}([:GraphCombinations])
        prev_len = 0
        while length(aliases) != prev_len
            prev_len = length(aliases)
            collect_gc_aliases!(aliases, ast)
        end
        check_ext_public_boundary!(ext_violations, rel, ast, aliases)
    end
    if !isempty(ext_violations)
        @error "Found non-public GraphCombinations references in ext/" violations =
            ext_violations
    end
    @test isempty(ext_violations)
end
