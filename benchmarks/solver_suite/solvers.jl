using Base.Libc.Libdl: RTLD_LAZY, dlclose, dlopen, dlsym
using GraphCombinations:
    CanonicalizationWorkspace,
    ColoredDiGraph,
    ColoredGraph,
    automorphism_group,
    automorphism_group!,
    canonical_permutation,
    canonicalize!,
    group_order,
    relabel

const ALL_SOLVERS = (
    :gc,
    :densenauty,
    :sparsenauty,
    :traces,
    :bliss,
    :dejavu,
    :sassy_traces,
    :sassy_nauty,
    :sassy_bliss,
)

const CANON_SOLVERS = (:gc, :densenauty, :sparsenauty, :traces, :bliss)

struct SolverResult
    solver::Symbol
    task::Symbol
    status::Symbol
    time_us::Float64
    log10_aut::Float64
    warm_bytes::Int
    cold_bytes::Int
    nodes::Int
    message::String
end

function skipped_result(solver::Symbol, task::Symbol, reason::String)
    return SolverResult(solver, task, :skipped, NaN, NaN, -1, -1, -1, reason)
end

struct NativeLibHandles
    lib_dir::String
    nauty_handle::Ptr{Cvoid}
    bliss_handle::Ptr{Cvoid}
    dejavu_handle::Ptr{Cvoid}
    sassy_handle::Ptr{Cvoid}
    available::Set{Symbol}
end

function _try_dlopen(path::String)
    isfile(path) || return C_NULL
    try
        return dlopen(path, RTLD_LAZY)
    catch err
        @warn "Failed to load native solver library" path exception = err
        return C_NULL
    end
end

"""
    open_native_solvers(lib_dir::AbstractString; requested::AbstractVector{Symbol}) -> NativeLibHandles

Load any compiled native solver shared libraries found in `lib_dir`. Missing libraries are
reported once via `@warn` and skipped gracefully.
"""
function open_native_solvers(
    lib_dir::AbstractString; requested::AbstractVector{Symbol}=collect(ALL_SOLVERS)
)
    dir = abspath(lib_dir)
    need_nauty = any(s -> s in (:densenauty, :sparsenauty, :traces), requested)
    need_bliss = :bliss in requested
    need_dejavu = :dejavu in requested
    need_sassy = any(s -> s in (:sassy_traces, :sassy_nauty, :sassy_bliss), requested)

    nauty_h = if (need_nauty || need_sassy)
        _try_dlopen(joinpath(dir, "libnauty_shared.so"))
    else
        C_NULL
    end
    bliss_h =
        (need_bliss || need_sassy) ? _try_dlopen(joinpath(dir, "libbliss_wrap.so")) : C_NULL
    dejavu_h = need_dejavu ? _try_dlopen(joinpath(dir, "libdejavu_wrap.so")) : C_NULL
    sassy_h = need_sassy ? _try_dlopen(joinpath(dir, "libsassy_wrap.so")) : C_NULL

    avail = Set{Symbol}([:gc])
    if nauty_h != C_NULL
        push!(avail, :densenauty, :sparsenauty, :traces)
    elseif need_nauty
        @warn "libnauty_shared.so not found; skipping densenauty, sparsenauty, traces (run build_solvers.sh)" lib_dir =
            dir
    end
    if bliss_h != C_NULL
        push!(avail, :bliss)
    elseif need_bliss
        @warn "libbliss_wrap.so not found; skipping bliss (run build_solvers.sh)" lib_dir =
            dir
    end
    if dejavu_h != C_NULL
        push!(avail, :dejavu)
    elseif need_dejavu
        @warn "libdejavu_wrap.so not found; skipping dejavu (run build_solvers.sh)" lib_dir =
            dir
    end
    if sassy_h != C_NULL
        push!(avail, :sassy_traces, :sassy_nauty, :sassy_bliss)
    elseif need_sassy
        @warn "libsassy_wrap.so not found; skipping sassy_traces, sassy_nauty, sassy_bliss (run build_solvers.sh)" lib_dir =
            dir
    end

    return NativeLibHandles(dir, nauty_h, bliss_h, dejavu_h, sassy_h, avail)
end

function close_native_solvers(h::NativeLibHandles)
    h.sassy_handle != C_NULL && dlclose(h.sassy_handle)
    h.dejavu_handle != C_NULL && dlclose(h.dejavu_handle)
    h.bliss_handle != C_NULL && dlclose(h.bliss_handle)
    h.nauty_handle != C_NULL && dlclose(h.nauty_handle)
    return nothing
end

# ---------------------------------------------------------------------------
# Adaptive wall-clock timer (minimum per-call time in microseconds)
# ---------------------------------------------------------------------------

function measure_us(f::F; timing_secs::Float64=0.25, max_single_secs::Float64=2.0) where {F}
    t0 = time_ns()
    f()
    dt = (time_ns() - t0) * 1e-9
    dt >= max_single_secs && return dt * 1e6

    evals = if dt < 5e-6
        128
    elseif dt < 5e-5
        32
    elseif dt < 5e-4
        8
    elseif dt < 5e-3
        2
    else
        1
    end

    best_ns = dt * 1e9
    budget_ns = timing_secs * 1e9
    elapsed_ns = 0.0
    samples = 0
    max_samples = dt < 0.05 ? 25 : 5

    while samples < max_samples && (samples < 3 || elapsed_ns < budget_ns)
        s0 = time_ns()
        for _ in 1:evals
            f()
        end
        s_ns = Float64(time_ns() - s0)
        elapsed_ns += s_ns
        per_call = s_ns / evals
        per_call < best_ns && (best_ns = per_call)
        samples += 1
    end
    return best_ns * 1e-3
end

function measure_native_us(
    call_once::F,
    elapsed_ns_ref::Base.RefValue{Cdouble},
    first_ns::Float64;
    timing_secs::Float64=0.25,
    max_single_secs::Float64=2.0,
) where {F}
    dt0 = first_ns * 1e-9
    dt0 >= max_single_secs && return first_ns * 1e-3

    best_ns = first_ns
    budget_ns = timing_secs * 1e9
    max_trials = if dt0 < 1e-4
        128
    elseif dt0 < 5e-3
        40
    elseif dt0 < 0.05
        20
    else
        5
    end

    wall_start = time_ns()
    trials = 1
    while trials < max_trials && (trials < 3 || Float64(time_ns() - wall_start) < budget_ns)
        call_once()
        ns = Float64(elapsed_ns_ref[])
        ns < best_ns && (best_ns = ns)
        trials += 1
    end
    return best_ns * 1e-3
end

# ---------------------------------------------------------------------------
# GraphCombinations public-API drivers
# ---------------------------------------------------------------------------

function _gc_canon_typed(
    gc_g::G, timing_secs::Float64, timeout_secs::Float64, want_form::Bool
) where {G}
    ws = CanonicalizationWorkspace()
    t0 = time_ns()
    cold_bytes = @allocated begin
        c0 = canonicalize!(ws, gc_g)
        group_order(c0)
    end
    dt0 = (time_ns() - t0) * 1e-9

    c = canonicalize!(ws, gc_g)
    lg = Float64(log10(BigFloat(group_order(c))))
    cform = want_form ? relabel(gc_g, canonical_permutation(c)) : nothing

    warm_bytes = @allocated canonicalize!(ws, gc_g)
    time_us = if dt0 > timeout_secs
        dt0 * 1e6
    else
        measure_us(
            () -> (canonicalize!(ws, gc_g); nothing);
            timing_secs=timing_secs,
            max_single_secs=timeout_secs,
        )
    end
    res = SolverResult(:gc, :canon, :ok, time_us, lg, warm_bytes, cold_bytes, -1, "")
    return res, cform
end

function _gc_aut_typed(gc_g::G, timing_secs::Float64, timeout_secs::Float64) where {G}
    ws = CanonicalizationWorkspace()
    t0 = time_ns()
    cold_bytes = @allocated begin
        G0 = automorphism_group!(ws, gc_g)
        group_order(G0)
    end
    dt0 = (time_ns() - t0) * 1e-9

    G_aut = automorphism_group!(ws, gc_g)
    lg = Float64(log10(BigFloat(group_order(G_aut))))
    warm_bytes = @allocated automorphism_group!(ws, gc_g)
    time_us = if dt0 > timeout_secs
        dt0 * 1e6
    else
        measure_us(
            () -> (automorphism_group!(ws, gc_g); nothing);
            timing_secs=timing_secs,
            max_single_secs=timeout_secs,
        )
    end
    return SolverResult(:gc, :aut, :ok, time_us, lg, warm_bytes, cold_bytes, -1, "")
end

function run_gc(
    g::BenchmarkGraph,
    task::Symbol;
    timing_secs::Float64=0.25,
    timeout_secs::Float64=2.0,
    want_form::Bool=false,
)
    edges_in = if isempty(g.edge_colors)
        g.edges
    else
        [(u, v, ec) for ((u, v), ec) in zip(g.edges, g.edge_colors)]
    end
    if g.directed
        gc_g = ColoredDiGraph(g.colors, edges_in)
        if task === :canon
            return _gc_canon_typed(gc_g, timing_secs, timeout_secs, want_form)
        else
            return _gc_aut_typed(gc_g, timing_secs, timeout_secs), nothing
        end
    else
        gc_g = ColoredGraph(g.colors, edges_in)
        if task === :canon
            return _gc_canon_typed(gc_g, timing_secs, timeout_secs, want_form)
        else
            return _gc_aut_typed(gc_g, timing_secs, timeout_secs), nothing
        end
    end
end

# ---------------------------------------------------------------------------
# Native C/C++ solver drivers via @ccall
# ---------------------------------------------------------------------------

function _prepare_c_arrays(g::BenchmarkGraph)
    m = length(g.edges)
    cmin = isempty(g.colors) ? 0 : minimum(g.colors)
    if isempty(g.edge_colors)
        u_arr = Vector{Cint}(undef, max(m, 1))
        v_arr = Vector{Cint}(undef, max(m, 1))
        @inbounds for (i, (u, v)) in enumerate(g.edges)
            u_arr[i] = Cint(u - 1)
            v_arr[i] = Cint(v - 1)
        end
        c_arr = Vector{Cint}(undef, max(g.n, 1))
        @inbounds for i in 1:g.n
            c_arr[i] = Cint(g.colors[i] - cmin)
        end
        return g.n, m, u_arr, v_arr, c_arr
    end

    # Standard edge-subdivision encoding for native solvers without multi-edge colors.
    cmax = isempty(g.colors) ? 0 : maximum(g.colors)
    ecmin = minimum(g.edge_colors)
    ec_offset = (cmax - cmin) + 1
    if !g.directed
        n_c = g.n + m
        m_c = 2 * m
        u_arr = Vector{Cint}(undef, max(m_c, 1))
        v_arr = Vector{Cint}(undef, max(m_c, 1))
        c_arr = Vector{Cint}(undef, max(n_c, 1))
        @inbounds for i in 1:g.n
            c_arr[i] = Cint(g.colors[i] - cmin)
        end
        @inbounds for (i, (u, v)) in enumerate(g.edges)
            w = g.n + i
            c_arr[w] = Cint(ec_offset + g.edge_colors[i] - ecmin)
            u_arr[2i - 1] = Cint(u - 1)
            v_arr[2i - 1] = Cint(w - 1)
            u_arr[2i] = Cint(w - 1)
            v_arr[2i] = Cint(v - 1)
        end
        return n_c, m_c, u_arr, v_arr, c_arr
    end

    # Directed edge-colored arcs use a 2-vertex symmetric-arc path u <-> w_out <-> w_in <-> v
    # with distinct colors for w_out and w_in so nauty's out-degree-only digraph refinement
    # separates both endpoints without exponential branching.
    n_c = g.n + 2 * m
    m_c = 6 * m
    u_arr = Vector{Cint}(undef, max(m_c, 1))
    v_arr = Vector{Cint}(undef, max(m_c, 1))
    c_arr = Vector{Cint}(undef, max(n_c, 1))
    @inbounds for i in 1:g.n
        c_arr[i] = Cint(g.colors[i] - cmin)
    end
    @inbounds for (i, (u, v)) in enumerate(g.edges)
        w_out = g.n + 2i - 1
        w_in = g.n + 2i
        col_off = 2 * (g.edge_colors[i] - ecmin)
        c_arr[w_out] = Cint(ec_offset + col_off)
        c_arr[w_in] = Cint(ec_offset + col_off + 1)
        base = 6 * (i - 1)
        u_arr[base + 1] = Cint(u - 1)
        v_arr[base + 1] = Cint(w_out - 1)
        u_arr[base + 2] = Cint(w_out - 1)
        v_arr[base + 2] = Cint(u - 1)
        u_arr[base + 3] = Cint(w_out - 1)
        v_arr[base + 3] = Cint(w_in - 1)
        u_arr[base + 4] = Cint(w_in - 1)
        v_arr[base + 4] = Cint(w_out - 1)
        u_arr[base + 5] = Cint(w_in - 1)
        v_arr[base + 5] = Cint(v - 1)
        u_arr[base + 6] = Cint(v - 1)
        v_arr[base + 6] = Cint(w_in - 1)
    end
    return n_c, m_c, u_arr, v_arr, c_arr
end

function _run_densenauty(
    lib::NativeLibHandles,
    g::BenchmarkGraph,
    task::Symbol,
    n_c::Int,
    m_c::Int,
    u_arr::Vector{Cint},
    v_arr::Vector{Cint},
    c_arr::Vector{Cint};
    timing_secs::Float64,
    timeout_secs::Float64,
)
    :densenauty in lib.available ||
        return skipped_result(:densenauty, task, "library not built")
    n_c > 1024 && return skipped_result(:densenauty, task, "n > 1024")

    f_create = dlsym(lib.nauty_handle, :nauty_dense_create)
    f_run = dlsym(lib.nauty_handle, :nauty_dense_run)
    f_free = dlsym(lib.nauty_handle, :nauty_dense_free)

    ptr = @ccall $f_create(
        Cint(n_c)::Cint,
        Cint(m_c)::Cint,
        u_arr::Ptr{Cint},
        v_arr::Ptr{Cint},
        c_arr::Ptr{Cint},
        Cint(g.directed ? 1 : 0)::Cint,
    )::Ptr{Cvoid}
    ptr == C_NULL &&
        return SolverResult(:densenauty, task, :error, NaN, NaN, -1, -1, -1, "alloc failed")

    getcanon = Cint(task === :canon ? 1 : 0)
    schreier = Cint(1)
    gs1 = Ref{Cdouble}(0.0)
    gs2 = Ref{Cint}(0)
    nodes = Ref{Culong}(0)
    elapsed_ns = Ref{Cdouble}(0.0)

    try
        call_once =
            () -> @ccall $f_run(
                ptr::Ptr{Cvoid},
                getcanon::Cint,
                schreier::Cint,
                gs1::Ref{Cdouble},
                gs2::Ref{Cint},
                C_NULL::Ptr{Cint},
                nodes::Ref{Culong},
                elapsed_ns::Ref{Cdouble},
            )::Cint

        err = call_once()
        err != 0 && return SolverResult(
            :densenauty, task, :error, NaN, NaN, -1, -1, -1, "nauty err=$err"
        )
        lg = log10(gs1[]) + Float64(gs2[])
        t_us = measure_native_us(
            call_once,
            elapsed_ns,
            Float64(elapsed_ns[]);
            timing_secs=timing_secs,
            max_single_secs=timeout_secs,
        )
        return SolverResult(:densenauty, task, :ok, t_us, lg, -1, -1, Int(nodes[]), "")
    finally
        @ccall $f_free(ptr::Ptr{Cvoid})::Cvoid
    end
end

function _run_sparsenauty(
    lib::NativeLibHandles,
    g::BenchmarkGraph,
    task::Symbol,
    n_c::Int,
    m_c::Int,
    u_arr::Vector{Cint},
    v_arr::Vector{Cint},
    c_arr::Vector{Cint};
    timing_secs::Float64,
    timeout_secs::Float64,
)
    :sparsenauty in lib.available ||
        return skipped_result(:sparsenauty, task, "library not built")
    (g.directed && n_c >= 1000) &&
        return skipped_result(:sparsenauty, task, "directed n >= 1000")
    n_c > 20000 && return skipped_result(:sparsenauty, task, "n > 20000")

    f_create = dlsym(lib.nauty_handle, :nauty_sparse_create)
    f_run = dlsym(lib.nauty_handle, :nauty_sparse_run)
    f_free = dlsym(lib.nauty_handle, :nauty_sparse_free)

    ptr = @ccall $f_create(
        Cint(n_c)::Cint,
        Cint(m_c)::Cint,
        u_arr::Ptr{Cint},
        v_arr::Ptr{Cint},
        c_arr::Ptr{Cint},
        Cint(g.directed ? 1 : 0)::Cint,
    )::Ptr{Cvoid}
    ptr == C_NULL && return SolverResult(
        :sparsenauty, task, :error, NaN, NaN, -1, -1, -1, "alloc failed"
    )

    getcanon = Cint(task === :canon ? 1 : 0)
    schreier = Cint(1)
    gs1 = Ref{Cdouble}(0.0)
    gs2 = Ref{Cint}(0)
    nodes = Ref{Culong}(0)
    elapsed_ns = Ref{Cdouble}(0.0)

    try
        call_once =
            () -> @ccall $f_run(
                ptr::Ptr{Cvoid},
                getcanon::Cint,
                schreier::Cint,
                gs1::Ref{Cdouble},
                gs2::Ref{Cint},
                C_NULL::Ptr{Cint},
                nodes::Ref{Culong},
                elapsed_ns::Ref{Cdouble},
            )::Cint

        err = call_once()
        err != 0 && return SolverResult(
            :sparsenauty, task, :error, NaN, NaN, -1, -1, -1, "nauty err=$err"
        )
        lg = log10(gs1[]) + Float64(gs2[])
        t_us = measure_native_us(
            call_once,
            elapsed_ns,
            Float64(elapsed_ns[]);
            timing_secs=timing_secs,
            max_single_secs=timeout_secs,
        )
        return SolverResult(:sparsenauty, task, :ok, t_us, lg, -1, -1, Int(nodes[]), "")
    finally
        @ccall $f_free(ptr::Ptr{Cvoid})::Cvoid
    end
end

function _run_traces(
    lib::NativeLibHandles,
    g::BenchmarkGraph,
    task::Symbol,
    n_c::Int,
    m_c::Int,
    u_arr::Vector{Cint},
    v_arr::Vector{Cint},
    c_arr::Vector{Cint};
    timing_secs::Float64,
    timeout_secs::Float64,
)
    :traces in lib.available || return skipped_result(:traces, task, "library not built")
    g.directed && return skipped_result(:traces, task, "undirected only")

    f_create = dlsym(lib.nauty_handle, :nauty_sparse_create)
    f_run = dlsym(lib.nauty_handle, :nauty_traces_run)
    f_free = dlsym(lib.nauty_handle, :nauty_sparse_free)

    ptr = @ccall $f_create(
        Cint(n_c)::Cint,
        Cint(m_c)::Cint,
        u_arr::Ptr{Cint},
        v_arr::Ptr{Cint},
        c_arr::Ptr{Cint},
        Cint(0)::Cint,
    )::Ptr{Cvoid}
    ptr == C_NULL &&
        return SolverResult(:traces, task, :error, NaN, NaN, -1, -1, -1, "alloc failed")

    getcanon = Cint(task === :canon ? 1 : 0)
    gs1 = Ref{Cdouble}(0.0)
    gs2 = Ref{Cint}(0)
    nodes = Ref{Culong}(0)
    elapsed_ns = Ref{Cdouble}(0.0)

    try
        call_once =
            () -> @ccall $f_run(
                ptr::Ptr{Cvoid},
                getcanon::Cint,
                gs1::Ref{Cdouble},
                gs2::Ref{Cint},
                C_NULL::Ptr{Cint},
                nodes::Ref{Culong},
                elapsed_ns::Ref{Cdouble},
            )::Cint

        err = call_once()
        err != 0 && return SolverResult(
            :traces, task, :error, NaN, NaN, -1, -1, -1, "traces err=$err"
        )
        lg = log10(gs1[]) + Float64(gs2[])
        t_us = measure_native_us(
            call_once,
            elapsed_ns,
            Float64(elapsed_ns[]);
            timing_secs=timing_secs,
            max_single_secs=timeout_secs,
        )
        return SolverResult(:traces, task, :ok, t_us, lg, -1, -1, Int(nodes[]), "")
    finally
        @ccall $f_free(ptr::Ptr{Cvoid})::Cvoid
    end
end

function _run_bliss(
    lib::NativeLibHandles,
    g::BenchmarkGraph,
    task::Symbol,
    n_c::Int,
    m_c::Int,
    u_arr::Vector{Cint},
    v_arr::Vector{Cint},
    c_arr::Vector{Cint};
    timing_secs::Float64,
    timeout_secs::Float64,
)
    :bliss in lib.available || return skipped_result(:bliss, task, "library not built")

    f_make = dlsym(lib.bliss_handle, g.directed ? :bliss_make_dir : :bliss_make_undir)
    f_free = dlsym(lib.bliss_handle, g.directed ? :bliss_free_dir : :bliss_free_undir)
    f_run = dlsym(
        lib.bliss_handle,
        if g.directed
            task === :canon ? :bliss_canon_dir : :bliss_aut_dir
        else
            task === :canon ? :bliss_canon_undir : :bliss_aut_undir
        end,
    )

    ptr = @ccall $f_make(
        Cint(n_c)::Cint,
        Cint(m_c)::Cint,
        u_arr::Ptr{Cint},
        v_arr::Ptr{Cint},
        c_arr::Ptr{Cint},
    )::Ptr{Cvoid}
    ptr == C_NULL &&
        return SolverResult(:bliss, task, :error, NaN, NaN, -1, -1, -1, "alloc failed")

    out_lg = Ref{Cdouble}(0.0)
    out_nodes = Ref{UInt64}(0)
    out_ns = Ref{Cdouble}(0.0)

    try
        call_once = if task === :canon
            () -> @ccall $f_run(
                ptr::Ptr{Cvoid},
                out_lg::Ref{Cdouble},
                out_nodes::Ref{UInt64},
                C_NULL::Ptr{Cint},
                out_ns::Ref{Cdouble},
            )::Cvoid
        else
            () -> @ccall $f_run(
                ptr::Ptr{Cvoid},
                out_lg::Ref{Cdouble},
                out_nodes::Ref{UInt64},
                out_ns::Ref{Cdouble},
            )::Cvoid
        end

        call_once()
        t_us = measure_native_us(
            call_once,
            out_ns,
            Float64(out_ns[]);
            timing_secs=timing_secs,
            max_single_secs=timeout_secs,
        )
        return SolverResult(
            :bliss, task, :ok, t_us, Float64(out_lg[]), -1, -1, Int(out_nodes[]), ""
        )
    finally
        @ccall $f_free(ptr::Ptr{Cvoid})::Cvoid
    end
end

function _run_dejavu(
    lib::NativeLibHandles,
    g::BenchmarkGraph,
    task::Symbol,
    n_c::Int,
    m_c::Int,
    u_arr::Vector{Cint},
    v_arr::Vector{Cint},
    c_arr::Vector{Cint};
    timing_secs::Float64,
    timeout_secs::Float64,
)
    :dejavu in lib.available || return skipped_result(:dejavu, task, "library not built")
    g.directed && return skipped_result(:dejavu, task, "undirected only")

    f_make = dlsym(lib.dejavu_handle, :dejavu_make_undir)
    f_run = dlsym(lib.dejavu_handle, :dejavu_aut_undir)
    f_free = dlsym(lib.dejavu_handle, :dejavu_free_undir)

    ptr = @ccall $f_make(
        Cint(n_c)::Cint,
        Cint(m_c)::Cint,
        u_arr::Ptr{Cint},
        v_arr::Ptr{Cint},
        c_arr::Ptr{Cint},
    )::Ptr{Cvoid}
    ptr == C_NULL &&
        return SolverResult(:dejavu, task, :error, NaN, NaN, -1, -1, -1, "alloc failed")

    out_lg = Ref{Cdouble}(0.0)
    out_ns = Ref{Cdouble}(0.0)

    try
        call_once =
            () -> @ccall $f_run(
                ptr::Ptr{Cvoid}, out_lg::Ref{Cdouble}, out_ns::Ref{Cdouble}
            )::Cvoid

        call_once()
        t_us = measure_native_us(
            call_once,
            out_ns,
            Float64(out_ns[]);
            timing_secs=timing_secs,
            max_single_secs=timeout_secs,
        )
        return SolverResult(:dejavu, task, :ok, t_us, Float64(out_lg[]), -1, -1, -1, "")
    finally
        @ccall $f_free(ptr::Ptr{Cvoid})::Cvoid
    end
end

function _run_sassy(
    lib::NativeLibHandles,
    solver::Symbol,
    g::BenchmarkGraph,
    task::Symbol,
    n_c::Int,
    m_c::Int,
    u_arr::Vector{Cint},
    v_arr::Vector{Cint},
    c_arr::Vector{Cint};
    timing_secs::Float64,
    timeout_secs::Float64,
)
    solver in lib.available || return skipped_result(solver, task, "library not built")
    g.directed && return skipped_result(solver, task, "undirected only")

    sym = if solver === :sassy_traces
        :sassy_traces_aut
    elseif solver === :sassy_nauty
        :sassy_nauty_aut
    elseif solver === :sassy_bliss
        :sassy_bliss_aut
    else
        error("Unknown sassy solver: $solver")
    end

    f_make = dlsym(lib.sassy_handle, :sassy_make_undir)
    f_run = dlsym(lib.sassy_handle, sym)
    f_free = dlsym(lib.sassy_handle, :sassy_free_undir)

    ptr = @ccall $f_make(
        Cint(n_c)::Cint,
        Cint(m_c)::Cint,
        u_arr::Ptr{Cint},
        v_arr::Ptr{Cint},
        c_arr::Ptr{Cint},
    )::Ptr{Cvoid}
    ptr == C_NULL &&
        return SolverResult(solver, task, :error, NaN, NaN, -1, -1, -1, "alloc failed")

    out_lg = Ref{Cdouble}(0.0)
    out_red_n = Ref{Cint}(0)
    out_ns = Ref{Cdouble}(0.0)

    try
        call_once =
            () -> @ccall $f_run(
                ptr::Ptr{Cvoid},
                out_lg::Ref{Cdouble},
                out_red_n::Ref{Cint},
                out_ns::Ref{Cdouble},
            )::Cvoid

        call_once()
        t_us = measure_native_us(
            call_once,
            out_ns,
            Float64(out_ns[]);
            timing_secs=timing_secs,
            max_single_secs=timeout_secs,
        )
        return SolverResult(
            solver, task, :ok, t_us, Float64(out_lg[]), -1, -1, Int(out_red_n[]), ""
        )
    finally
        @ccall $f_free(ptr::Ptr{Cvoid})::Cvoid
    end
end

"""
    run_solver(solver, lib, g, task; timing_secs=0.25, timeout_secs=2.0, want_form=false)

Run `solver` on `g` for `task` (`:canon` or `:aut`). Returns `(SolverResult, canon_form_or_nothing)`.
"""
function run_solver(
    solver::Symbol,
    lib::NativeLibHandles,
    g::BenchmarkGraph,
    task::Symbol;
    timing_secs::Float64=0.25,
    timeout_secs::Float64=2.0,
    want_form::Bool=false,
    c_arrays::Union{Nothing,Tuple{Int,Int,Vector{Cint},Vector{Cint},Vector{Cint}}}=nothing,
)
    if solver === :gc
        return run_gc(
            g, task; timing_secs=timing_secs, timeout_secs=timeout_secs, want_form=want_form
        )
    end
    n_c, m_c, u_arr, v_arr, c_arr = c_arrays === nothing ? _prepare_c_arrays(g) : c_arrays
    res = if solver === :densenauty
        _run_densenauty(
            lib,
            g,
            task,
            n_c,
            m_c,
            u_arr,
            v_arr,
            c_arr;
            timing_secs=timing_secs,
            timeout_secs=timeout_secs,
        )
    elseif solver === :sparsenauty
        _run_sparsenauty(
            lib,
            g,
            task,
            n_c,
            m_c,
            u_arr,
            v_arr,
            c_arr;
            timing_secs=timing_secs,
            timeout_secs=timeout_secs,
        )
    elseif solver === :traces
        _run_traces(
            lib,
            g,
            task,
            n_c,
            m_c,
            u_arr,
            v_arr,
            c_arr;
            timing_secs=timing_secs,
            timeout_secs=timeout_secs,
        )
    elseif solver === :bliss
        _run_bliss(
            lib,
            g,
            task,
            n_c,
            m_c,
            u_arr,
            v_arr,
            c_arr;
            timing_secs=timing_secs,
            timeout_secs=timeout_secs,
        )
    elseif solver === :dejavu
        _run_dejavu(
            lib,
            g,
            task,
            n_c,
            m_c,
            u_arr,
            v_arr,
            c_arr;
            timing_secs=timing_secs,
            timeout_secs=timeout_secs,
        )
    elseif solver in (:sassy_traces, :sassy_nauty, :sassy_bliss)
        _run_sassy(
            lib,
            solver,
            g,
            task,
            n_c,
            m_c,
            u_arr,
            v_arr,
            c_arr;
            timing_secs=timing_secs,
            timeout_secs=timeout_secs,
        )
    else
        error("Unknown solver: $solver")
    end
    return res, nothing
end
