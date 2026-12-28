#ifndef GRAPHCOMBINATIONS_H
#define GRAPHCOMBINATIONS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Opaque reusable workspace handle.
 *
 * A workspace is single-threaded: do not share one handle concurrently across
 * threads without external synchronization. Create one workspace per worker
 * thread for parallel workloads. Foreign C worker threads (e.g., pthreads)
 * calling into the shared library must be adopted by the Julia runtime via
 * jl_adopt_thread() before invoking any gc_* function, or run on Julia-owned
 * threads.
 */
typedef struct gc_workspace gc_workspace_t;

/**
 * Status codes returned by C-ABI functions.
 */
typedef enum gc_status {
    GC_OK                   = 0,
    GC_ERR_NULL             = 1,
    GC_ERR_INVALID_ARG      = 2,
    GC_ERR_BUFFER_TOO_SMALL = 3,
    GC_ERR_OVERFLOW         = 4,
    GC_ERR_INTERNAL         = 5
} gc_status_t;

/**
 * Create a reusable workspace handle.
 *
 * @param initial_capacity Non-negative hint for initial vertex capacity (0 for default).
 * @return Workspace pointer, or NULL on invalid argument or allocation failure.
 */
gc_workspace_t* gc_workspace_create(int32_t initial_capacity);

/**
 * Destroy a workspace handle and release its GC root.
 * Passing NULL is a safe no-op.
 */
void gc_workspace_destroy(gc_workspace_t* ws);

/**
 * Canonicalize a 0-based CSR colored multigraph.
 *
 * CSR input convention:
 * - Vertices are 0-based in [0, n - 1].
 * - offsets has length n + 1 with offsets[0] == 0 and non-decreasing entries.
 *   For n == 0, offsets may be NULL.
 * - targets has length m = offsets[n] with entries in [0, n - 1].
 *   For m == 0, targets may be NULL.
 * - For undirected graphs (directed == 0), supply each undirected edge {u, v}
 *   once (either orientation is accepted and normalized to min(u, v) <= max(u, v);
 *   duplicate (u, v, ecolor) entries sum their multiplicities).
 * - For directed graphs (directed != 0), each entry in row u is a directed edge u -> v.
 * - vcolors (length n), ecolors (length m), and mults (length m) are optional;
 *   NULL defaults all values to 1. Zero-multiplicity entries are ignored; negative
 *   multiplicities return GC_ERR_INVALID_ARG.
 *
 * Outputs:
 * - perm_out (length n, required when n > 0): 0-based canonical permutation where
 *   perm_out[new_pos] = old_vertex.
 * - rank_out (optional, length n): 0-based inverse permutation where
 *   rank_out[old_vertex] = new_pos.
 * - order_u64_out (optional): exact |Aut(G)|, or 0 if |Aut(G)| exceeds UINT64_MAX.
 * - order_log10_out (optional): log10(|Aut(G)|), exact even when |Aut(G)| overflows uint64_t.
 * - factors_out / factors_cap / factors_len_out (optional): exact positive integer
 *   factors (> 1) whose product equals |Aut(G)| (empty product for |Aut(G)| == 1).
 *   If factors_out != NULL and factors_cap is smaller than the required count,
 *   factors_len_out (if non-NULL) receives the required count and GC_ERR_BUFFER_TOO_SMALL
 *   is returned.
 */
int32_t gc_canonicalize_csr(
    gc_workspace_t* ws,
    int32_t n,
    uint8_t directed,
    const int32_t* offsets,
    const int32_t* targets,
    const int32_t* vcolors,
    const int32_t* ecolors,
    const int32_t* mults,
    int32_t* perm_out,
    int32_t* rank_out,
    uint64_t* order_u64_out,
    double* order_log10_out,
    uint64_t* factors_out,
    int32_t factors_cap,
    int32_t* factors_len_out
);

/**
 * Compute a deterministic 128-bit canonical hash (hash_lo_out, hash_hi_out)
 * directly from the canonical form of a 0-based CSR colored multigraph.
 *
 * Isomorphic graphs always yield the same 128-bit hash regardless of vertex
 * labeling or edge ordering.
 */
int32_t gc_canonical_hash128_csr(
    gc_workspace_t* ws,
    int32_t n,
    uint8_t directed,
    const int32_t* offsets,
    const int32_t* targets,
    const int32_t* vcolors,
    const int32_t* ecolors,
    const int32_t* mults,
    uint64_t* hash_lo_out,
    uint64_t* hash_hi_out
);

/**
 * Compute the automorphism group of a 0-based CSR colored multigraph.
 *
 * Supports two-phase cached buffer queries:
 * 1. Call with gen_offsets_out == NULL to compute orbits, group order, num_gens,
 *    and total_support while caching the sparse generators inside ws.
 * 2. Allocate exact buffers of size (num_gens + 1) and total_support and call
 *    gc_workspace_copy_last_generators() to copy them out with zero recomputation.
 *
 * Alternatively, pass pre-sized gen_offsets_out / gen_domain_out / gen_images_out
 * directly to copy generators in a single call. If buffers are too small, the
 * generators remain cached in ws, orbits/order/counts are still written, and
 * GC_ERR_BUFFER_TOO_SMALL is returned.
 *
 * Sparse generator CSR format (0-based):
 * - Generator k (0 <= k < num_gens) moves vertices gen_domain[j] -> gen_images[j]
 *   for gen_offsets[k] <= j < gen_offsets[k + 1], with gen_domain strictly increasing
 *   within each generator and all fixed points omitted.
 * - orbits_out[v] is the smallest 0-based vertex in v's orbit.
 */
int32_t gc_automorphism_group_csr(
    gc_workspace_t* ws,
    int32_t n,
    uint8_t directed,
    const int32_t* offsets,
    const int32_t* targets,
    const int32_t* vcolors,
    const int32_t* ecolors,
    const int32_t* mults,
    int32_t* orbits_out,
    uint64_t* order_u64_out,
    double* order_log10_out,
    int32_t* num_gens_out,
    int32_t* total_support_out,
    int32_t* gen_offsets_out,
    int32_t gen_offsets_cap,
    int32_t* gen_domain_out,
    int32_t* gen_images_out,
    int32_t gen_support_cap
);

/**
 * Copy out the 0-based CSR sparse generators cached by the most recent
 * gc_automorphism_group_csr() call on ws without recomputing the group.
 *
 * Returns GC_ERR_INVALID_ARG if no automorphism group has been computed on ws yet,
 * or GC_ERR_BUFFER_TOO_SMALL if gen_offsets_cap < num_gens + 1 or
 * gen_support_cap < total_support.
 */
int32_t gc_workspace_copy_last_generators(
    gc_workspace_t* ws,
    int32_t* gen_offsets_out,
    int32_t gen_offsets_cap,
    int32_t* gen_domain_out,
    int32_t* gen_images_out,
    int32_t gen_support_cap,
    int32_t* num_gens_out,
    int32_t* total_support_out
);

/**
 * Test exact isomorphism between two 0-based CSR colored multigraphs.
 *
 * Outputs:
 * - isomorphic_out (required): 1 if the graphs are isomorphic, 0 otherwise.
 * - iso_out (optional, length n1): when isomorphic_out is 1 and iso_out != NULL,
 *   writes a 0-based witness permutation p such that relabel(g1, p) == g2
 *   (vertex p[v] of g1 corresponds to vertex v of g2).
 */
int32_t gc_is_isomorphic_csr(
    gc_workspace_t* ws,
    int32_t n1,
    uint8_t directed1,
    const int32_t* offsets1,
    const int32_t* targets1,
    const int32_t* vcolors1,
    const int32_t* ecolors1,
    const int32_t* mults1,
    int32_t n2,
    uint8_t directed2,
    const int32_t* offsets2,
    const int32_t* targets2,
    const int32_t* vcolors2,
    const int32_t* ecolors2,
    const int32_t* mults2,
    uint8_t* isomorphic_out,
    int32_t* iso_out
);

#ifdef __cplusplus
}
#endif

#endif /* GRAPHCOMBINATIONS_H */
