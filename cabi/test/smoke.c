#include "graphcombinations.h"

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_checks = 0;

#define CHECK(cond, msg)                                                       \
    do {                                                                       \
        g_checks++;                                                            \
        if (!(cond)) {                                                         \
            fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg));  \
            exit(1);                                                           \
        }                                                                      \
    } while (0)

typedef struct {
    int32_t n;
    uint8_t directed;
    int32_t* offsets;
    int32_t* targets;
    int32_t* vcolors;
    int32_t* ecolors;
    int32_t* mults;
    int32_t m;
} csr_graph_t;

static void csr_free(csr_graph_t* g) {
    free(g->offsets);
    free(g->targets);
    free(g->vcolors);
    free(g->ecolors);
    free(g->mults);
    memset(g, 0, sizeof(*g));
}

typedef struct {
    int32_t u;
    int32_t v;
    int32_t ec;
    int32_t mult;
} edge_item_t;

static csr_graph_t csr_from_edges(
    int32_t n,
    uint8_t directed,
    const edge_item_t* edges,
    int32_t num_edges,
    const int32_t* vcolors_opt
) {
    csr_graph_t g;
    memset(&g, 0, sizeof(g));
    g.n = n;
    g.directed = directed;
    g.m = num_edges;
    g.offsets = (int32_t*)calloc((size_t)(n + 1), sizeof(int32_t));
    g.targets = num_edges > 0 ? (int32_t*)malloc((size_t)num_edges * sizeof(int32_t)) : NULL;
    g.ecolors = num_edges > 0 ? (int32_t*)malloc((size_t)num_edges * sizeof(int32_t)) : NULL;
    g.mults = num_edges > 0 ? (int32_t*)malloc((size_t)num_edges * sizeof(int32_t)) : NULL;
    if (vcolors_opt != NULL && n > 0) {
        g.vcolors = (int32_t*)malloc((size_t)n * sizeof(int32_t));
        memcpy(g.vcolors, vcolors_opt, (size_t)n * sizeof(int32_t));
    }

    for (int32_t i = 0; i < num_edges; i++) {
        g.offsets[edges[i].u + 1]++;
    }
    for (int32_t u = 0; u < n; u++) {
        g.offsets[u + 1] += g.offsets[u];
    }

    int32_t* cursor = (int32_t*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int32_t));
    for (int32_t u = 0; u < n; u++) {
        cursor[u] = g.offsets[u];
    }
    for (int32_t i = 0; i < num_edges; i++) {
        int32_t pos = cursor[edges[i].u]++;
        g.targets[pos] = edges[i].v;
        g.ecolors[pos] = edges[i].ec;
        g.mults[pos] = edges[i].mult;
    }
    free(cursor);
    return g;
}

static csr_graph_t build_petersen(void) {
    /* Outer 5-cycle 0..4, inner star 5..9, spokes i--(i+5). */
    edge_item_t edges[15];
    int32_t k = 0;
    for (int32_t i = 0; i < 5; i++) {
        edges[k++] = (edge_item_t){i, (i + 1) % 5, 1, 1};
        edges[k++] = (edge_item_t){5 + i, 5 + ((i + 2) % 5), 1, 1};
        edges[k++] = (edge_item_t){i, 5 + i, 1, 1};
    }
    return csr_from_edges(10, 0, edges, 15, NULL);
}

static csr_graph_t build_rook4(void) {
    edge_item_t edges[48];
    int32_t k = 0;
    for (int32_t i = 0; i < 4; i++) {
        for (int32_t j = 0; j < 4; j++) {
            int32_t u = 4 * i + j;
            for (int32_t j2 = j + 1; j2 < 4; j2++) {
                edges[k++] = (edge_item_t){u, 4 * i + j2, 1, 1};
            }
            for (int32_t i2 = i + 1; i2 < 4; i2++) {
                edges[k++] = (edge_item_t){u, 4 * i2 + j, 1, 1};
            }
        }
    }
    CHECK(k == 48, "Rook(4) edge count == 48");
    return csr_from_edges(16, 0, edges, k, NULL);
}

static csr_graph_t build_shrikhande(void) {
    /* Cayley graph on Z_4 x Z_4 with steps (+1,0), (0,+1), (+1,+1) and their negatives. */
    const int32_t dx[3] = {1, 0, 1};
    const int32_t dy[3] = {0, 1, 1};
    edge_item_t edges[48];
    int32_t k = 0;
    for (int32_t i = 0; i < 4; i++) {
        for (int32_t j = 0; j < 4; j++) {
            int32_t u = 4 * i + j;
            for (int32_t s = 0; s < 3; s++) {
                int32_t i2 = (i + dx[s]) % 4;
                int32_t j2 = (j + dy[s]) % 4;
                int32_t v = 4 * i2 + j2;
                int32_t lo = u < v ? u : v;
                int32_t hi = u < v ? v : u;
                edges[k++] = (edge_item_t){lo, hi, 1, 1};
            }
        }
    }
    CHECK(k == 48, "Shrikhande edge count == 48");
    return csr_from_edges(16, 0, edges, k, NULL);
}

/* Relabel graph g by permutation map_old_to_new: old vertex u moves to map_old_to_new[u]. */
static csr_graph_t relabel_csr(const csr_graph_t* g, const int32_t* map_old_to_new, int flip_undir) {
    edge_item_t* edges = g->m > 0 ? (edge_item_t*)malloc((size_t)g->m * sizeof(edge_item_t)) : NULL;
    int32_t k = 0;
    for (int32_t u = 0; u < g->n; u++) {
        for (int32_t idx = g->offsets[u]; idx < g->offsets[u + 1]; idx++) {
            int32_t nu = map_old_to_new[u];
            int32_t nv = map_old_to_new[g->targets[idx]];
            if (!g->directed && flip_undir && (k % 2 == 1)) {
                int32_t tmp = nu;
                nu = nv;
                nv = tmp;
            }
            edges[k++] = (edge_item_t){
                nu,
                nv,
                g->ecolors ? g->ecolors[idx] : 1,
                g->mults ? g->mults[idx] : 1,
            };
        }
    }
    int32_t* new_vc = NULL;
    if (g->vcolors != NULL && g->n > 0) {
        new_vc = (int32_t*)malloc((size_t)g->n * sizeof(int32_t));
        for (int32_t u = 0; u < g->n; u++) {
            new_vc[map_old_to_new[u]] = g->vcolors[u];
        }
    }
    csr_graph_t out = csr_from_edges(g->n, g->directed, edges, g->m, new_vc);
    free(edges);
    free(new_vc);
    return out;
}

static void check_perm_and_rank(int32_t n, const int32_t* perm, const int32_t* rank) {
    uint8_t* seen = (uint8_t*)calloc((size_t)(n > 0 ? n : 1), 1);
    for (int32_t i = 0; i < n; i++) {
        CHECK(perm[i] >= 0 && perm[i] < n, "perm entry in [0, n)");
        CHECK(!seen[perm[i]], "perm is injective");
        seen[perm[i]] = 1;
        CHECK(rank[perm[i]] == i, "rank inverts perm");
    }
    free(seen);
}

/* Fill n x n canonical adjacency matrix (sum of mults, single color) using perm[new] = old. */
static void fill_canon_adj(const csr_graph_t* g, const int32_t* rank, int32_t* adj) {
    memset(adj, 0, (size_t)(g->n * g->n) * sizeof(int32_t));
    for (int32_t u = 0; u < g->n; u++) {
        for (int32_t idx = g->offsets[u]; idx < g->offsets[u + 1]; idx++) {
            int32_t cu = rank[u];
            int32_t cv = rank[g->targets[idx]];
            int32_t ml = g->mults ? g->mults[idx] : 1;
            adj[cu * g->n + cv] += ml;
            if (!g->directed && cu != cv) {
                adj[cv * g->n + cu] += ml;
            }
        }
    }
}

static void verify_sparse_generators_preserve_edges(
    const csr_graph_t* g,
    int32_t num_gens,
    const int32_t* gen_offsets,
    const int32_t* gen_domain,
    const int32_t* gen_images
) {
    int32_t n = g->n;
    int32_t* adj = (int32_t*)calloc((size_t)(n * n), sizeof(int32_t));
    int32_t* ec_mat = (int32_t*)calloc((size_t)(n * n), sizeof(int32_t));
    for (int32_t u = 0; u < n; u++) {
        for (int32_t idx = g->offsets[u]; idx < g->offsets[u + 1]; idx++) {
            int32_t v = g->targets[idx];
            int32_t ml = g->mults ? g->mults[idx] : 1;
            int32_t ec = g->ecolors ? g->ecolors[idx] : 1;
            adj[u * n + v] += ml;
            ec_mat[u * n + v] = ec;
            if (!g->directed && u != v) {
                adj[v * n + u] += ml;
                ec_mat[v * n + u] = ec;
            }
        }
    }

    int32_t* img = (int32_t*)malloc((size_t)n * sizeof(int32_t));
    uint8_t* seen = (uint8_t*)malloc((size_t)n);

    CHECK(gen_offsets[0] == 0, "gen_offsets[0] == 0");
    for (int32_t k = 0; k < num_gens; k++) {
        int32_t lo = gen_offsets[k];
        int32_t hi = gen_offsets[k + 1];
        CHECK(hi > lo, "each sparse generator has non-empty support");
        for (int32_t v = 0; v < n; v++) {
            img[v] = v;
            seen[v] = 0;
        }
        for (int32_t j = lo; j < hi; j++) {
            int32_t d = gen_domain[j];
            int32_t im = gen_images[j];
            CHECK(d >= 0 && d < n && im >= 0 && im < n, "generator vertices in range");
            CHECK(d != im, "sparse generator omits fixed points");
            if (j > lo) {
                CHECK(d > gen_domain[j - 1], "gen_domain strictly sorted");
            }
            img[d] = im;
        }
        for (int32_t v = 0; v < n; v++) {
            CHECK(!seen[img[v]], "generator is a bijection");
            seen[img[v]] = 1;
            if (g->vcolors != NULL) {
                CHECK(g->vcolors[v] == g->vcolors[img[v]], "generator preserves vertex colors");
            }
        }
        for (int32_t u = 0; u < n; u++) {
            for (int32_t v = 0; v < n; v++) {
                CHECK(
                    adj[u * n + v] == adj[img[u] * n + img[v]],
                    "generator preserves edge multiplicities"
                );
                if (adj[u * n + v] > 0) {
                    CHECK(
                        ec_mat[u * n + v] == ec_mat[img[u] * n + img[v]],
                        "generator preserves edge colors"
                    );
                }
            }
        }
    }

    free(seen);
    free(img);
    free(ec_mat);
    free(adj);
}

static void test_canonicalize(gc_workspace_t* ws) {
    /* 1. Petersen graph */
    csr_graph_t pet = build_petersen();
    int32_t perm[10], rank[10];
    uint64_t order_u64 = 0;
    double order_log10 = 0.0;
    uint64_t factors[16];
    int32_t factors_len = -1;

    int32_t st = gc_canonicalize_csr(
        ws, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL,
        perm, rank, &order_u64, &order_log10, factors, 16, &factors_len
    );
    CHECK(st == GC_OK, "Petersen canonicalize status");
    CHECK(order_u64 == 120, "Petersen |Aut| == 120");
    CHECK(fabs(order_log10 - log10(120.0)) < 1e-12, "Petersen log10(|Aut|)");
    CHECK(factors_len == 1 && factors[0] == 120, "Petersen exact factor");
    check_perm_and_rank(10, perm, rank);

    /* Random relabelings + flipped undirected edge orientation: identical canonical form */
    int32_t ref_adj[100], rel_adj[100];
    fill_canon_adj(&pet, rank, ref_adj);

    const int32_t relabels[3][10] = {
        {9, 8, 7, 6, 5, 4, 3, 2, 1, 0},
        {3, 7, 1, 9, 0, 5, 2, 8, 4, 6},
        {5, 0, 6, 1, 7, 2, 8, 3, 9, 4},
    };
    for (int r = 0; r < 3; r++) {
        csr_graph_t pet_r = relabel_csr(&pet, relabels[r], 1);
        int32_t pr[10], rk[10];
        uint64_t ord_r = 0;
        double lg_r = 0.0;
        st = gc_canonicalize_csr(
            ws, pet_r.n, pet_r.directed, pet_r.offsets, pet_r.targets,
            NULL, NULL, NULL, pr, rk, &ord_r, &lg_r, NULL, 0, NULL
        );
        CHECK(st == GC_OK, "Relabeled Petersen canonicalize status");
        CHECK(ord_r == 120, "Relabeled Petersen |Aut| == 120");
        check_perm_and_rank(10, pr, rk);
        fill_canon_adj(&pet_r, rk, rel_adj);
        CHECK(memcmp(ref_adj, rel_adj, sizeof(ref_adj)) == 0, "Petersen canonical invariance");
        csr_free(&pet_r);
    }
    csr_free(&pet);

    /* 2. Directed 5-cycle */
    edge_item_t dc5_edges[5] = {
        {0, 1, 1, 1}, {1, 2, 1, 1}, {2, 3, 1, 1}, {3, 4, 1, 1}, {4, 0, 1, 1}
    };
    csr_graph_t dc5 = csr_from_edges(5, 1, dc5_edges, 5, NULL);
    int32_t p5[5], r5[5];
    st = gc_canonicalize_csr(
        ws, dc5.n, dc5.directed, dc5.offsets, dc5.targets, NULL, NULL, NULL,
        p5, r5, &order_u64, &order_log10, NULL, 0, NULL
    );
    CHECK(st == GC_OK, "Directed C5 canonicalize status");
    CHECK(order_u64 == 5, "Directed C5 |Aut| == 5");
    CHECK(fabs(order_log10 - log10(5.0)) < 1e-12, "Directed C5 log10(|Aut|)");
    check_perm_and_rank(5, p5, r5);
    csr_free(&dc5);

    /* 3. Vertex-colored C4: colors [2, 1, 2, 1] -> |Aut| = 4, canonical colors [1, 1, 2, 2] */
    edge_item_t c4_edges[4] = {{0, 1, 1, 1}, {1, 2, 1, 1}, {2, 3, 1, 1}, {0, 3, 1, 1}};
    int32_t vc4[4] = {2, 1, 2, 1};
    csr_graph_t vc_g = csr_from_edges(4, 0, c4_edges, 4, vc4);
    int32_t p4[4], r4[4];
    st = gc_canonicalize_csr(
        ws, vc_g.n, vc_g.directed, vc_g.offsets, vc_g.targets, vc_g.vcolors, NULL, NULL,
        p4, r4, &order_u64, NULL, NULL, 0, NULL
    );
    CHECK(st == GC_OK, "Vertex-colored C4 canonicalize status");
    CHECK(order_u64 == 4, "Vertex-colored C4 |Aut| == 4");
    check_perm_and_rank(4, p4, r4);
    CHECK(
        vc4[p4[0]] == 1 && vc4[p4[1]] == 1 && vc4[p4[2]] == 2 && vc4[p4[3]] == 2,
        "Canonical positions grouped by increasing vertex color"
    );
    csr_free(&vc_g);

    /* 4. Edge-colored C4: alternating edge colors [1, 2, 1, 2] -> |Aut| = 4 */
    edge_item_t ec4_edges[4] = {{0, 1, 1, 1}, {1, 2, 2, 1}, {2, 3, 1, 1}, {0, 3, 2, 1}};
    csr_graph_t ec_g = csr_from_edges(4, 0, ec4_edges, 4, NULL);
    st = gc_canonicalize_csr(
        ws, ec_g.n, ec_g.directed, ec_g.offsets, ec_g.targets, NULL, ec_g.ecolors, NULL,
        p4, r4, &order_u64, NULL, NULL, 0, NULL
    );
    CHECK(st == GC_OK, "Edge-colored C4 canonicalize status");
    CHECK(order_u64 == 4, "Edge-colored C4 |Aut| == 4");
    csr_free(&ec_g);

    /* 5. Multigraph triangle with multiplicities (1, 2, 2) -> |Aut| = 2 */
    edge_item_t mg_edges[3] = {{0, 1, 1, 1}, {1, 2, 1, 2}, {0, 2, 1, 2}};
    csr_graph_t mg = csr_from_edges(3, 0, mg_edges, 3, NULL);
    int32_t p3[3], r3[3];
    st = gc_canonicalize_csr(
        ws, mg.n, mg.directed, mg.offsets, mg.targets, NULL, NULL, mg.mults,
        p3, r3, &order_u64, NULL, NULL, 0, NULL
    );
    CHECK(st == GC_OK, "Multigraph triangle canonicalize status");
    CHECK(order_u64 == 2, "Multigraph triangle |Aut| == 2");
    csr_free(&mg);

    /* 6. UInt64 overflow test: K_21 (|Aut| = 21! > UINT64_MAX) */
    edge_item_t k21_edges[210];
    int32_t ek = 0;
    for (int32_t u = 0; u < 21; u++) {
        for (int32_t v = u + 1; v < 21; v++) {
            k21_edges[ek++] = (edge_item_t){u, v, 1, 1};
        }
    }
    csr_graph_t k21 = csr_from_edges(21, 0, k21_edges, 210, NULL);
    int32_t p21[21];
    uint64_t f21[32];
    int32_t flen21 = 0;
    st = gc_canonicalize_csr(
        ws, k21.n, k21.directed, k21.offsets, k21.targets, NULL, NULL, NULL,
        p21, NULL, &order_u64, &order_log10, f21, 32, &flen21
    );
    CHECK(st == GC_OK, "K21 overflow canonicalize status");
    CHECK(order_u64 == 0, "K21 order_u64 == 0 on UInt64 overflow");
    double expected_lg = 0.0;
    for (int k = 2; k <= 21; k++) expected_lg += log10((double)k);
    CHECK(fabs(order_log10 - expected_lg) < 1e-11, "K21 order_log10 == log10(21!)");
    double factors_lg = 0.0;
    for (int32_t i = 0; i < flen21; i++) {
        CHECK(f21[i] > 1, "K21 factor > 1");
        factors_lg += log10((double)f21[i]);
    }
    CHECK(fabs(factors_lg - expected_lg) < 1e-11, "K21 factors product == 21!");
    csr_free(&k21);

    /* 7. Empty graph (n == 0) */
    st = gc_canonicalize_csr(
        ws, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &order_u64, &order_log10, NULL, 0, &factors_len
    );
    CHECK(st == GC_OK, "Empty graph canonicalize status");
    CHECK(order_u64 == 1 && order_log10 == 0.0 && factors_len == 0, "Empty graph order == 1");
}

static void test_hash128(gc_workspace_t* ws) {
    /* Isomorphic relabelings of Petersen yield identical 128-bit hash */
    csr_graph_t pet = build_petersen();
    uint64_t hlo1 = 0, hhi1 = 0, hlo2 = 0, hhi2 = 0;
    int32_t st = gc_canonical_hash128_csr(
        ws, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL, &hlo1, &hhi1
    );
    CHECK(st == GC_OK, "Petersen hash128 status");
    CHECK((hlo1 | hhi1) != 0, "Petersen hash128 non-zero");

    const int32_t perm_p[10] = {4, 9, 2, 7, 0, 5, 8, 3, 6, 1};
    csr_graph_t pet_r = relabel_csr(&pet, perm_p, 1);
    st = gc_canonical_hash128_csr(
        ws, pet_r.n, pet_r.directed, pet_r.offsets, pet_r.targets, NULL, NULL, NULL, &hlo2, &hhi2
    );
    CHECK(st == GC_OK, "Relabeled Petersen hash128 status");
    CHECK(hlo1 == hlo2 && hhi1 == hhi2, "Relabeled Petersen identical 128-bit hash");
    csr_free(&pet);
    csr_free(&pet_r);

    /* Rook(4) vs Shrikhande: strongly regular (16, 6, 2, 2), non-isomorphic! */
    csr_graph_t rook = build_rook4();
    csr_graph_t shrik = build_shrikhande();
    uint64_t rlo = 0, rhi = 0, slo = 0, shi = 0;
    st = gc_canonical_hash128_csr(
        ws, rook.n, rook.directed, rook.offsets, rook.targets, NULL, NULL, NULL, &rlo, &rhi
    );
    CHECK(st == GC_OK, "Rook(4) hash128 status");
    st = gc_canonical_hash128_csr(
        ws, shrik.n, shrik.directed, shrik.offsets, shrik.targets, NULL, NULL, NULL, &slo, &shi
    );
    CHECK(st == GC_OK, "Shrikhande hash128 status");
    CHECK(rlo != slo || rhi != shi, "Rook(4) and Shrikhande have distinct 128-bit hashes");

    /* Relabeled Shrikhande matches Shrikhande hash */
    int32_t perm16[16];
    for (int32_t i = 0; i < 16; i++) perm16[i] = (i * 5 + 3) % 16;
    csr_graph_t shrik_r = relabel_csr(&shrik, perm16, 1);
    uint64_t slo2 = 0, shi2 = 0;
    st = gc_canonical_hash128_csr(
        ws, shrik_r.n, shrik_r.directed, shrik_r.offsets, shrik_r.targets, NULL, NULL, NULL,
        &slo2, &shi2
    );
    CHECK(st == GC_OK, "Relabeled Shrikhande hash128 status");
    CHECK(slo == slo2 && shi == shi2, "Relabeled Shrikhande identical 128-bit hash");

    csr_free(&rook);
    csr_free(&shrik);
    csr_free(&shrik_r);
}

static void test_automorphism_group(gc_workspace_t* ws) {
    /* Two-phase cached query on Petersen */
    csr_graph_t pet = build_petersen();
    int32_t orbits[10];
    uint64_t order_u64 = 0;
    double order_log10 = 0.0;
    int32_t num_gens = -1, total_supp = -1;

    int32_t st = gc_automorphism_group_csr(
        ws, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL,
        orbits, &order_u64, &order_log10, &num_gens, &total_supp,
        NULL, 0, NULL, NULL, 0
    );
    CHECK(st == GC_OK, "Petersen aut group phase-1 status");
    CHECK(order_u64 == 120, "Petersen aut group |Aut| == 120");
    CHECK(fabs(order_log10 - log10(120.0)) < 1e-12, "Petersen aut group log10");
    CHECK(num_gens > 0 && total_supp > 0, "Petersen aut group has non-trivial generators");
    for (int32_t v = 0; v < 10; v++) {
        CHECK(orbits[v] == 0, "Petersen is vertex-transitive (all orbits == 0)");
    }

    /* Phase 2: copy cached generators with exact buffers */
    int32_t* goff = (int32_t*)malloc((size_t)(num_gens + 1) * sizeof(int32_t));
    int32_t* gdom = (int32_t*)malloc((size_t)total_supp * sizeof(int32_t));
    int32_t* gimg = (int32_t*)malloc((size_t)total_supp * sizeof(int32_t));
    int32_t ng2 = 0, ts2 = 0;
    st = gc_workspace_copy_last_generators(
        ws, goff, num_gens + 1, gdom, gimg, total_supp, &ng2, &ts2
    );
    CHECK(st == GC_OK, "Petersen phase-2 copy_last_generators status");
    CHECK(ng2 == num_gens && ts2 == total_supp, "phase-2 reports identical counts");
    CHECK(goff[num_gens] == total_supp, "gen_offsets[num_gens] == total_support");
    verify_sparse_generators_preserve_edges(&pet, num_gens, goff, gdom, gimg);
    free(goff);
    free(gdom);
    free(gimg);
    csr_free(&pet);

    /* Rook(4): single-phase buffer too small -> recover with copy_last_generators */
    csr_graph_t rook = build_rook4();
    int32_t r_orbits[16];
    int32_t tiny_off[1];
    st = gc_automorphism_group_csr(
        ws, rook.n, rook.directed, rook.offsets, rook.targets, NULL, NULL, NULL,
        r_orbits, &order_u64, NULL, &num_gens, &total_supp,
        tiny_off, 1, NULL, NULL, 0
    );
    CHECK(st == GC_ERR_BUFFER_TOO_SMALL, "Rook(4) small buffer returns GC_ERR_BUFFER_TOO_SMALL");
    CHECK(order_u64 == 1152, "Rook(4) |Aut| == 1152 even on buffer too small");
    goff = (int32_t*)malloc((size_t)(num_gens + 1) * sizeof(int32_t));
    gdom = (int32_t*)malloc((size_t)total_supp * sizeof(int32_t));
    gimg = (int32_t*)malloc((size_t)total_supp * sizeof(int32_t));
    st = gc_workspace_copy_last_generators(
        ws, goff, num_gens + 1, gdom, gimg, total_supp, NULL, NULL
    );
    CHECK(st == GC_OK, "Rook(4) recovery via copy_last_generators succeeds");
    verify_sparse_generators_preserve_edges(&rook, num_gens, goff, gdom, gimg);
    free(goff);
    free(gdom);
    free(gimg);
    csr_free(&rook);
}

static void test_is_isomorphic(gc_workspace_t* ws) {
    /* Isomorphic colored multigraph with witness verification */
    edge_item_t edges[5] = {
        {0, 1, 1, 2}, {1, 2, 2, 1}, {2, 3, 1, 1}, {3, 4, 2, 3}, {4, 0, 1, 1}
    };
    int32_t vc[5] = {10, 20, 10, 30, 20};
    csr_graph_t g1 = csr_from_edges(5, 0, edges, 5, vc);
    const int32_t perm[5] = {2, 4, 0, 3, 1};
    csr_graph_t g2 = relabel_csr(&g1, perm, 1);

    uint8_t iso_flag = 0;
    int32_t witness[5] = {-1, -1, -1, -1, -1};
    int32_t st = gc_is_isomorphic_csr(
        ws,
        g1.n, g1.directed, g1.offsets, g1.targets, g1.vcolors, g1.ecolors, g1.mults,
        g2.n, g2.directed, g2.offsets, g2.targets, g2.vcolors, g2.ecolors, g2.mults,
        &iso_flag, witness
    );
    CHECK(st == GC_OK, "Isomorphic colored multigraph status");
    CHECK(iso_flag == 1, "Isomorphic colored multigraph returns 1");

    /* Verify witness: relabel(g1, witness) == g2 (vertex witness[v] of g1 maps to v of g2) */
    uint8_t seen[5] = {0};
    for (int32_t v = 0; v < 5; v++) {
        CHECK(witness[v] >= 0 && witness[v] < 5, "witness entry in range");
        CHECK(!seen[witness[v]], "witness is bijection");
        seen[witness[v]] = 1;
        CHECK(g1.vcolors[witness[v]] == g2.vcolors[v], "witness preserves vertex colors");
    }
    /* Build adjacency/color/mult matrices for g1 and g2 and check witness mapping */
    int32_t m1[25] = {0}, c1[25] = {0}, m2[25] = {0}, c2[25] = {0};
    for (int32_t u = 0; u < 5; u++) {
        for (int32_t idx = g1.offsets[u]; idx < g1.offsets[u + 1]; idx++) {
            int32_t v = g1.targets[idx];
            m1[u * 5 + v] = m1[v * 5 + u] = g1.mults[idx];
            c1[u * 5 + v] = c1[v * 5 + u] = g1.ecolors[idx];
        }
        for (int32_t idx = g2.offsets[u]; idx < g2.offsets[u + 1]; idx++) {
            int32_t v = g2.targets[idx];
            m2[u * 5 + v] = m2[v * 5 + u] = g2.mults[idx];
            c2[u * 5 + v] = c2[v * 5 + u] = g2.ecolors[idx];
        }
    }
    for (int32_t u = 0; u < 5; u++) {
        for (int32_t v = 0; v < 5; v++) {
            int32_t wu = witness[u], wv = witness[v];
            CHECK(m1[wu * 5 + wv] == m2[u * 5 + v], "witness preserves multiplicities");
            CHECK(c1[wu * 5 + wv] == c2[u * 5 + v], "witness preserves edge colors");
        }
    }
    csr_free(&g1);
    csr_free(&g2);

    /* Non-isomorphic: Rook(4) vs Shrikhande */
    csr_graph_t rook = build_rook4();
    csr_graph_t shrik = build_shrikhande();
    st = gc_is_isomorphic_csr(
        ws,
        rook.n, rook.directed, rook.offsets, rook.targets, NULL, NULL, NULL,
        shrik.n, shrik.directed, shrik.offsets, shrik.targets, NULL, NULL, NULL,
        &iso_flag, NULL
    );
    CHECK(st == GC_OK, "Rook(4) vs Shrikhande status");
    CHECK(iso_flag == 0, "Rook(4) and Shrikhande are non-isomorphic");
    csr_free(&rook);
    csr_free(&shrik);
}

static void test_errors_and_reuse(void) {
    CHECK(gc_workspace_create(-1) == NULL, "negative capacity returns NULL");
    gc_workspace_destroy(NULL); /* safe no-op */

    gc_workspace_t* ws = gc_workspace_create(16);
    CHECK(ws != NULL, "workspace create succeeds");

    int32_t dummy_off[3] = {0, 1, 1};
    int32_t dummy_tgt[1] = {1};
    int32_t perm[2];
    uint64_t hlo = 0, hhi = 0;
    uint8_t iso = 0;

    /* NULL checks */
    CHECK(
        gc_canonicalize_csr(NULL, 2, 0, dummy_off, dummy_tgt, NULL, NULL, NULL, perm, NULL, NULL, NULL, NULL, 0, NULL) == GC_ERR_NULL,
        "NULL ws -> GC_ERR_NULL"
    );
    CHECK(
        gc_canonicalize_csr(ws, 2, 0, NULL, dummy_tgt, NULL, NULL, NULL, perm, NULL, NULL, NULL, NULL, 0, NULL) == GC_ERR_NULL,
        "NULL offsets -> GC_ERR_NULL"
    );
    CHECK(
        gc_canonicalize_csr(ws, 2, 0, dummy_off, NULL, NULL, NULL, NULL, perm, NULL, NULL, NULL, NULL, 0, NULL) == GC_ERR_NULL,
        "NULL targets -> GC_ERR_NULL"
    );
    CHECK(
        gc_canonicalize_csr(ws, 2, 0, dummy_off, dummy_tgt, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, NULL) == GC_ERR_NULL,
        "NULL perm_out -> GC_ERR_NULL"
    );
    CHECK(
        gc_canonical_hash128_csr(ws, 2, 0, dummy_off, dummy_tgt, NULL, NULL, NULL, NULL, &hhi) == GC_ERR_NULL,
        "NULL hash_lo_out -> GC_ERR_NULL"
    );
    CHECK(
        gc_is_isomorphic_csr(ws, 2, 0, dummy_off, dummy_tgt, NULL, NULL, NULL, 2, 0, dummy_off, dummy_tgt, NULL, NULL, NULL, NULL, NULL) == GC_ERR_NULL,
        "NULL isomorphic_out -> GC_ERR_NULL"
    );

    /* Invalid arg checks */
    CHECK(
        gc_canonicalize_csr(ws, -1, 0, dummy_off, dummy_tgt, NULL, NULL, NULL, perm, NULL, NULL, NULL, NULL, 0, NULL) == GC_ERR_INVALID_ARG,
        "negative n -> GC_ERR_INVALID_ARG"
    );
    int32_t bad_off[3] = {0, 2, 1};
    CHECK(
        gc_canonicalize_csr(ws, 2, 0, bad_off, dummy_tgt, NULL, NULL, NULL, perm, NULL, NULL, NULL, NULL, 0, NULL) == GC_ERR_INVALID_ARG,
        "non-monotonic offsets -> GC_ERR_INVALID_ARG"
    );
    int32_t bad_tgt[1] = {2};
    CHECK(
        gc_canonicalize_csr(ws, 2, 0, dummy_off, bad_tgt, NULL, NULL, NULL, perm, NULL, NULL, NULL, NULL, 0, NULL) == GC_ERR_INVALID_ARG,
        "out-of-range target -> GC_ERR_INVALID_ARG"
    );
    int32_t bad_mult[1] = {-1};
    CHECK(
        gc_canonicalize_csr(ws, 2, 0, dummy_off, dummy_tgt, NULL, NULL, bad_mult, perm, NULL, NULL, NULL, NULL, 0, NULL) == GC_ERR_INVALID_ARG,
        "negative mult -> GC_ERR_INVALID_ARG"
    );
    int32_t goff_buf[4];
    CHECK(
        gc_workspace_copy_last_generators(ws, goff_buf, 4, NULL, NULL, 0, NULL, NULL) == GC_ERR_INVALID_ARG,
        "copy_last_generators before aut call -> GC_ERR_INVALID_ARG"
    );

    /* Small factors buffer check */
    uint64_t fbuf[1];
    int32_t flen = 0;
    CHECK(
        gc_canonicalize_csr(ws, 2, 0, dummy_off, dummy_tgt, NULL, NULL, NULL, perm, NULL, NULL, NULL, fbuf, 0, &flen) == GC_ERR_BUFFER_TOO_SMALL,
        "factors_cap too small -> GC_ERR_BUFFER_TOO_SMALL"
    );
    CHECK(flen == 1, "factors_len_out populated on GC_ERR_BUFFER_TOO_SMALL");

    /* 100 iterations of workspace reuse */
    csr_graph_t pet = build_petersen();
    int32_t p10[10], r10[10], orbs[10];
    uint64_t ord = 0;
    uint64_t ref_lo = 0, ref_hi = 0;
    CHECK(
        gc_canonical_hash128_csr(ws, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL, &ref_lo, &ref_hi) == GC_OK,
        "reuse reference hash"
    );
    for (int iter = 0; iter < 100; iter++) {
        CHECK(
            gc_canonicalize_csr(ws, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL, p10, r10, &ord, NULL, NULL, 0, NULL) == GC_OK,
            "reuse canonicalize"
        );
        CHECK(ord == 120, "reuse order == 120");
        CHECK(
            gc_canonical_hash128_csr(ws, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL, &hlo, &hhi) == GC_OK,
            "reuse hash128"
        );
        CHECK(hlo == ref_lo && hhi == ref_hi, "reuse hash matches reference");
        int32_t ng = 0, ts = 0;
        CHECK(
            gc_automorphism_group_csr(ws, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL, orbs, &ord, NULL, &ng, &ts, NULL, 0, NULL, NULL, 0) == GC_OK,
            "reuse aut group"
        );
        CHECK(ord == 120 && ng > 0 && ts > 0, "reuse aut stats");
        CHECK(
            gc_is_isomorphic_csr(ws, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL, pet.n, pet.directed, pet.offsets, pet.targets, NULL, NULL, NULL, &iso, NULL) == GC_OK,
            "reuse is_isomorphic"
        );
        CHECK(iso == 1, "reuse self-isomorphic");
    }
    csr_free(&pet);
    gc_workspace_destroy(ws);
}

static void test_directed_normalization_negative_and_prevalidation(void) {
    gc_workspace_t* ws = gc_workspace_create(32);
    CHECK(ws != NULL, "create workspace for extended C-ABI checks");

    /* 1. Directed hash128, automorphism_group, and is_isomorphic with witness */
    edge_item_t dc5_edges[5] = {
        {0, 1, 1, 1}, {1, 2, 1, 1}, {2, 3, 1, 1}, {3, 4, 1, 1}, {4, 0, 1, 1}
    };
    csr_graph_t dc5 = csr_from_edges(5, 1, dc5_edges, 5, NULL);
    const int32_t perm5[5] = {2, 4, 1, 3, 0};
    csr_graph_t dc5_r = relabel_csr(&dc5, perm5, 0);

    uint64_t dhlo1 = 0, dhhi1 = 0, dhlo2 = 0, dhhi2 = 0;
    CHECK(
        gc_canonical_hash128_csr(ws, dc5.n, 1, dc5.offsets, dc5.targets, NULL, NULL, NULL, &dhlo1, &dhhi1) == GC_OK,
        "directed C5 hash128 status"
    );
    CHECK(
        gc_canonical_hash128_csr(ws, dc5_r.n, 1, dc5_r.offsets, dc5_r.targets, NULL, NULL, NULL, &dhlo2, &dhhi2) == GC_OK,
        "relabeled directed C5 hash128 status"
    );
    CHECK(dhlo1 == dhlo2 && dhhi1 == dhhi2, "directed C5 hash128 relabeling invariance");

    int32_t d_orbs[5] = {-1, -1, -1, -1, -1};
    uint64_t d_ord = 0;
    int32_t d_ng = -1, d_ts = -1;
    CHECK(
        gc_automorphism_group_csr(
            ws, dc5.n, 1, dc5.offsets, dc5.targets, NULL, NULL, NULL,
            d_orbs, &d_ord, NULL, &d_ng, &d_ts, NULL, 0, NULL, NULL, 0
        ) == GC_OK,
        "directed C5 aut group status"
    );
    CHECK(d_ord == 5 && d_ng > 0 && d_ts > 0, "directed C5 |Aut| == 5");
    for (int32_t v = 0; v < 5; v++) {
        CHECK(d_orbs[v] == 0, "directed C5 orbits all 0");
    }
    int32_t* d_goff = (int32_t*)malloc((size_t)(d_ng + 1) * sizeof(int32_t));
    int32_t* d_gdom = (int32_t*)malloc((size_t)d_ts * sizeof(int32_t));
    int32_t* d_gimg = (int32_t*)malloc((size_t)d_ts * sizeof(int32_t));
    CHECK(
        gc_workspace_copy_last_generators(ws, d_goff, d_ng + 1, d_gdom, d_gimg, d_ts, NULL, NULL) == GC_OK,
        "directed C5 copy_last_generators status"
    );
    verify_sparse_generators_preserve_edges(&dc5, d_ng, d_goff, d_gdom, d_gimg);
    free(d_goff);
    free(d_gdom);
    free(d_gimg);

    uint8_t d_iso = 0;
    int32_t d_wit[5] = {-1, -1, -1, -1, -1};
    CHECK(
        gc_is_isomorphic_csr(
            ws,
            dc5.n, 1, dc5.offsets, dc5.targets, NULL, NULL, NULL,
            dc5_r.n, 1, dc5_r.offsets, dc5_r.targets, NULL, NULL, NULL,
            &d_iso, d_wit
        ) == GC_OK,
        "directed C5 is_isomorphic status"
    );
    CHECK(d_iso == 1, "directed C5 isomorphic to relabeling");
    for (int32_t v = 0; v < 5; v++) {
        CHECK(d_wit[v] >= 0 && d_wit[v] < 5, "directed C5 witness in range");
    }

    /* 2. Pre-validation non-mutation on negative caps / NULL */
    int32_t sent_orbs[5] = {77, 77, 77, 77, 77};
    uint64_t sent_ord = 9999;
    int32_t sent_ng = 88, sent_ts = 99;
    int32_t dummy_goff[8];
    CHECK(
        gc_automorphism_group_csr(
            ws, dc5.n, 1, dc5.offsets, dc5.targets, NULL, NULL, NULL,
            sent_orbs, &sent_ord, NULL, &sent_ng, &sent_ts,
            dummy_goff, -1, NULL, NULL, 0
        ) == GC_ERR_INVALID_ARG,
        "negative gen_offsets_cap returns GC_ERR_INVALID_ARG"
    );
    CHECK(
        sent_orbs[0] == 77 && sent_ord == 9999 && sent_ng == 88 && sent_ts == 99,
        "negative gen_offsets_cap does not mutate outputs"
    );
    CHECK(
        gc_automorphism_group_csr(
            ws, dc5.n, 1, dc5.offsets, dc5.targets, NULL, NULL, NULL,
            sent_orbs, &sent_ord, NULL, &sent_ng, &sent_ts,
            dummy_goff, 8, NULL, NULL, -1
        ) == GC_ERR_INVALID_ARG,
        "negative gen_support_cap returns GC_ERR_INVALID_ARG"
    );
    CHECK(
        sent_orbs[0] == 77 && sent_ord == 9999 && sent_ng == 88 && sent_ts == 99,
        "negative gen_support_cap does not mutate outputs"
    );

    /* gc_workspace_copy_last_generators error paths: NULL & negative caps must not mutate counts */
    int32_t c_ng = 55, c_ts = 66;
    CHECK(
        gc_workspace_copy_last_generators(ws, NULL, 8, NULL, NULL, 8, &c_ng, &c_ts) == GC_ERR_NULL,
        "copy_last_generators NULL gen_offsets_out returns GC_ERR_NULL"
    );
    CHECK(c_ng == 55 && c_ts == 66, "copy_last_generators NULL does not mutate counts");
    CHECK(
        gc_workspace_copy_last_generators(ws, dummy_goff, -1, NULL, NULL, 8, &c_ng, &c_ts) == GC_ERR_INVALID_ARG,
        "copy_last_generators negative gen_offsets_cap returns GC_ERR_INVALID_ARG"
    );
    CHECK(c_ng == 55 && c_ts == 66, "copy_last_generators negative cap does not mutate counts");
    CHECK(
        gc_workspace_copy_last_generators(ws, dummy_goff, 8, NULL, NULL, -2, &c_ng, &c_ts) == GC_ERR_INVALID_ARG,
        "copy_last_generators negative gen_support_cap returns GC_ERR_INVALID_ARG"
    );
    CHECK(c_ng == 55 && c_ts == 66, "copy_last_generators negative support cap does not mutate counts");
    CHECK(
        gc_workspace_copy_last_generators(ws, dummy_goff, 8, NULL, NULL, 8, &c_ng, &c_ts) == GC_ERR_NULL,
        "copy_last_generators NULL domain/images with non-empty support returns GC_ERR_NULL"
    );
    CHECK(c_ng == d_ng && c_ts == d_ts, "cached generators preserved after rejected aut call");

    /* 3. n1 != n2 and directed1 != directed2 */
    csr_graph_t pet = build_petersen();
    uint8_t mismatch_iso = 1;
    CHECK(
        gc_is_isomorphic_csr(
            ws,
            dc5.n, 1, dc5.offsets, dc5.targets, NULL, NULL, NULL,
            pet.n, 0, pet.offsets, pet.targets, NULL, NULL, NULL,
            &mismatch_iso, NULL
        ) == GC_OK && mismatch_iso == 0,
        "n1 != n2 and directed1 != directed2 returns GC_OK with iso == 0"
    );
    mismatch_iso = 1;
    CHECK(
        gc_is_isomorphic_csr(
            ws,
            dc5.n, 1, dc5.offsets, dc5.targets, NULL, NULL, NULL,
            dc5.n, 0, dc5.offsets, dc5.targets, NULL, NULL, NULL,
            &mismatch_iso, NULL
        ) == GC_OK && mismatch_iso == 0,
        "directed1 != directed2 (same n) returns GC_OK with iso == 0"
    );
    int32_t bad_tgt_m[1] = {99};
    int32_t bad_off_m[3] = {0, 1, 1};
    CHECK(
        gc_is_isomorphic_csr(
            ws,
            dc5.n, 1, dc5.offsets, dc5.targets, NULL, NULL, NULL,
            2, 0, bad_off_m, bad_tgt_m, NULL, NULL, NULL,
            &mismatch_iso, NULL
        ) == GC_ERR_INVALID_ARG,
        "n1 != n2 still validates malformed second graph"
    );

    /* 4. mult == 0 skipping and duplicate-edge multiplicity merging */
    edge_item_t dup_edges[5] = {
        {1, 0, 1, 1}, {0, 1, 1, 2}, {0, 2, 1, 0}, {1, 2, 1, 1}, {2, 0, 1, 1}
    };
    csr_graph_t g_dup = csr_from_edges(3, 0, dup_edges, 5, NULL);
    edge_item_t clean_edges[3] = {
        {0, 1, 1, 3}, {1, 2, 1, 1}, {0, 2, 1, 1}
    };
    csr_graph_t g_clean = csr_from_edges(3, 0, clean_edges, 3, NULL);
    uint8_t dup_iso = 0;
    CHECK(
        gc_is_isomorphic_csr(
            ws,
            g_dup.n, 0, g_dup.offsets, g_dup.targets, NULL, g_dup.ecolors, g_dup.mults,
            g_clean.n, 0, g_clean.offsets, g_clean.targets, NULL, g_clean.ecolors, g_clean.mults,
            &dup_iso, NULL
        ) == GC_OK && dup_iso == 1,
        "mult == 0 skipped and duplicate edges merged cleanly"
    );
    uint64_t dup_lo = 0, dup_hi = 0, cln_lo = 0, cln_hi = 0;
    CHECK(
        gc_canonical_hash128_csr(ws, g_dup.n, 0, g_dup.offsets, g_dup.targets, NULL, g_dup.ecolors, g_dup.mults, &dup_lo, &dup_hi) == GC_OK &&
        gc_canonical_hash128_csr(ws, g_clean.n, 0, g_clean.offsets, g_clean.targets, NULL, g_clean.ecolors, g_clean.mults, &cln_lo, &cln_hi) == GC_OK &&
        dup_lo == cln_lo && dup_hi == cln_hi,
        "merged duplicate graph has identical 128-bit hash"
    );
    csr_free(&g_dup);
    csr_free(&g_clean);

    /* 5. Negative INT32_MIN vertex colors */
    int32_t neg_vc[4] = {INT32_MIN, -1, INT32_MIN, -1};
    edge_item_t c4_e[4] = {{0, 1, 1, 1}, {1, 2, 1, 1}, {2, 3, 1, 1}, {0, 3, 1, 1}};
    csr_graph_t g_neg = csr_from_edges(4, 0, c4_e, 4, neg_vc);
    const int32_t perm4[4] = {1, 2, 3, 0};
    csr_graph_t g_neg_r = relabel_csr(&g_neg, perm4, 1);
    int32_t p_neg[4], r_neg[4];
    uint64_t ord_neg = 0;
    CHECK(
        gc_canonicalize_csr(
            ws, g_neg.n, 0, g_neg.offsets, g_neg.targets, g_neg.vcolors, NULL, NULL,
            p_neg, r_neg, &ord_neg, NULL, NULL, 0, NULL
        ) == GC_OK && ord_neg == 4,
        "INT32_MIN vertex colors canonicalize cleanly"
    );
    check_perm_and_rank(4, p_neg, r_neg);
    CHECK(
        neg_vc[p_neg[0]] == INT32_MIN && neg_vc[p_neg[1]] == INT32_MIN &&
        neg_vc[p_neg[2]] == -1 && neg_vc[p_neg[3]] == -1,
        "INT32_MIN vertex colors ordered before -1"
    );
    uint8_t neg_iso = 0;
    CHECK(
        gc_is_isomorphic_csr(
            ws,
            g_neg.n, 0, g_neg.offsets, g_neg.targets, g_neg.vcolors, NULL, NULL,
            g_neg_r.n, 0, g_neg_r.offsets, g_neg_r.targets, g_neg_r.vcolors, NULL, NULL,
            &neg_iso, NULL
        ) == GC_OK && neg_iso == 1,
        "INT32_MIN vertex colors isomorphism"
    );
    csr_free(&g_neg);
    csr_free(&g_neg_r);
    csr_free(&pet);
    csr_free(&dc5);
    csr_free(&dc5_r);
    gc_workspace_destroy(ws);
}

int main(void) {
    gc_workspace_t* ws = gc_workspace_create(64);
    CHECK(ws != NULL, "create main workspace");

    test_canonicalize(ws);
    test_hash128(ws);
    test_automorphism_group(ws);
    test_is_isomorphic(ws);

    gc_workspace_destroy(ws);

    test_errors_and_reuse();
    test_directed_normalization_negative_and_prevalidation();

    printf("All %d C-ABI smoke checks passed!\n", g_checks);
    return 0;
}
