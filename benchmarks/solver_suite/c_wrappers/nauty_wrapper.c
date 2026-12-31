/*
 * C driver for nauty 2.9.3 (densenauty, sparsenauty, Traces).
 * Compiled into libnauty_shared.so with -DWORDSIZE=64 -DMAXN=0 -O3 -march=native -mpopcnt.
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "nauty.h"
#include "nausparse.h"
#include "nautinv.h"
#include "traces.h"

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

typedef struct {
    int vertex;
    int color;
} VertexColor;

static int cmp_vertex_color(const void* a, const void* b) {
    const VertexColor* va = (const VertexColor*)a;
    const VertexColor* vb = (const VertexColor*)b;
    if (va->color < vb->color) return -1;
    if (va->color > vb->color) return 1;
    return (va->vertex < vb->vertex) ? -1 : (va->vertex > vb->vertex ? 1 : 0);
}

static int cmp_int(const void* a, const void* b) {
    int x = *(const int*)a;
    int y = *(const int*)b;
    return (x < y) ? -1 : (x > y ? 1 : 0);
}

static void build_lab_ptn(int n, const int* colors, int* lab, int* ptn) {
    VertexColor* vc = (VertexColor*)malloc((size_t)n * sizeof(VertexColor));
    for (int i = 0; i < n; ++i) {
        vc[i].vertex = i;
        vc[i].color = colors[i];
    }
    qsort(vc, (size_t)n, sizeof(VertexColor), cmp_vertex_color);
    for (int i = 0; i < n; ++i) {
        lab[i] = vc[i].vertex;
        if (i + 1 < n && vc[i].color == vc[i + 1].color) {
            ptn[i] = 1;
        } else {
            ptn[i] = 0;
        }
    }
    free(vc);
}

/* --- Dense nauty handle --- */

typedef struct {
    int n;
    int m_words;
    int directed;
    graph* g;
    graph* canong;
    int* lab0;
    int* ptn0;
    int* lab;
    int* ptn;
    int* orbits;
} NautyDenseHandle;

void* nauty_dense_create(int n, int m_edges, const int* u, const int* v,
                         const int* colors, int directed) {
    NautyDenseHandle* h = (NautyDenseHandle*)calloc(1, sizeof(NautyDenseHandle));
    if (!h) return NULL;
    h->n = n;
    h->m_words = SETWORDSNEEDED(n);
    h->directed = directed ? 1 : 0;

    size_t gwords = (size_t)h->m_words * (size_t)n;
    h->g = (graph*)calloc(gwords > 0 ? gwords : 1, sizeof(graph));
    h->canong = (graph*)calloc(gwords > 0 ? gwords : 1, sizeof(graph));
    h->lab0 = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
    h->ptn0 = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
    h->lab = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
    h->ptn = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
    h->orbits = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));

    if (n > 0) {
        build_lab_ptn(n, colors, h->lab0, h->ptn0);
    }

    for (int e = 0; e < m_edges; ++e) {
        int a = u[e];
        int b = v[e];
        if (a < 0 || a >= n || b < 0 || b >= n) continue;
        if (directed) {
            ADDONEARC(h->g, a, b, h->m_words);
        } else if (a != b) {
            ADDONEEDGE(h->g, a, b, h->m_words);
        }
    }
    return h;
}

void nauty_dense_free(void* ptr) {
    NautyDenseHandle* h = (NautyDenseHandle*)ptr;
    if (!h) return;
    free(h->g);
    free(h->canong);
    free(h->lab0);
    free(h->ptn0);
    free(h->lab);
    free(h->ptn);
    free(h->orbits);
    free(h);
}

int nauty_dense_run(void* ptr, int getcanon, int schreier,
                    double* out_grpsize1, int* out_grpsize2,
                    int* out_lab, unsigned long* out_nodes,
                    double* out_elapsed_ns) {
    NautyDenseHandle* h = (NautyDenseHandle*)ptr;
    if (!h) return -1;

    DEFAULTOPTIONS_GRAPH(graph_options);
    DEFAULTOPTIONS_DIGRAPH(digraph_options);
    optionblk options = h->directed ? digraph_options : graph_options;
    options.getcanon = getcanon ? TRUE : FALSE;
    options.defaultptn = FALSE;
    options.schreier = schreier ? TRUE : FALSE;

    statsblk stats;
    memcpy(h->lab, h->lab0, (size_t)h->n * sizeof(int));
    memcpy(h->ptn, h->ptn0, (size_t)h->n * sizeof(int));

    double t0 = now_ns();
    densenauty(h->g, h->lab, h->ptn, h->orbits, &options, &stats,
               h->m_words, h->n, getcanon ? h->canong : NULL);
    double t1 = now_ns();

    if (out_grpsize1) *out_grpsize1 = stats.grpsize1;
    if (out_grpsize2) *out_grpsize2 = stats.grpsize2;
    if (out_nodes) *out_nodes = stats.numnodes;
    if (out_elapsed_ns) *out_elapsed_ns = t1 - t0;
    if (out_lab && getcanon) {
        memcpy(out_lab, h->lab, (size_t)h->n * sizeof(int));
    }
    return stats.errstatus;
}

/* --- Sparse nauty & Traces handle --- */

typedef struct {
    int n;
    int directed;
    sparsegraph sg;
    sparsegraph cg;
    int* lab0;
    int* ptn0;
    int* lab;
    int* ptn;
    int* orbits;
} NautySparseHandle;

void* nauty_sparse_create(int n, int m_edges, const int* u, const int* v,
                          const int* colors, int directed) {
    NautySparseHandle* h = (NautySparseHandle*)calloc(1, sizeof(NautySparseHandle));
    if (!h) return NULL;
    h->n = n;
    h->directed = directed ? 1 : 0;

    int* raw_deg = (int*)calloc((size_t)(n > 0 ? n : 1), sizeof(int));
    for (int e = 0; e < m_edges; ++e) {
        int a = u[e];
        int b = v[e];
        if (a < 0 || a >= n || b < 0 || b >= n) continue;
        if (directed) {
            raw_deg[a]++;
        } else if (a != b) {
            raw_deg[a]++;
            raw_deg[b]++;
        }
    }

    size_t* off = (size_t*)malloc((size_t)(n + 1) * sizeof(size_t));
    off[0] = 0;
    for (int i = 0; i < n; ++i) {
        off[i + 1] = off[i] + (size_t)raw_deg[i];
    }
    size_t raw_total = off[n];
    int* tmp_e = (int*)malloc((raw_total > 0 ? raw_total : 1) * sizeof(int));
    int* cur = (int*)calloc((size_t)(n > 0 ? n : 1), sizeof(int));

    for (int e = 0; e < m_edges; ++e) {
        int a = u[e];
        int b = v[e];
        if (a < 0 || a >= n || b < 0 || b >= n) continue;
        if (directed) {
            tmp_e[off[a] + (size_t)cur[a]++] = b;
        } else if (a != b) {
            tmp_e[off[a] + (size_t)cur[a]++] = b;
            tmp_e[off[b] + (size_t)cur[b]++] = a;
        }
    }

    /* Sort and deduplicate adjacency rows */
    size_t nde = 0;
    for (int i = 0; i < n; ++i) {
        int d = cur[i];
        int* row = tmp_e + off[i];
        if (d > 1) {
            qsort(row, (size_t)d, sizeof(int), cmp_int);
            int w = 1;
            for (int j = 1; j < d; ++j) {
                if (row[j] != row[w - 1]) row[w++] = row[j];
            }
            cur[i] = w;
        }
        nde += (size_t)cur[i];
    }

    SG_INIT(h->sg);
    SG_ALLOC(h->sg, n, nde > 0 ? nde : 1, "nauty_sparse_create");
    h->sg.nv = n;
    h->sg.nde = nde;

    size_t pos = 0;
    for (int i = 0; i < n; ++i) {
        h->sg.v[i] = pos;
        h->sg.d[i] = cur[i];
        if (cur[i] > 0) {
            memcpy(h->sg.e + pos, tmp_e + off[i], (size_t)cur[i] * sizeof(int));
            pos += (size_t)cur[i];
        }
    }

    SG_INIT(h->cg);
    SG_ALLOC(h->cg, n, nde > 0 ? nde : 1, "nauty_sparse_create_cg");

    h->lab0 = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
    h->ptn0 = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
    h->lab = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
    h->ptn = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
    h->orbits = (int*)malloc((size_t)(n > 0 ? n : 1) * sizeof(int));

    if (n > 0) {
        build_lab_ptn(n, colors, h->lab0, h->ptn0);
    }

    free(raw_deg);
    free(off);
    free(tmp_e);
    free(cur);
    return h;
}

void nauty_sparse_free(void* ptr) {
    NautySparseHandle* h = (NautySparseHandle*)ptr;
    if (!h) return;
    SG_FREE(h->sg);
    SG_FREE(h->cg);
    free(h->lab0);
    free(h->ptn0);
    free(h->lab);
    free(h->ptn);
    free(h->orbits);
    free(h);
}

int nauty_sparse_run(void* ptr, int getcanon, int schreier,
                     double* out_grpsize1, int* out_grpsize2,
                     int* out_lab, unsigned long* out_nodes,
                     double* out_elapsed_ns) {
    NautySparseHandle* h = (NautySparseHandle*)ptr;
    if (!h) return -1;

    DEFAULTOPTIONS_SPARSEGRAPH(graph_options);
    DEFAULTOPTIONS_SPARSEDIGRAPH(digraph_options);
    optionblk options = h->directed ? digraph_options : graph_options;
    options.getcanon = getcanon ? TRUE : FALSE;
    options.defaultptn = FALSE;
    options.schreier = schreier ? TRUE : FALSE;

    statsblk stats;
    memcpy(h->lab, h->lab0, (size_t)h->n * sizeof(int));
    memcpy(h->ptn, h->ptn0, (size_t)h->n * sizeof(int));

    double t0 = now_ns();
    sparsenauty(&h->sg, h->lab, h->ptn, h->orbits, &options, &stats,
                getcanon ? &h->cg : NULL);
    double t1 = now_ns();

    if (out_grpsize1) *out_grpsize1 = stats.grpsize1;
    if (out_grpsize2) *out_grpsize2 = stats.grpsize2;
    if (out_nodes) *out_nodes = stats.numnodes;
    if (out_elapsed_ns) *out_elapsed_ns = t1 - t0;
    if (out_lab && getcanon) {
        memcpy(out_lab, h->lab, (size_t)h->n * sizeof(int));
    }
    return stats.errstatus;
}

int nauty_traces_run(void* ptr, int getcanon,
                     double* out_grpsize1, int* out_grpsize2,
                     int* out_lab, unsigned long* out_nodes,
                     double* out_elapsed_ns) {
    NautySparseHandle* h = (NautySparseHandle*)ptr;
    if (!h || h->directed) return -1;

    DEFAULTOPTIONS_TRACES(options);
    options.getcanon = getcanon ? TRUE : FALSE;
    options.defaultptn = FALSE;

    TracesStats stats;
    memcpy(h->lab, h->lab0, (size_t)h->n * sizeof(int));
    memcpy(h->ptn, h->ptn0, (size_t)h->n * sizeof(int));

    double t0 = now_ns();
    Traces(&h->sg, h->lab, h->ptn, h->orbits, &options, &stats,
           getcanon ? &h->cg : NULL);
    double t1 = now_ns();

    if (out_grpsize1) *out_grpsize1 = stats.grpsize1;
    if (out_grpsize2) *out_grpsize2 = stats.grpsize2;
    if (out_nodes) *out_nodes = stats.numnodes;
    if (out_elapsed_ns) *out_elapsed_ns = t1 - t0;
    if (out_lab && getcanon) {
        memcpy(out_lab, h->lab, (size_t)h->n * sizeof(int));
    }
    return stats.errstatus;
}
