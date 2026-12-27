/*
 * C++ wrapper for sassy preprocessor paired with Traces, sparsenauty, or bliss 0.77.
 * Undirected automorphism group computation.
 */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "bliss/graph.hh"

#include "nauty.h"
#include "nausparse.h"
#include "traces.h"

#include "preprocessor.h"
#include "tools/bliss_converter.h"
#include "tools/nauty_converter.h"
#include "tools/traces_converter.h"

struct SassyHandle {
    int n = 0;
    std::vector<int> colors;
    std::vector<int> deg;
    std::vector<std::pair<int, int>> edges;
};

static void build_sassy_graph(const SassyHandle* h, sassy::static_graph& g) {
    g.initialize_graph(static_cast<unsigned int>(h->n),
                       static_cast<unsigned int>(h->edges.size()));
    for (int i = 0; i < h->n; ++i) {
        g.add_vertex(h->colors[static_cast<size_t>(i)],
                     h->deg[static_cast<size_t>(i)]);
    }
    for (const auto& ed : h->edges) {
        g.add_edge(static_cast<unsigned int>(ed.first),
                   static_cast<unsigned int>(ed.second));
    }
}

static void noop_hook_fn(int, const int*, int, const int*) {}

extern "C" {

void* sassy_make_undir(int n, int m, const int* u, const int* v, const int* colors) {
    auto* h = new SassyHandle();
    h->n = n;
    h->colors.assign(colors, colors + n);

    h->edges.reserve(static_cast<size_t>(m));
    for (int e = 0; e < m; ++e) {
        int a = u[e];
        int b = v[e];
        if (a == b || a < 0 || b < 0 || a >= n || b >= n) continue;
        if (a > b) std::swap(a, b);
        h->edges.emplace_back(a, b);
    }
    std::sort(h->edges.begin(), h->edges.end());
    h->edges.erase(std::unique(h->edges.begin(), h->edges.end()), h->edges.end());

    h->deg.assign(static_cast<size_t>(n), 0);
    for (const auto& ed : h->edges) {
        h->deg[static_cast<size_t>(ed.first)]++;
        h->deg[static_cast<size_t>(ed.second)]++;
    }
    return h;
}

void sassy_free_undir(void* ptr) {
    delete static_cast<SassyHandle*>(ptr);
}

void sassy_traces_aut(void* ptr, double* out_log10, int* out_reduced_n,
                      double* out_elapsed_ns) {
    auto* h = static_cast<SassyHandle*>(ptr);
    sassy::static_graph g;
    build_sassy_graph(h, g);
    sassy::sassy_hook hook(noop_hook_fn);

    auto t0 = std::chrono::steady_clock::now();
    sassy::preprocessor p;
    p.reduce(&g, &hook);
    p.save_my_hook(&hook);
    p.traces_save_my_preprocessor();

    int red_n = g.get_sgraph()->v_size;
    double lg = std::log10(static_cast<double>(p.base)) + static_cast<double>(p.exp);

    if (red_n > 0) {
        sparsegraph sg;
        DYNALLSTAT(int, lab, lab_sz);
        DYNALLSTAT(int, ptn, ptn_sz);
        DYNALLSTAT(int, orbits, orbits_sz);

        convert_sassy_to_traces(&g, &sg, &lab, &lab_sz, &ptn, &ptn_sz);
        DYNALLOC1(int, orbits, orbits_sz, sg.nv, "sassy_traces_orbits");

        DEFAULTOPTIONS_TRACES(options);
        options.getcanon = FALSE;
        options.defaultptn = FALSE;
        options.userautomproc = sassy::preprocessor::traces_hook;

        TracesStats stats;
        Traces(&sg, lab, ptn, orbits, &options, &stats, NULL);
        lg += std::log10(stats.grpsize1) + static_cast<double>(stats.grpsize2);

        DYNFREE(orbits, orbits_sz);
        DYNFREE(lab, lab_sz);
        DYNFREE(ptn, ptn_sz);
        SG_FREE(sg);
    }
    auto t1 = std::chrono::steady_clock::now();

    if (out_log10) *out_log10 = lg;
    if (out_reduced_n) *out_reduced_n = red_n;
    if (out_elapsed_ns) {
        *out_elapsed_ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    }
}

void sassy_nauty_aut(void* ptr, double* out_log10, int* out_reduced_n,
                     double* out_elapsed_ns) {
    auto* h = static_cast<SassyHandle*>(ptr);
    sassy::static_graph g;
    build_sassy_graph(h, g);
    sassy::sassy_hook hook(noop_hook_fn);

    auto t0 = std::chrono::steady_clock::now();
    sassy::preprocessor p;
    p.reduce(&g, &hook);
    p.save_my_hook(&hook);
    p.nauty_save_my_preprocessor();

    int red_n = g.get_sgraph()->v_size;
    double lg = std::log10(static_cast<double>(p.base)) + static_cast<double>(p.exp);

    if (red_n > 0) {
        sparsegraph sg;
        DYNALLSTAT(int, lab, lab_sz);
        DYNALLSTAT(int, ptn, ptn_sz);
        DYNALLSTAT(int, orbits, orbits_sz);

        convert_sassy_to_nauty(&g, &sg, &lab, &lab_sz, &ptn, &ptn_sz);
        DYNALLOC1(int, orbits, orbits_sz, sg.nv, "sassy_nauty_orbits");

        DEFAULTOPTIONS_SPARSEGRAPH(options);
        options.getcanon = FALSE;
        options.defaultptn = FALSE;
        options.schreier = TRUE;
        options.userautomproc = sassy::preprocessor::nauty_hook;

        statsblk stats;
        sparsenauty(&sg, lab, ptn, orbits, &options, &stats, NULL);
        lg += std::log10(stats.grpsize1) + static_cast<double>(stats.grpsize2);

        DYNFREE(orbits, orbits_sz);
        DYNFREE(lab, lab_sz);
        DYNFREE(ptn, ptn_sz);
        SG_FREE(sg);
    }
    auto t1 = std::chrono::steady_clock::now();

    if (out_log10) *out_log10 = lg;
    if (out_reduced_n) *out_reduced_n = red_n;
    if (out_elapsed_ns) {
        *out_elapsed_ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    }
}

void sassy_bliss_aut(void* ptr, double* out_log10, int* out_reduced_n,
                     double* out_elapsed_ns) {
    auto* h = static_cast<SassyHandle*>(ptr);
    sassy::static_graph g;
    build_sassy_graph(h, g);
    sassy::sassy_hook hook(noop_hook_fn);

    auto t0 = std::chrono::steady_clock::now();
    sassy::preprocessor p;
    p.reduce(&g, &hook);
    p.save_my_hook(&hook);

    int red_n = g.get_sgraph()->v_size;
    double lg = std::log10(static_cast<double>(p.base)) + static_cast<double>(p.exp);

    if (red_n > 0) {
        bliss::Graph bg;
        convert_sassy_to_bliss(&g, &bg);
        bliss::Stats stats;
        auto report = [&p, &hook](unsigned int n_red, const unsigned int* aut) {
            p.pre_hook_buffered(static_cast<int>(n_red),
                                reinterpret_cast<const int*>(aut), -1, nullptr, &hook);
        };
        bg.find_automorphisms(stats, report, nullptr);
        lg += static_cast<double>(std::log10(stats.get_group_size_approx()));
    }
    auto t1 = std::chrono::steady_clock::now();

    if (out_log10) *out_log10 = lg;
    if (out_reduced_n) *out_reduced_n = red_n;
    if (out_elapsed_ns) {
        *out_elapsed_ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    }
}

} // extern "C"
