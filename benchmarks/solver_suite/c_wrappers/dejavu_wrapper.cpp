/*
 * C++ wrapper for dejavu 2.1 (undirected automorphism group solver).
 */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "dejavu.h"

struct DejavuHandle {
    int n = 0;
    std::vector<int> colors;
    std::vector<int> deg;
    std::vector<std::pair<int, int>> edges;
};

static void build_dejavu_graph(const DejavuHandle* h, dejavu::static_graph& sg) {
    sg.initialize_graph(h->n, static_cast<int>(h->edges.size()));
    for (int i = 0; i < h->n; ++i) {
        sg.add_vertex(h->colors[static_cast<size_t>(i)],
                      h->deg[static_cast<size_t>(i)]);
    }
    for (const auto& ed : h->edges) {
        sg.add_edge(static_cast<unsigned int>(ed.first),
                    static_cast<unsigned int>(ed.second));
    }
}

extern "C" {

void* dejavu_make_undir(int n, int m, const int* u, const int* v, const int* colors) {
    auto* h = new DejavuHandle();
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

void dejavu_free_undir(void* ptr) {
    delete static_cast<DejavuHandle*>(ptr);
}

void dejavu_aut_undir(void* ptr, double* out_log10, double* out_elapsed_ns) {
    auto* h = static_cast<DejavuHandle*>(ptr);
    dejavu::static_graph sg;
    build_dejavu_graph(h, sg);

    auto t0 = std::chrono::steady_clock::now();
    dejavu::solver d;
    d.set_print(false);
    d.set_disallow_alteration(false);
    d.automorphisms(&sg, nullptr);
    auto t1 = std::chrono::steady_clock::now();

    auto sz = d.get_automorphism_group_size();
    if (out_log10) {
        *out_log10 = std::log10(static_cast<double>(sz.mantissa)) +
                     static_cast<double>(sz.exponent);
    }
    if (out_elapsed_ns) {
        *out_elapsed_ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    }
}

} // extern "C"
