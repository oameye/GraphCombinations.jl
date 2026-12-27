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
    dejavu::static_graph sg;
    int n = 0;
};

extern "C" {

void* dejavu_make_undir(int n, int m, const int* u, const int* v, const int* colors) {
    auto* h = new DejavuHandle();
    h->n = n;

    std::vector<std::pair<int, int>> edges;
    edges.reserve(static_cast<size_t>(m));
    for (int e = 0; e < m; ++e) {
        int a = u[e];
        int b = v[e];
        if (a == b || a < 0 || b < 0 || a >= n || b >= n) continue;
        if (a > b) std::swap(a, b);
        edges.emplace_back(a, b);
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());

    std::vector<int> deg(static_cast<size_t>(n), 0);
    for (const auto& ed : edges) {
        deg[static_cast<size_t>(ed.first)]++;
        deg[static_cast<size_t>(ed.second)]++;
    }

    h->sg.initialize_graph(n, static_cast<int>(edges.size()));
    for (int i = 0; i < n; ++i) {
        h->sg.add_vertex(colors[i], deg[static_cast<size_t>(i)]);
    }
    for (const auto& ed : edges) {
        h->sg.add_edge(static_cast<unsigned int>(ed.first),
                       static_cast<unsigned int>(ed.second));
    }
    return h;
}

void dejavu_free_undir(void* ptr) {
    delete static_cast<DejavuHandle*>(ptr);
}

void dejavu_aut_undir(void* ptr, double* out_log10, double* out_elapsed_ns) {
    auto* h = static_cast<DejavuHandle*>(ptr);
    auto t0 = std::chrono::steady_clock::now();
    dejavu::solver d;
    d.set_print(false);
    d.set_disallow_alteration(false);
    d.automorphisms(&h->sg, nullptr);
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
