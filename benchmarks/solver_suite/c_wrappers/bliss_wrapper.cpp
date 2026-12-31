/*
 * C++ wrapper for bliss 0.77 (canonical_form and find_automorphisms for Graph and Digraph).
 */

#include <chrono>
#include <cmath>
#include <cstdint>

#include "bliss/digraph.hh"
#include "bliss/graph.hh"

extern "C" {

void* bliss_make_undir(int n, int m, const int* u, const int* v, const int* colors) {
    auto* g = new bliss::Graph(static_cast<unsigned int>(n));
    for (int i = 0; i < n; ++i) {
        g->change_color(static_cast<unsigned int>(i), static_cast<unsigned int>(colors[i]));
    }
    for (int e = 0; e < m; ++e) {
        g->add_edge(static_cast<unsigned int>(u[e]), static_cast<unsigned int>(v[e]));
    }
    return g;
}

void bliss_free_undir(void* ptr) {
    delete static_cast<bliss::Graph*>(ptr);
}

void bliss_canon_undir(void* ptr, double* out_log10, uint64_t* out_nodes,
                       int* out_perm, double* out_elapsed_ns) {
    auto* g = static_cast<bliss::Graph*>(ptr);
    bliss::Stats stats;
    auto t0 = std::chrono::steady_clock::now();
    const unsigned int* cl = g->canonical_form(stats, nullptr, nullptr);
    // Like nauty and Traces, also build the canonical graph.
    auto* canonical = g->permute(cl);
    auto t1 = std::chrono::steady_clock::now();
    delete canonical;

    if (out_log10) {
        *out_log10 = static_cast<double>(std::log10(stats.get_group_size_approx()));
    }
    if (out_nodes) {
        *out_nodes = static_cast<uint64_t>(stats.get_nof_nodes());
    }
    if (out_perm && cl) {
        const unsigned int n = g->get_nof_vertices();
        for (unsigned int i = 0; i < n; ++i) {
            out_perm[i] = static_cast<int>(cl[i]);
        }
    }
    if (out_elapsed_ns) {
        *out_elapsed_ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    }
}

void bliss_aut_undir(void* ptr, double* out_log10, uint64_t* out_nodes,
                     double* out_elapsed_ns) {
    auto* g = static_cast<bliss::Graph*>(ptr);
    bliss::Stats stats;
    auto t0 = std::chrono::steady_clock::now();
    g->find_automorphisms(stats, nullptr, nullptr);
    auto t1 = std::chrono::steady_clock::now();

    if (out_log10) {
        *out_log10 = static_cast<double>(std::log10(stats.get_group_size_approx()));
    }
    if (out_nodes) {
        *out_nodes = static_cast<uint64_t>(stats.get_nof_nodes());
    }
    if (out_elapsed_ns) {
        *out_elapsed_ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    }
}

void* bliss_make_dir(int n, int m, const int* u, const int* v, const int* colors) {
    auto* g = new bliss::Digraph(static_cast<unsigned int>(n));
    for (int i = 0; i < n; ++i) {
        g->change_color(static_cast<unsigned int>(i), static_cast<unsigned int>(colors[i]));
    }
    for (int e = 0; e < m; ++e) {
        g->add_edge(static_cast<unsigned int>(u[e]), static_cast<unsigned int>(v[e]));
    }
    return g;
}

void bliss_free_dir(void* ptr) {
    delete static_cast<bliss::Digraph*>(ptr);
}

void bliss_canon_dir(void* ptr, double* out_log10, uint64_t* out_nodes,
                     int* out_perm, double* out_elapsed_ns) {
    auto* g = static_cast<bliss::Digraph*>(ptr);
    bliss::Stats stats;
    auto t0 = std::chrono::steady_clock::now();
    const unsigned int* cl = g->canonical_form(stats, nullptr, nullptr);
    // Like nauty and Traces, also build the canonical graph.
    auto* canonical = g->permute(cl);
    auto t1 = std::chrono::steady_clock::now();
    delete canonical;

    if (out_log10) {
        *out_log10 = static_cast<double>(std::log10(stats.get_group_size_approx()));
    }
    if (out_nodes) {
        *out_nodes = static_cast<uint64_t>(stats.get_nof_nodes());
    }
    if (out_perm && cl) {
        const unsigned int n = g->get_nof_vertices();
        for (unsigned int i = 0; i < n; ++i) {
            out_perm[i] = static_cast<int>(cl[i]);
        }
    }
    if (out_elapsed_ns) {
        *out_elapsed_ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    }
}

void bliss_aut_dir(void* ptr, double* out_log10, uint64_t* out_nodes,
                   double* out_elapsed_ns) {
    auto* g = static_cast<bliss::Digraph*>(ptr);
    bliss::Stats stats;
    auto t0 = std::chrono::steady_clock::now();
    g->find_automorphisms(stats, nullptr, nullptr);
    auto t1 = std::chrono::steady_clock::now();

    if (out_log10) {
        *out_log10 = static_cast<double>(std::log10(stats.get_group_size_approx()));
    }
    if (out_nodes) {
        *out_nodes = static_cast<uint64_t>(stats.get_nof_nodes());
    }
    if (out_elapsed_ns) {
        *out_elapsed_ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    }
}

} // extern "C"
