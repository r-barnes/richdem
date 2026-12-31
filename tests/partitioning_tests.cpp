#include "doctest.h"

#include <richdem/partitioning/partitioning.hpp>
#include <numeric>
#include <random>
#include <set>

using namespace richdem;

namespace {
// The independent oracle enumerates cut sets and reconstructs connected
// components from the remaining undirected edges. Small test weights
// let all six scaled objectives fit in int64.
int64_t score(int objective, const std::vector<int64_t>& masses) {
    auto [lo, hi] = std::minmax_element(masses.begin(), masses.end());
    if (objective == 0) return *hi;
    if (objective == 1) return -*lo;
    if (objective == 3) return *hi - *lo;
    int64_t W = std::accumulate(masses.begin(), masses.end(), int64_t(0));
    int64_t q = masses.size(), result = 0;
    for (auto x : masses) {
        int64_t d = std::abs(q * x - W);
        if (objective == 2) result = std::max(result, d);
        else result += objective == 4 ? d : d * d;
    }
    return result;
}

std::vector<int64_t> components(
    const std::vector<PartitionEdge>& edges, const std::vector<int64_t>& weights,
    const std::vector<bool>& domain, unsigned cuts) {
    std::vector<size_t> parent(weights.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](size_t v) {
        while (parent[v] != v) v = parent[v];
        return v;
    };
    for (size_t i = 0; i < edges.size(); ++i) {
        auto [u, v] = edges[i];
        if (!(cuts & (1u << i)) && domain[u] && domain[v])
            parent[root(u)] = root(v);
    }
    std::map<size_t, int64_t> sums;
    for (size_t v = 0; v < weights.size(); ++v)
        if (domain[v]) sums[root(v)] += weights[v];
    std::vector<int64_t> result;
    for (auto [r, w] : sums) result.push_back(w);
    std::sort(result.begin(), result.end());
    return result;
}
}  // namespace

TEST_CASE("Partitioning: C++ forest against exhaustive oracle") {
    std::mt19937 rng(317);
    constexpr size_t n = 8;
    for (int trial = 0; trial < 60; ++trial) {
        std::vector<PartitionEdge> edges;
        for (PartitionIndex v = 1; v < n; ++v) {
            if (rng() % 5 == 0) continue;
            PartitionEdge edge{v, static_cast<PartitionIndex>(rng() % v)};
            if (rng() % 2) std::swap(edge[0], edge[1]);
            edges.push_back(edge);
        }
        std::shuffle(edges.begin(), edges.end(), rng);
        std::vector<int64_t> weights(n);
        std::vector<bool> domain(n);
        std::vector<PartitionIndex> excluded, allowed;
        for (PartitionIndex v = 0; v < n; ++v) {
            weights[v] = rng() % 12;
            domain[v] = rng() % 5 != 0;
            if (!domain[v]) excluded.push_back(v);
        }
        if (excluded.size() == n) continue;
        unsigned allowed_bits = 0;
        for (PartitionIndex i = 0; i < edges.size(); ++i)
            if (rng() % 4 != 0) {
                allowed.push_back(i);
                auto [u, v] = edges[i];
                if (domain[u] && domain[v]) allowed_bits |= 1u << i;
            }
        const size_t roots = components(edges, weights, domain, 0).size();
        for (size_t q = roots; q <= roots + std::popcount(allowed_bits); ++q) {
            std::array<int64_t, 6> optimum;
            optimum.fill(INT64_MAX);
            for (unsigned cuts = 0; cuts < (1u << edges.size()); ++cuts) {
                if ((cuts & ~allowed_bits) || static_cast<size_t>(std::popcount(cuts)) != q - roots) continue;
                auto masses = components(edges, weights, domain, cuts);
                for (int o = 0; o < 6; ++o)
                    optimum[o] = std::min(optimum[o], score(o, masses));
            }
            for (int o = 0; o < 6; ++o) {
                auto result = partition_forest(
                    n, edges, static_cast<PartitionIndex>(q), static_cast<PartitionObjective>(o),
                    std::span<const int64_t>(weights),
                    PartitionMask(std::span<const PartitionIndex>(excluded), true),
                    PartitionMask(std::span<const PartitionIndex>(allowed)));
                CHECK(result.labels.empty());
                REQUIRE(result.cut_edges.size() == q - roots);
                unsigned bits = 0;
                for (auto [u, v] : result.cut_edges) {
                    auto it = std::find_if(edges.begin(), edges.end(), [&](auto edge) {
                        return edge == PartitionEdge{u, v} || edge == PartitionEdge{v, u};
                    });
                    REQUIRE(it != edges.end());
                    bits |= 1u << (it - edges.begin());
                }
                CHECK((bits & ~allowed_bits) == 0);
                auto expected = components(edges, weights, domain, bits);
                std::vector<int64_t> actual;
                for (auto w : result.partition_weights)
                    actual.push_back(static_cast<int64_t>(w << result.weight_exponent));
                std::sort(actual.begin(), actual.end());
                CHECK(actual == expected);
                CHECK(score(o, actual) == optimum[o]);
            }
        }
    }
}

TEST_CASE("Partitioning: C++ analytical trees and validation") {
    constexpr PartitionIndex n = 2000;
    std::vector<PartitionEdge> star;
    for (PartitionIndex v = 1; v < n; ++v) star.push_back({0, v});
    for (int o = 0; o < 6; ++o) {
        auto cuts = partition_tree(n, star, 5, static_cast<PartitionObjective>(o));
        CHECK(cuts.labels.empty());
        auto result = partition_tree(n, star, 5, static_cast<PartitionObjective>(o), {}, {}, {}, true);
        CHECK(cuts.cut_edges == result.cut_edges);
        CHECK(result.labels.size() == n);
        CHECK(result.cut_edges.size() == 4);
        std::sort(result.partition_weights.begin(), result.partition_weights.end());
        CHECK(result.partition_weights == std::vector<PartitionWeight>{1, 1, 1, 1, n - 4});
    }
    auto objective = PartitionObjective::min_max;
    std::vector<PartitionEdge> cycle{{0, 1}, {1, 2}, {2, 0}};
    CHECK_THROWS_AS(partition_forest(4, cycle, 2, objective), std::invalid_argument);
    std::vector<PartitionEdge> repeated{{0, 1}, {1, 0}};
    CHECK_THROWS_AS(partition_forest(3, repeated, 2, objective), std::invalid_argument);
    std::vector<PartitionEdge> path{{0, 1}, {1, 2}, {2, 3}};
    std::vector<PartitionIndex> exclude{1};
    CHECK_THROWS_AS(partition_tree(4, path, 2, objective, {},
        PartitionMask(std::span<const PartitionIndex>(exclude), true)), std::invalid_argument);
    std::vector<double> weights{0.5, 1.25, 1.25, 0.5};
    auto result = partition_tree(4, path, 2, objective, std::span<const double>(weights));
    CHECK(result.weight_exponent == -2);
    CHECK(result.partition_weights == std::vector<PartitionWeight>{7, 7});
}

TEST_CASE("Partitioning: C++ D8 cut-only results") {
    const std::vector<uint8_t> directions{5, 5, 5, 0, 255, 5, 0};
    const std::vector<PartitionWeight> weights{1, 1, 1, 1, 0, 1, 1};
    for (int o = 0; o < 6; ++o) {
        auto objective = static_cast<PartitionObjective>(o);
        auto full = partition_from_d8(directions, 1, 7, 3, objective,
                                      std::span<const PartitionWeight>(weights), 255, {}, {}, true);
        auto cuts = partition_from_d8(directions, 1, 7, 3, objective,
                                      std::span<const PartitionWeight>(weights), 255);
        CHECK(full.labels.size() == directions.size());
        CHECK(full.labels[4] == -1);
        CHECK(cuts.labels.empty());
        CHECK(cuts.cut_edges == full.cut_edges);
        CHECK(cuts.partition_weights == std::vector<PartitionWeight>{2, 2, 2});
    }
}
