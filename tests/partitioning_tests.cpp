#include "doctest.h"

#include <richdem/partitioning/partitioning.hpp>
#include <numeric>
#include <random>
#include <set>

using namespace richdem;

namespace {
// Explicit signatures are an API contract, not inferred from the first function.
template<class T>
using GraphFunction = PartitionResult (*)(size_t, std::span<const PartitionEdge>,
    PartitionIndex, std::span<const T>, PartitionMask, PartitionMask, bool);
template<class T>
using RasterFunction = PartitionResult (*)(std::span<const uint8_t>, size_t, size_t,
    PartitionIndex, std::span<const T>, int, PartitionMask, PartitionMask, bool);

template<class T>
constexpr std::array<GraphFunction<T>, 6> tree_functions{{
    min_max_tree_partition<T>, max_min_tree_partition<T>,
    min_max_abs_dev_tree_partition<T>, min_range_tree_partition<T>,
    min_total_abs_dev_tree_partition<T>, min_sum_squared_dev_tree_partition<T>}};
template<class T>
constexpr std::array<GraphFunction<T>, 6> forest_functions{{
    min_max_forest_partition<T>, max_min_forest_partition<T>,
    min_max_abs_dev_forest_partition<T>, min_range_forest_partition<T>,
    min_total_abs_dev_forest_partition<T>, min_sum_squared_dev_forest_partition<T>}};
template<class T>
constexpr std::array<RasterFunction<T>, 6> raster_functions{{
    min_max_partition_from_d8<T>, max_min_partition_from_d8<T>,
    min_max_abs_dev_partition_from_d8<T>, min_range_partition_from_d8<T>,
    min_total_abs_dev_partition_from_d8<T>, min_sum_squared_dev_partition_from_d8<T>}};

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
    for (int trial = 0; trial < 140; ++trial) {
        // Include nontrivial additive cases with eight or more parts.
        const size_t n = trial < 120 ? 8 : 12;
        const bool tree = trial >= 60;
        std::vector<PartitionEdge> edges;
        for (PartitionIndex v = 1; v < n; ++v) {
            if (!tree && rng() % 5 == 0) continue;
            PartitionEdge edge{{v, static_cast<PartitionIndex>(rng() % v)}};
            if (rng() % 2) std::swap(edge[0], edge[1]);
            edges.push_back(edge);
        }
        std::shuffle(edges.begin(), edges.end(), rng);
        std::vector<int64_t> weights(n);
        std::vector<bool> domain(n);
        std::vector<PartitionIndex> excluded, allowed;
        for (PartitionIndex v = 0; v < n; ++v) {
            weights[v] = rng() % 12;
            domain[v] = tree || rng() % 5 != 0;
            if (!domain[v]) excluded.push_back(v);
        }
        if (excluded.size() == n) continue;
        unsigned allowed_bits = 0;
        for (PartitionIndex i = 0; i < edges.size(); ++i)
            if (tree || rng() % 4 != 0) {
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
                auto result = forest_functions<int64_t>[o](
                    n, edges, static_cast<PartitionIndex>(q),
                    std::span<const int64_t>(weights),
                    PartitionMask(std::span<const PartitionIndex>(excluded), true),
                    PartitionMask(std::span<const PartitionIndex>(allowed)), false);
                CHECK(result.labels.empty());
                REQUIRE(result.cut_edges.size() == q - roots);
                unsigned bits = 0;
                for (auto [u, v] : result.cut_edges) {
                    auto it = std::find_if(edges.begin(), edges.end(), [&](auto edge) {
                        return edge == PartitionEdge{{u, v}} || edge == PartitionEdge{{v, u}};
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
                const auto& value = result.objective_value;
                CHECK(value == result.lower_bound);
                CHECK(value == result.upper_bound);
                CHECK(value.whole_hi == 0);
                const int64_t denominator = o == 5 ? q * q : (o == 2 || o == 4 ? q : 1);
                const auto scaled = (value.whole_lo * value.denominator + value.remainder)
                                    << value.exponent;
                CHECK(scaled * denominator == uint64_t(std::abs(optimum[o])) * value.denominator);
            }
        }
    }
}

TEST_CASE("Partitioning: C++ analytical trees and validation") {
    constexpr PartitionIndex n = 2000;
    std::vector<PartitionEdge> star;
    for (PartitionIndex v = 1; v < n; ++v) star.push_back({{0, v}});
    for (int o = 0; o < 6; ++o) {
        auto cuts = tree_functions<PartitionWeight>[o](n, star, 5, {}, {}, {}, false);
        CHECK(cuts.labels.empty());
        auto result = tree_functions<PartitionWeight>[o](n, star, 5, {}, {}, {}, true);
        CHECK(cuts.cut_edges == result.cut_edges);
        CHECK(result.labels.size() == n);
        CHECK(result.cut_edges.size() == 4);
        std::sort(result.partition_weights.begin(), result.partition_weights.end());
        CHECK(result.partition_weights == std::vector<PartitionWeight>{1, 1, 1, 1, n - 4});
    }
    std::vector<PartitionEdge> cycle{{{0, 1}}, {{1, 2}}, {{2, 0}}};
    CHECK_THROWS_AS(min_max_forest_partition(4, cycle, 2), std::invalid_argument);
    std::vector<PartitionEdge> repeated{{{0, 1}}, {{1, 0}}};
    CHECK_THROWS_AS(min_max_forest_partition(3, repeated, 2), std::invalid_argument);
    std::vector<PartitionEdge> path{{{0, 1}}, {{1, 2}}, {{2, 3}}};
    std::vector<PartitionIndex> exclude{1};
    CHECK_THROWS_AS(min_max_tree_partition(4, path, 2, {},
        PartitionMask(std::span<const PartitionIndex>(exclude), true)), std::invalid_argument);
    std::vector<double> weights{0.5, 1.25, 1.25, 0.5};
    auto result = min_max_tree_partition(4, path, 2, std::span<const double>(weights));
    CHECK(result.weight_exponent == -2);
    CHECK(result.partition_weights == std::vector<PartitionWeight>{7, 7});
}

TEST_CASE("Partitioning: C++ D8 cut-only results") {
    const std::vector<uint8_t> directions{5, 5, 5, 0, 255, 5, 0};
    const std::vector<PartitionWeight> weights{1, 1, 1, 1, 0, 1, 1};
    for (int o = 0; o < 6; ++o) {
        auto full = raster_functions<PartitionWeight>[o](directions, 1, 7, 3,
                                      std::span<const PartitionWeight>(weights), 255, {}, {}, true);
        auto cuts = raster_functions<PartitionWeight>[o](directions, 1, 7, 3,
                                      std::span<const PartitionWeight>(weights), 255, {}, {}, false);
        CHECK(full.labels.size() == directions.size());
        CHECK(full.labels[4] == -1);
        CHECK(cuts.labels.empty());
        CHECK(cuts.cut_edges == full.cut_edges);
        CHECK(cuts.partition_weights == std::vector<PartitionWeight>{2, 2, 2});
        CHECK(cuts.divider_cells() == full.divider_cells());
    }
}

TEST_CASE("Partitioning: named defaults and exact large objective") {
    const std::vector<uint8_t> dirs{5, 0};
    const std::vector<PartitionEdge> edges{{{0, 1}}};
#define CHECK_DEFAULTS(name) \
    CHECK(name##_partition_from_d8(dirs, 1, 2, 2).labels.empty()); \
    CHECK(name##_tree_partition(2, edges, 2).labels.empty()); \
    CHECK(name##_forest_partition(2, edges, 2).labels.empty());
    CHECK_DEFAULTS(min_max)
    CHECK_DEFAULTS(max_min)
    CHECK_DEFAULTS(min_max_abs_dev)
    CHECK_DEFAULTS(min_range)
    CHECK_DEFAULTS(min_total_abs_dev)
    CHECK_DEFAULTS(min_sum_squared_dev)
#undef CHECK_DEFAULTS
    const std::vector<PartitionWeight> weights{UINT64_MAX, 0};
    const auto result = min_sum_squared_dev_tree_partition(
        2, edges, 2, std::span<const PartitionWeight>(weights));
    CHECK(result.objective_value == PartitionValue{UINT64_MAX / 2, 0, 1, 2, 0});
    CHECK(result.objective_value == result.lower_bound);
    CHECK(result.objective_value == result.upper_bound);
}

TEST_CASE("Partitioning: scaled totals on both sides of the uint32 boundary") {
    const std::vector<uint8_t> path{5, 5, 5, 5, 0};
    for (PartitionWeight total : {PartitionWeight(UINT32_MAX), PartitionWeight(UINT32_MAX) + 1}) {
        const std::vector<PartitionWeight> weights{1, 1, total - 4, 1, 1};
        auto w = std::span<const PartitionWeight>(weights);
        auto upper = min_max_partition_from_d8(path, 1, 5, 3, w);
        auto lower = max_min_partition_from_d8(path, 1, 5, 3, w);
        auto range = min_range_partition_from_d8(path, 1, 5, 2, w);
        CHECK(upper.objective_value.whole_lo == total - 4);
        CHECK(lower.objective_value.whole_lo == 2);
        CHECK(range.objective_value.whole_lo == total - 4);
    }
}

TEST_CASE("Partitioning: L1 envelope drops states that can only tie") {
    using namespace partition_detail;
    std::vector<uint8_t> dirs(12, 5);
    Topology topology(dirs, 1, 12, -1, {}, {});
    Weights weights(topology, std::span<const Weight>{});
    Solver solver(topology, weights, 3, PartitionObjective::min_total_abs_dev);
    Candidate incumbent{{}, {0, 4, 8}};
    Balance balance(solver, incumbent, incumbent);
    Additive dp(balance, incumbent, false);
    // Of seven processed units, either six or five are closed. The
    // smaller open mass can save at most 3, exactly its extra closed cost.
    Additive::Candidates states;
    states[{1, 1}] = {dp.cost(6), 0};
    states[{1, 2}] = {dp.cost(5), 0};
    auto hull = dp.envelope(states, 5);
    REQUIRE(hull.size() == 1);
    CHECK(hull.begin()->first.second == 2);
    // A strict advantage for the smaller mass must still be retained.
    states[{1, 1}].cost = Wide(5);
    CHECK(dp.envelope(states, 5).size() == 2);
}

TEST_CASE("Partitioning: native raster cancellation propagates") {
    using namespace partition_detail;
    std::vector<uint8_t> dirs(100000, 5);
    struct Interrupted {};
    auto solve = [&] {
        return partition_from_d8(dirs, 1, dirs.size(), 2, PartitionObjective::min_max,
                                 std::span<const Weight>{}, -1, {}, {}, false,
                                 [] { throw Interrupted{}; });
    };
    CHECK_THROWS_AS(solve(), Interrupted);
    CHECK(min_max_partition_from_d8(dirs, 1, dirs.size(), 2).objective_value.whole_lo == 50000);
}

TEST_CASE("Partitioning: D8 streaming uses the live subtree count") {
    using namespace partition_detail;
    std::vector<uint8_t> path(1000, 5);
    Topology g(path, 1, path.size(), -1, {}, {});
    Weights unit(g, std::span<const Weight>{});
    CHECK(Solver(g, unit, 10, PartitionObjective::min_max).residual.size() == 1);
    CHECK(Solver(g, unit, 2, PartitionObjective::min_range).residual.size() == 1);
    CHECK_FALSE(Solver(g, unit, 2, PartitionObjective::max_min).streaming);
    CHECK_FALSE(Solver(g, unit, 3, PartitionObjective::min_range).streaming);
}

TEST_CASE("Partitioning: streaming D8 cuts match indexed optima in all directions") {
    // All eight neighbors drain to the center. An explicit all-true
    // divider mask forces the indexed implementation on the same tree.
    const std::array<uint8_t, 9> dirs{{6, 7, 8, 5, 0, 1, 4, 3, 2}};
    const std::array<bool, 9> all{{true, true, true, true, true, true, true, true, true}};
    std::mt19937 rng(512);
    for (int trial = 0; trial < 50; ++trial) {
        std::array<PartitionWeight, 9> weights;
        for (auto& w : weights) w = trial % 2 ? rng() : rng() % 8;
        for (PartitionIndex q = 2; q <= 8; ++q) {
            auto a = min_max_partition_from_d8<PartitionWeight>(
                dirs, 3, 3, q, weights, -1, {}, {}, true);
            auto b = min_max_partition_from_d8<PartitionWeight>(
                dirs, 3, 3, q, weights, -1, {}, PartitionMask(all));
            CHECK(a.objective_value == b.objective_value);
            REQUIRE(a.cut_edges.size() == q - 1);
            for (auto [v, p] : a.cut_edges) {
                CHECK(p == 4);
                CHECK(a.labels[v] != a.labels[p]);
            }
            std::vector<PartitionWeight> masses(q);
            for (size_t v = 0; v < weights.size(); ++v)
                masses.at(a.labels[v] - 1) += weights[v] >> a.weight_exponent;
            CHECK(masses == a.partition_weights);
        }
    }
}

TEST_CASE("Partitioning: borrowed directions and off-grid outlets") {
    using namespace partition_detail;
    const std::array<uint8_t, 4> path{{5, 5, 5, 0}};
    Topology raw(path, 1, 4, -1, {}, {}, nullptr, true);
    CHECK(raw.flow.empty());
    CHECK(raw.downstream(2) == 3);
    CHECK(raw.downstream(3) == root);

    // An off-grid link requires normalization. Subsequent directions
    // must still be validated, including the internal missing-data code.
    const std::array<uint8_t, 4> split{{1, 1, 5, 0}};
    auto result = min_max_partition_from_d8(split, 1, 4, 3);
    CHECK(result.objective_value.whole_lo == 2);
    CHECK(split[0] == 1);
    const std::array<uint8_t, 3> invalid{{1, 255, 0}};
    CHECK_THROWS_AS(min_max_partition_from_d8(invalid, 1, 3, 2), std::invalid_argument);
}

TEST_CASE("Partitioning: three-part absolute deviation reaches its lower bound") {
    using namespace partition_detail;
    // With three signed deviations summing to zero, one sign occurs at
    // most once. The positive sum equals the largest absolute deviation.
    const std::array<uint8_t, 5> path{{5, 5, 5, 5, 0}};
    const std::array<Weight, 5> weights{{1, 7, 3, 1, 2}};
    auto result = min_total_abs_dev_partition_from_d8<Weight>(path, 1, 5, 3, weights);
    // Parts 8, 3 and 3 have absolute deviations summing to 20/3.
    CHECK(result.objective_value.whole_lo == 6);
    CHECK(result.objective_value.remainder == 2);
    CHECK(result.objective_value.denominator == 3);
}

TEST_CASE("Partitioning: uniform chains balance counts and respect dividers") {
    const std::array<uint8_t, 10> dirs{{5,5,5,5,5,5,5,5,5,0}};
    const std::array<double, 10> weights{{1.5,1.5,1.5,1.5,1.5,1.5,1.5,1.5,1.5,1.5}};
    const std::array<PartitionIndex, 2> allowed{{1, 7}};
    for (int code = 2; code < 6; ++code) {
        auto solve = raster_functions<double>[code];
        auto a = solve(dirs, 1, dirs.size(), 3, weights, -1, {}, {}, true);
        CHECK(a.weight_exponent == -1);
        CHECK(a.partition_weights == std::vector<PartitionWeight>{12, 9, 9});
        CHECK(a.labels == std::vector<int32_t>{3,3,3,2,2,2,1,1,1,1});
        auto b = solve(dirs, 1, dirs.size(), 3, weights, -1, {}, PartitionMask(allowed), true);
        CHECK(b.divider_cells() == std::vector<PartitionIndex>{1, 7});
        CHECK(b.partition_weights == std::vector<PartitionWeight>{9, 18, 3});
    }
}

TEST_CASE("Partitioning: one split or one merge with forced groups") {
    // The two trees have equal total mass. Eligible dividers leave
    // six groups of masses 1, 7, 4 and 3, 3, 6.
    const std::array<uint8_t, 8> dirs{{5,5,5,0,5,5,5,0}};
    const std::array<PartitionWeight, 8> weights{{1,2,5,4,3,3,1,5}};
    const std::array<PartitionIndex, 4> allowed{{1, 3, 5, 6}};
    for (int code = 2; code < 6; ++code) {
        for (PartitionIndex q : {3u, 5u}) {
            auto result = raster_functions<PartitionWeight>[code](
                dirs, 1, dirs.size(), q, weights, -1, {}, PartitionMask(allowed), true);
            std::vector<PartitionWeight> actual(q);
            for (size_t i = 0; i < dirs.size(); ++i)
                actual.at(result.labels[i] - 1) += weights[i];
            CHECK(actual == result.partition_weights);
            REQUIRE(result.cut_edges.size() == q - 2);
            for (auto [v, p] : result.cut_edges) {
                CHECK(std::binary_search(allowed.begin(), allowed.end(), p));
                CHECK(result.labels[v] != result.labels[p]);
            }
            std::vector<int64_t> masses(actual.begin(), actual.end());
            // A split can halve the second tree. The four possible
            // merges replace pairs (1,7), (7,4), (3,3) or (3,6).
            if (q == 3) CHECK(score(code, masses) == score(code, {12, 6, 6}));
            else {
                CHECK(score(code, masses) == std::min({
                    score(code, {8, 4, 3, 3, 6}), score(code, {1, 11, 3, 3, 6}),
                    score(code, {1, 7, 4, 6, 6}), score(code, {1, 7, 4, 3, 9})}));
            }
        }
    }
}

TEST_CASE("Partitioning: interacting merges on a weighted star") {
    std::vector<PartitionEdge> edges;
    std::vector<int64_t> weights{1};
    for (PartitionIndex v = 1; v < 32; ++v) {
        edges.push_back({{v, 0}});
        weights.push_back(v + 1);
    }
    // All eight merges share the center. Swapping an attached leaf
    // for a lighter one can only decrease either convex penalty.
    std::vector<int64_t> expected{45};
    for (int i = 10; i <= 32; ++i) expected.push_back(i);
    for (int code : {4, 5}) {
        auto result = tree_functions<int64_t>[code](32, edges, 24, weights, {}, {}, false);
        std::vector<int64_t> actual(result.partition_weights.begin(), result.partition_weights.end());
        CHECK(score(code, actual) == score(code, expected));
    }
}

TEST_CASE("Partitioning: a component price can certify intermediate tied counts") {
    using namespace partition_detail;
    // At q=8 and W=12 each disjoint pair costs 4 in positive scaled
    // deviation, or 2 in extra sum of squares. At that component price
    // any mixture of pairs and singletons is optimal.
    std::vector<uint8_t> dirs(12, 5);
    dirs.back() = 0;
    Topology g(dirs, 1, dirs.size(), -1, {}, {});
    Weights w(g, std::span<const Weight>{});
    for (bool square : {false, true}) {
        Solver s(g, w, 8, square ? PartitionObjective::min_sum_squared_dev
                                : PartitionObjective::min_total_abs_dev);
        s.outlets.push_back(11);
        auto result = ComponentPrice(s, square).solve();
        REQUIRE(result.cuts.size() == 7);
        std::sort(result.masses.begin(), result.masses.end());
        CHECK(result.masses == std::vector<Weight>{1,1,1,1,2,2,2,2});
    }
}

TEST_CASE("Partitioning: scale the full integral sum before testing overflow") {
    using namespace partition_detail;
    const std::array<uint8_t, 3> dirs{{5, 5, 0}};
    Topology g(dirs, 1, 3, -1, {}, {});
    const Weight high = Weight(1) << 63;
    const std::array<Weight, 3> powers{{high, high, high}};
    Weights w(g, std::span<const Weight>(powers));
    CHECK(w.exponent == 63);
    CHECK(w.total == 3);
    CHECK(w.largest == 1);
    const std::array<Weight, 3> carry{{high, high, 2}};
    Weights shifted(g, std::span<const Weight>(carry));
    CHECK(shifted.exponent == 1);
    CHECK(shifted.total == high + 1);
    CHECK(shifted.largest == high / 2);
    const std::array<Weight, 3> overflow{{high, high, 1}};
    CHECK_THROWS_AS(Weights(g, std::span<const Weight>(overflow)), std::overflow_error);
}

TEST_CASE("Partitioning: interior D8 root retains original flat IDs") {
    const std::array<uint8_t, 6> dirs{{5, 5, 0, 4, 3, 0}};
    // Cells 0, 3 and 4 drain into 1. Cell 2 is downstream.
    auto result = min_max_partition_from_d8(
        dirs, 2, 3, 1, {}, -1, {}, {}, true, 1);
    CHECK(result.labels == std::vector<int32_t>{1, 1, -1, 1, 1, -1});
    CHECK(result.partition_weights == std::vector<PartitionWeight>{4});
    CHECK_THROWS_AS(min_max_partition_from_d8(
        dirs, 2, 3, 1, {}, -1, {}, {}, false, UINT32_MAX), std::invalid_argument);
}
