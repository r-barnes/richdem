#pragma once

// Exact connected partitioning of trees, forests and D8 rasters.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>
#include <compare>
#include <map>
#include <optional>
#include <tuple>
#include <array>
#include <span>
#include <unordered_set>
#include <utility>

namespace richdem {

using PartitionIndex = uint32_t;
using PartitionWeight = uint64_t;
using PartitionEdge = std::array<PartitionIndex, 2>;

// A borrowed dense or sorted sparse mask. Default construction is
// unrestricted; an explicitly empty inclusion mask selects nothing.
class PartitionMask {
    std::span<const bool> dense_;
    std::span<const uint8_t> bytes_;
    std::span<const PartitionIndex> sparse_;
    enum class Kind { all, dense, bytes, sparse } kind_ = Kind::all;
    bool exclude_ = false;
public:
    PartitionMask() = default;
    explicit PartitionMask(std::span<const bool> mask, bool exclude = false)
        : dense_(mask), kind_(Kind::dense), exclude_(exclude) {}
    // NumPy bool views can store any nonzero byte for true. Reading
    // those bytes through a C++ bool pointer is not valid.
    explicit PartitionMask(std::span<const uint8_t> mask, bool exclude = false)
        : bytes_(mask), kind_(Kind::bytes), exclude_(exclude) {}
    explicit PartitionMask(std::span<const PartitionIndex> mask, bool exclude = false)
        : sparse_(mask), kind_(Kind::sparse), exclude_(exclude) {}

    void validate(size_t size) const {
        if ((kind_ == Kind::dense && dense_.size() != size) ||
            (kind_ == Kind::bytes && bytes_.size() != size))
            throw std::invalid_argument("dense mask size mismatch");
        if (kind_ == Kind::sparse && (!std::is_sorted(sparse_.begin(), sparse_.end())
            || (!sparse_.empty() && sparse_.back() >= size)))
            throw std::invalid_argument("sparse mask must be sorted and in bounds");
    }
    bool unrestricted() const { return kind_ == Kind::all; }
    bool selected(PartitionIndex v) const {
        if (kind_ == Kind::all) return true;
        if (kind_ == Kind::dense) return dense_[v] != exclude_;
        if (kind_ == Kind::bytes) return (bytes_[v] != 0) != exclude_;
        return std::binary_search(sparse_.begin(), sparse_.end(), v) != exclude_;
    }
};

// Exact nonnegative scalar: (whole_hi * 2^64 + whole_lo +
// remainder / denominator) * 2^exponent.
struct PartitionValue {
    uint64_t whole_hi = 0, whole_lo = 0;
    uint32_t remainder = 0, denominator = 1;
    int exponent = 0;
    bool operator==(const PartitionValue&) const = default;
};

struct PartitionResult {
    std::vector<PartitionEdge> cut_edges;
    // In label order. Actual weights equal these integers times
    // 2^weight_exponent; this representation is exact for binary floats.
    std::vector<PartitionWeight> partition_weights;
    int weight_exponent = 0;
    std::vector<int32_t> labels;  // empty if not requested; excluded = -1
    PartitionValue objective_value, lower_bound, upper_bound;

    // For D8 results these are the unique downstream cut endpoints.
    std::vector<PartitionIndex> divider_cells() const {
        std::vector<PartitionIndex> cells;
        cells.reserve(cut_edges.size());
        for (auto edge : cut_edges) cells.push_back(edge[1]);
        std::sort(cells.begin(), cells.end());
        cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        return cells;
    }
};

namespace partition_detail {
enum class PartitionObjective {
    min_max, max_min, min_max_abs_dev, min_range,
    min_total_abs_dev, min_sum_squared_dev
};
using Index = PartitionIndex;
using Weight = PartitionWeight;
using Mask = PartitionMask;
constexpr Index root = UINT32_MAX, absent = root - 1;
constexpr int dr[] = {0, 0, -1, -1, -1, 0, 1, 1, 1};
constexpr int dc[] = {0, -1, -1, 0, 1, 1, 1, 0, -1};

struct Topology {
    const Index rows, cols, n;
    const uint8_t* dirs;
    const Mask dividers;
    // Per-call cancellation hook. Native callers have no Python dependency.
    void (*const check_interrupt)() = nullptr;
    mutable unsigned ticks = 0;
    void poll() const {
        if (check_interrupt && (++ticks & 0xffffu) == 0) check_interrupt();
    }

    std::vector<Index> parent, order;
    // Bit d-1 denotes an upstream neighbor in direction d. Use the input
    // directions directly when no mask or outlet needs normalization.
    std::vector<uint8_t> flow, incoming;
    Index selected_root = root;
    uint8_t direction(Index v) const {
        if (v == selected_root) return 0;
        return flow.empty() ? dirs[v] : flow[v];
    }
    std::array<int64_t, 9> offset{};

    Index downstream(Index v) const {
        if (!dirs) return parent[v];
        const auto d = direction(v);
        return d ? Index(v + offset[d]) : root;
    }
    // Explicit forests only: compressed adjacency and original edge IDs.
    std::vector<Index> offsets, parent_edge, adjacent;

    static Index checked_size(size_t size) {
        if (!size || size > INT32_MAX)
            throw std::invalid_argument("expected 1..INT32_MAX vertices");
        return static_cast<Index>(size);
    }

    Topology(std::span<const uint8_t> directions, size_t height, size_t width,
             int nodata, const Mask& mask, const Mask& divider_mask,
             void (*interrupt)() = nullptr, bool borrow = false,
             std::optional<Index> root_cell = std::nullopt)
        : rows(checked_size(height)), cols(checked_size(width)),
          n(checked_size(directions.size())), dirs(directions.data()),
          dividers(divider_mask), check_interrupt(interrupt), incoming(n) {
        if (size_t(rows) * cols != n)
            throw std::invalid_argument("directions shape mismatch");
        mask.validate(n);
        dividers.validate(n);
        for (int d = 1; d <= 8; ++d)
            offset[d] = int64_t(dr[d]) * cols + dc[d];
        // Each cell has one receiver. On ascent skip children already
        // visited, retaining the incoming bitmaps for solver probes.
        auto traverse = [&](Index outlet, auto discover) {
            Index v = outlet;
            unsigned remaining = discover(v);
            while (true) {
                if (remaining) {
                    poll();
                    v = Index(v + offset[1 + std::countr_zero(remaining)]);
                    remaining = discover(v);
                    continue;
                }
                poll();
                order.push_back(v);
                if (v == outlet) break;
                int next = (direction(v) + 3) % 8 + 1;
                v = downstream(v);
                remaining = incoming[v] & (~0u << next);
            }
        };
        if (root_cell) {
            Index r = *root_cell;
            if (r >= n || !mask.selected(r) || dirs[r] == nodata)
                throw std::invalid_argument("root must be a valid selected cell");
            if (dirs[r] > 8) throw std::invalid_argument("invalid D8 direction at root");
            selected_root = r;
            // Discover only upstream neighbors. Since each has one
            // receiver, a repeated vertex can only be the starting cell.
            traverse(r, [&](Index v) {
                unsigned bits = 0;
                for (int d = 1; d <= 8; ++d) {
                    Index c = neighbor(v, d);
                    if (c == root || dirs[c] != (d + 3) % 8 + 1 ||
                        dirs[c] == nodata || !mask.selected(c)) continue;
                    if (c == r) throw std::invalid_argument("D8 flow cycle at root");
                    bits |= 1u << (d - 1);
                }
                incoming[v] = static_cast<uint8_t>(bits);
                return bits;
            });
            return;
        }
        size_t valid = n;
        if (!borrow || !mask.unrestricted() || nodata >= 0) {
            flow.assign(n, 255);
            valid = 0;
            for (Index v = 0; v < n; ++v) {
                poll();
                if (!mask.selected(v) || dirs[v] == nodata) continue;
                if (dirs[v] > 8) throw std::invalid_argument("invalid D8 direction");
                flow[v] = dirs[v];
                ++valid;
            }
        }
        // An off-grid direction can require a normalized copy midway
        // through the scan. Continue validating the original input then.
        const bool raw = flow.empty();
        for (Index v = 0; v < n; ++v) {
            poll();
            const int d = raw ? dirs[v] : flow[v];
            if (!d || (!raw && d == 255)) continue;
            if (d > 8) throw std::invalid_argument("invalid D8 direction");
            Index u = neighbor(v, d);
            if (u == root || (!raw && flow[u] == 255)) {
                if (flow.empty()) flow.assign(directions.begin(), directions.end());
                flow[v] = 0;
            } else incoming[u] |= 1u << ((d + 3) % 8);
        }
        order.reserve(valid);
        for (Index outlet = 0; outlet < n; ++outlet) {
            poll();
            if (direction(outlet) != 0) continue;
            traverse(outlet, [&](Index v) { return incoming[v]; });
        }
        // In a single-receiver graph every cyclic component lacks an
        // outlet, so a complete traversal is equivalent to acyclicity.
        if (order.size() != valid) throw std::invalid_argument("D8 flow cycle");
        if (order.empty()) throw std::invalid_argument("empty partition domain");
    }

    Topology(size_t size, std::span<const PartitionEdge> edges,
             const Mask& mask, const Mask& divider_mask, bool tree)
        : rows(1), cols(checked_size(size)), n(cols), dirs(nullptr),
          dividers(divider_mask), parent(n, absent), offsets(size + 1),
          parent_edge(n, root) {
        if (edges.size() >= n)
            throw std::invalid_argument("input is not a forest");
        mask.validate(n);
        dividers.validate(edges.size());
        for (auto [u, v] : edges) {
            if (u >= n || v >= n || u == v)
                throw std::invalid_argument("invalid tree edge");
            ++offsets[u];
            ++offsets[v];
        }
        // Fill backwards from row ends, leaving row starts in offsets.
        // This preserves input order without a separate cursor array.
        for (Index v = 1; v <= n; ++v) offsets[v] += offsets[v - 1];
        adjacent.resize(2 * edges.size());
        for (size_t i = edges.size(); i > 0; --i) {
            Index edge = static_cast<Index>(i - 1);
            auto [u, v] = edges[edge];
            adjacent[--offsets[u]] = edge;
            adjacent[--offsets[v]] = edge;
        }
        std::vector<Index> stack;
        const bool full = mask.unrestricted();
        if (full) order.reserve(n);
        Index roots = 0;
        for (Index v = 0; v < n; ++v) {
            if (parent[v] != absent) continue;
            ++roots;
            parent[v] = root;
            stack.push_back(v);
            while (!stack.empty()) {
                Index u = stack.back();
                stack.pop_back();
                if (full) order.push_back(u);
                for (Index i = offsets[u]; i < offsets[u + 1]; ++i) {
                    // Each row is visited once. Replace the edge ID
                    // with its other endpoint for subsequent traversals.
                    Index edge = adjacent[i];
                    auto [a, b] = edges[edge];
                    Index c = a == u ? b : a;
                    adjacent[i] = c;
                    if (edge == parent_edge[u]) continue;
                    if (parent[c] != absent)
                        throw std::invalid_argument("input is not a forest");
                    parent[c] = u;
                    parent_edge[c] = edge;
                    stack.push_back(c);
                }
            }
        }
        if (tree && roots != 1)
            throw std::invalid_argument("input is not a tree");
        if (full) {
            std::reverse(order.begin(), order.end());
            return;
        }
        roots = 0;
        for (Index v = 0; v < n; ++v) {
            if (!mask.selected(v)) parent[v] = absent;
            else if (parent[v] == root || !mask.selected(parent[v])) {
                parent[v] = root;
                ++roots;
            }
        }
        if (!roots || (tree && roots != 1))
            throw std::invalid_argument("empty or disconnected selected tree domain");
        // Root each induced component independently. Reversing preorder
        // gives the postorder used by both raster and graph solvers.
        for (Index v = 0; v < n; ++v) {
            if (parent[v] != root) continue;
            stack.push_back(v);
            while (!stack.empty()) {
                Index u = stack.back();
                stack.pop_back();
                order.push_back(u);
                children(u, [&](Index c) { stack.push_back(c); });
            }
        }
        std::reverse(order.begin(), order.end());
    }

    template<class Visit>
    void children(Index v, Visit visit) const {
        if (dirs) {
            for (unsigned bits = incoming[v]; bits; bits &= bits - 1)
                visit(Index(v + offset[1 + std::countr_zero(bits)]));
        } else {
            for (Index i = offsets[v]; i < offsets[v + 1]; ++i) {
                Index c = adjacent[i];
                if (parent[c] == v) visit(c);
            }
        }
    }

    bool can_cut(Index v) const {
        Index u = downstream(v);
        return u != root && u != absent && dividers.selected(dirs ? u : parent_edge[v]);
    }

    Index neighbor(Index v, int d) const {
        int64_t r = int64_t(v / cols) + dr[d], c = int64_t(v % cols) + dc[d];
        if (r < 0 || c < 0 || r >= rows || c >= cols) return root;
        return Index(r * cols + c);
    }
};

struct Dyadic {
    Weight mantissa;
    int exponent;
};

inline Dyadic dyadic(double x) {
    if (!std::isfinite(x) || x < 0) throw std::invalid_argument("invalid weight");
    if (x == 0) return {0, 0};
    int exponent;
    auto mantissa = Weight(std::ldexp(std::frexp(x, &exponent), 53));
    exponent -= 53;
    const auto trailing = std::countr_zero(mantissa);
    mantissa >>= trailing;
    exponent += trailing;
    return {mantissa, exponent};
}

struct Weights {
    // Integral input arrays (including exact integer-valued float
    // accumulations) can be read in place. Only fractional scaling needs
    // a second full weight array.
    std::vector<Weight> values;
    const void* data = nullptr;
    Weight (*load)(const void*, Index, int) = nullptr;
    int exponent = 0;
    Weight total = 0, largest = 0;

    Weight operator[](Index v) const {
        if (!values.empty()) return values[v];
        return data ? load(data, v, exponent) : 1;
    }

    template<class T>
    void read(const Topology& g, std::span<const T> input) {
        const auto* p = input.data();
        data = p;
        load = [](const void* ptr, Index v, int exponent) {
            T x = static_cast<const T*>(ptr)[v];
            if constexpr (std::is_floating_point_v<T>)
                return Weight(exponent == 0 ? double(x) : std::ldexp(double(x), -exponent));
            else
                return Weight(x) >> exponent;
        };
        if constexpr (std::is_floating_point_v<T>) {
            int common = std::numeric_limits<int>::max();
            for (auto v : g.order) {
                g.poll();
                const auto d = dyadic(p[v]);
                if (d.mantissa) common = std::min(common, d.exponent);
            }
            exponent = common == std::numeric_limits<int>::max() ? 0 : common;
            if (exponent < 0) values.resize(g.n);
            for (auto v : g.order) {
                g.poll();
                const auto d = dyadic(p[v]);
                if (!d.mantissa) continue;
                int shift = d.exponent - exponent;
                if (shift >= 64 || d.mantissa > (UINT64_MAX >> shift))
                    throw std::overflow_error(
                        "exact scaled weight exceeds uint64; use integer units or reduce "
                        "precision (e.g. float32) if acceptable");
                Weight w = d.mantissa << shift;
                if (!values.empty()) values[v] = w;
                if (w > UINT64_MAX - total)
                    throw std::overflow_error(
                        "exact total weight exceeds uint64; use integer units or reduce "
                        "precision (e.g. float32) if acceptable");
                total += w;
                largest = std::max(largest, w);
            }
        } else {
            // Accumulate unscaled weights once. At most 2^31-1 inputs
            // fit in a two-word sum. Shift only after finding the common
            // power of two, since the raw sum can exceed one word.
            Weight bits = 0, high = 0;
            for (auto v : g.order) {
                g.poll();
                if constexpr (std::is_signed_v<T>)
                    if (p[v] < 0) throw std::invalid_argument("invalid weight");
                Weight w = Weight(p[v]);
                bits |= w;
                largest = std::max(largest, w);
                total += w;
                high += total < w;
            }
            exponent = bits == 0 ? 0 : std::countr_zero(bits);
            if (high >> exponent)
                throw std::overflow_error(
                    "exact total weight exceeds uint64; use integer units or reduce "
                    "precision (e.g. float32) if acceptable");
            if (exponent) {
                total = (total >> exponent) | (high << (64 - exponent));
                largest >>= exponent;
            }
        }
    }

    template<class T>
    Weights(const Topology& g, std::span<const T> input) {
        static_assert(std::is_integral_v<T> || std::is_floating_point_v<T>);
        static_assert(sizeof(T) <= sizeof(Weight));
        if (input.empty()) {
            total = g.order.size();
            largest = 1;
            return;
        }
        if (input.size() != g.n)
            throw std::invalid_argument("weight count mismatch");
        read(g, input);
    }
};

struct Candidate {
    std::vector<Index> cuts;
    std::vector<Weight> masses;
    Weight min() const { return *std::min_element(masses.begin(), masses.end()); }
    Weight max() const { return *std::max_element(masses.begin(), masses.end()); }
    Weight spread() const { return max() - min(); }
};

// Reverse postorder is preorder. Ascend parent links only as subtrees
// finish; each edge is ascended at most once. Keep just the active cut
// ancestors, not a per-vertex label or component lookup array.
template<class Visit>
Index visit_parts(const Topology& g, const std::vector<Index>& cuts, Visit visit) {
    std::unordered_set<Index> cut(cuts.begin(), cuts.end());
    std::vector<std::pair<Index, Index>> active;
    Index previous = root, next = 0;
    for (auto it = g.order.rbegin(); it != g.order.rend(); ++it) {
        g.poll();
        Index v = *it, p = g.downstream(v);
        while (previous != p) {
            if (active.back().first == previous) active.pop_back();
            previous = g.downstream(previous);
        }
        if (p == root || cut.contains(v)) active.emplace_back(v, next++);
        visit(v, active.back().second);
        previous = v;
    }
    return next;
}

template<class Mass>
struct BasicSolver {
    const Topology& g;
    const Weights& weights;
    const Index q;
    std::vector<Mass> residual;
    bool streaming = false;
    Index roots = 0, eligible = 0;
    Weight lightest_tree = UINT64_MAX;
    // Only allocated when divider restrictions actually forbid an edge.
    std::vector<Index> owner, member_next;
    std::vector<Index> outlets;  // populated only for the balanced DPs
    // Explicit graphs can have high degree; sort children once for the DP.
    std::vector<Index> first_child, next_sibling;

    // In D8 postorder a vertex consumes its last k child totals and
    // pushes one total. Size the stack exactly, even for deep combs.
    bool prepare_stream() {
        if (!g.dirs || !g.dividers.unrestricted() || q <= 1 ||
            q == g.order.size() || !weights.total) return false;
        Index live = 0, peak = 0;
        for (Index v : g.order) {
            g.poll();
            if (!g.direction(v) && v != g.order.back()) return false;
            live = live - std::popcount(g.incoming[v]) + 1;
            peak = std::max(peak, live);
        }
        residual.resize(peak);
        roots = 1;
        eligible = g.order.size() - 1;
        return true;
    }

    BasicSolver(const Topology& g, const Weights& weights, Index q, PartitionObjective objective)
        : g(g), weights(weights), q(q) {
        // Max-min recovers its cuts from indexed residuals. Balanced
        // objectives need indexed subtree totals for DP unless q == 2.
        const bool need_minmax = objective != PartitionObjective::max_min;
        streaming = need_minmax && (objective == PartitionObjective::min_max || q == 2)
                    && prepare_stream();
        if (streaming) return;
        residual.resize(g.n);
        for (auto v : g.order) {
            g.poll();
            auto u = g.downstream(v);
            residual[v] += weights[v];
            if (u == root) {
                ++roots;
                lightest_tree = std::min(lightest_tree, Weight(residual[v]));
            } else {
                residual[u] += residual[v];
                eligible += g.can_cut(v);
            }
        }
        if (q < roots || q - roots > eligible)
            throw std::invalid_argument("infeasible partition count");
        if (need_minmax && q - roots > 1 && eligible != g.order.size() - roots
            && q - roots < eligible && weights.total != 0) {
            owner.resize(g.n);
            if (objective == PartitionObjective::min_max || eligible - (q - roots) > 1)
                member_next.assign(g.n, root);
            for (auto it = g.order.rbegin(); it != g.order.rend(); ++it) {
                g.poll();
                auto v = *it, u = g.downstream(v);
                owner[v] = u == root || g.can_cut(v) ? v : owner[u];
                if (!member_next.empty() && owner[v] != v) {
                    member_next[v] = member_next[owner[v]];
                    member_next[owner[v]] = v;
                }
            }
        }
    }

    // The stack suffix is in increasing direction order, matching the
    // DFS in Topology. No vertex IDs are needed on the stack.
    template<class Merge>
    bool stream(Merge merge) {
        size_t top = 0;
        for (Index v : g.order) {
            g.poll();
            size_t n = std::popcount(g.incoming[v]);
            top -= n;
            std::span<Mass> children(residual.data() + top, n);
            Weight sum = weights[v];
            for (Mass w : children) sum += w;
            if (!merge(v, children, sum)) return false;
            residual[top++] = static_cast<Mass>(sum);
        }
        return true;
    }

    Candidate stream_two() {
        Index best = root;
        Weight mass = 0, value = UINT64_MAX;
        stream([&](Index v, std::span<Mass>, Weight sum) {
            Weight score = std::max(sum, weights.total - sum);
            if (g.direction(v) && (best == root || score < value)) {
                best = v;
                value = score;
                mass = sum;
            }
            return true;
        });
        // visit_parts labels the outlet component first.
        return {{best}, {weights.total - mass, mass}};
    }

    bool stream_minmax(Weight U, std::vector<Index>* witness) {
        Index cuts = 0;
        return stream([&](Index v, std::span<Mass> children, Weight& sum) {
            // Removing largest children until the rest fit is equivalent
            // to keeping the lightest prefix. Most nodes need no ordering.
            while (sum > U) {
                if (++cuts > q - roots) return false;
                auto largest = std::max_element(children.begin(), children.end());
                if (witness) {
                    unsigned bits = g.incoming[v];
                    for (auto i = largest - children.begin(); i > 0; --i)
                        bits &= bits - 1;
                    witness->push_back(Index(v + g.offset[1 + std::countr_zero(bits)]));
                }
                sum -= *largest;
                *largest = 0;
            }
            return true;
        });
    }

    bool indexed_minmax(Weight U, std::vector<Index>* witness) {
        Index cuts = 0;
        std::vector<Index> children;
        children.reserve(8);
        for (auto v : g.order) {
            g.poll();
            if (!owner.empty() && owner[v] != v) continue;
            Weight w = 0;
            children.clear();
            // Contract mandatory edges logically. A contracted group may
            // have more than eight eligible incoming edges, all of which
            // must compete in the same greedy merge.
            for (Index member = v; member != root;
                 member = owner.empty() ? root : member_next[member]) {
                if (!owner.empty()) g.poll();
                w += weights[member];
                g.children(member, [&](Index c) {
                    if (owner.empty() || owner[c] != v) children.push_back(c);
                });
            }
            if (w > U) return false;
            std::sort(children.begin(), children.end(),
                      [&](Index a, Index b) { return residual[a] < residual[b]; });
            for (auto c : children) {
                if (residual[c] <= U - w) w += residual[c];
                else {
                    if (++cuts > q - roots) return false;
                    if (witness) witness->push_back(c);
                }
            }
            residual[v] = w;
        }
        return true;
    }

    bool minmax(Weight U, std::vector<Index>* witness = nullptr) {
        if (weights.largest > U) return false;
        // The balanced solvers can also use their full residual array
        // as a stack during min-max probes. Their next pass resets it.
        bool feasible = g.dirs && g.dividers.unrestricted()
                            ? stream_minmax(U, witness)
                            : indexed_minmax(U, witness);
        if (!feasible) return false;
        if (witness && witness->size() < q - roots) {
            std::unordered_set<Index> already(witness->begin(), witness->end());
            for (auto v : g.order) {
                g.poll();
                if (witness->size() == q - roots) break;
                if (g.can_cut(v) && !already.contains(v)) witness->push_back(v);
            }
        }
        return true;
    }

    // Each heavy child can close a part. A light root remainder must
    // absorb one of its tree's closed parts. The total mass test handles
    // trees in which no heavy part can be formed.
    bool maxmin(Weight L) {
        if (L > lightest_tree) return false;
        std::fill(residual.begin(), residual.end(), 0);
        Index parts = 0;
        for (auto v : g.order) {
            g.poll();
            auto u = g.downstream(v);
            residual[v] += weights[v];
            if (u == root) parts += residual[v] >= L;
            else if (residual[v] >= L && g.can_cut(v)) {
                ++parts;
            } else residual[u] += residual[v];
        }
        return parts >= q;
    }

    Candidate solve(bool minimize_max) {
        const Weight mean_floor = weights.total / q;
        const Weight mean_ceil = mean_floor + (weights.total % q != 0);
        Weight lo = minimize_max ? std::max(weights.largest, mean_ceil) : 0;
        Weight hi = minimize_max ? weights.total : std::min(mean_floor, lightest_tree);
        std::vector<Index> cuts;
        cuts.reserve(q - roots);
        if (minimize_max) {
            if (minmax(lo, &cuts)) return measure(std::move(cuts));
            cuts.clear();
            ++lo;
        }
        const bool at_upper_bound = !minimize_max && maxmin(hi);
        if (at_upper_bound) lo = hi;
        while (lo < hi) {
            Weight mid = lo + (hi - lo) / 2;
            if (minimize_max) {
                if (minmax(mid)) hi = mid;
                else lo = mid + 1;
            } else {
                ++mid;
                if (maxmin(mid)) lo = mid;
                else hi = mid - 1;
            }
        }
        if (minimize_max) {
            if (!minmax(lo, &cuts)) throw std::logic_error("min-max witness missing");
        } else {
            if (!at_upper_bound && !maxmin(lo)) throw std::logic_error("max-min witness missing");
            // Residuals identify all greedy heavy cuts without a marks
            // raster. A light outlet merges its first heavy component.
            bool light = false;
            for (auto it = g.order.rbegin(); it != g.order.rend(); ++it) {
                g.poll();
                Index v = *it;
                if (g.downstream(v) == root) light = residual[v] < lo;
                else if (residual[v] >= lo && g.can_cut(v)) {
                    if (light) light = false;
                    else if (cuts.size() < q - roots) cuts.push_back(v);
                }
            }
        }
        return measure(std::move(cuts));
    }

    Candidate measure(std::vector<Index> cuts) const {
        std::vector<Weight> masses(q);
        if (cuts.size() != q - roots
            || visit_parts(g, cuts, [&](Index v, Index part) {
                if (part >= q) throw std::logic_error("partition count mismatch");
                masses[part] += weights[v];
            }) != q)
            throw std::logic_error("partition witness count mismatch");
        return {std::move(cuts), std::move(masses)};
    }

    Candidate single_cut(int objective) const;
    Candidate single_merge(int objective);
    Candidate balanced(int objective);

    Candidate partition(int objective) {
        // These cases need only the subtree totals already computed during
        // validation. In a two-part tree all six objectives agree.
        if (q == roots || q - roots == eligible || weights.total == 0) {
            std::vector<Index> cuts;
            for (Index v : g.order) {
                g.poll();
                if (cuts.size() == q - roots) break;
                if (g.can_cut(v))
                    cuts.push_back(v);
            }
            return measure(std::move(cuts));
        }
        if (q == 2) {
            if (streaming) return stream_two();
            Index best = root;
            Weight value = UINT64_MAX;
            for (Index v : g.order) {
                g.poll();
                if (!g.can_cut(v)) continue;
                Weight candidate = std::max(Weight(residual[v]), weights.total - residual[v]);
                if (best == root || candidate < value) {
                    best = v;
                    value = candidate;
                }
            }
            return measure({best});
        }
        if (objective != 1 && q - roots == 1) return single_cut(objective);
        if (objective < 2) return solve(objective == 0);
        if (eligible - (q - roots) == 1) return single_merge(objective);
        if constexpr (std::is_same_v<Mass, Weight>) return balanced(objective);
        throw std::logic_error("balanced DP requires wide residuals");
    }
};

using Solver = BasicSolver<Weight>;
#include "partition_balanced.hpp"

// Compute the exact objective in scaled weight units. For squared
// deviations use sum(w^2) - W^2/q, avoiding a 159-bit numerator.
inline PartitionValue objective_value(const std::vector<Weight>& masses,
                                      int code, int exponent) {
    const Index q = static_cast<Index>(masses.size());
    const auto [lo, hi] = std::minmax_element(masses.begin(), masses.end());
    if (code == 0 || code == 1 || code == 3)
        return {0, code == 0 ? *hi : code == 1 ? *lo : *hi - *lo, 0, 1, exponent};

    Weight W = 0;
    for (auto w : masses) W += w;
    Wide value;
    if (code == 5) {
        for (auto w : masses) value = value + Wide::product(w, w);
        value = value - Wide::product(W, W) / q;
        const auto r = (W % q) * (W % q) % q;
        if (r) value = value - 1;
        return {value.hi, value.lo, Index(r ? q - r : 0), q, 2 * exponent};
    }
    for (auto w : masses) {
        const auto scaled = Wide::product(w, q);
        const auto d = scaled >= Wide(W) ? scaled - W : Wide(W) - scaled;
        value = code == 2 ? std::max(value, d) : value + d;
    }
    const Wide whole = value / q;
    // Reduce the numerator modulo q using its four 32-bit words.
    Weight r = 0;
    for (Weight word : {value.hi >> 32, value.hi & UINT32_MAX,
                        value.lo >> 32, value.lo & UINT32_MAX})
        r = ((r << 32) | word) % q;
    return {whole.hi, whole.lo, Index(r), q, exponent};
}

// On a uniformly weighted chain, cutting floor(n/q) and ceil(n/q)
// vertices per part attains the best possible integer count distribution.
// A failed eligibility check simply leaves the general solver in charge.
inline Candidate uniform_chain(const Topology& g, const Weights& weights, Index q) {
    const auto n = g.order.size();
    if (weights.total % n || weights.total / n != weights.largest) return {};
    for (size_t i = 1; i < n; ++i) {
        g.poll();
        if (g.downstream(g.order[i - 1]) != g.order[i]) return {};
    }
    Candidate result;
    result.masses.reserve(q);
    result.cuts.reserve(q - 1);
    size_t end = n;
    for (Index i = 0; i < q; ++i) {
        g.poll();
        size_t count = n / q + (i < n % q);
        result.masses.push_back(count * weights.largest);
        end -= count;
        if (end) {
            Index v = g.order[end - 1];
            if (!g.can_cut(v)) return {};
            result.cuts.push_back(v);
        }
    }
    return result;
}

// Destroy the residual/DP workspace before allocating output labels.
template<class T>
PartitionResult partition(const Topology& g, Index q, PartitionObjective objective,
                          std::span<const T> input, bool labels) {
    int code = static_cast<int>(objective);
    if (!q || q > g.order.size() || code < 0 || code > 5)
        throw std::invalid_argument("invalid partition count or objective");
    PartitionResult result;
    Candidate candidate;
    {
        Weights weights(g, input);
        if (code >= 2 && q > 2) candidate = uniform_chain(g, weights, q);
        if (candidate.masses.empty()) {
            // Greedy and two-part residuals are bounded by the total.
            if ((code < 2 || q <= 2) && weights.total <= UINT32_MAX)
                candidate = BasicSolver<uint32_t>(g, weights, q, objective).partition(code);
            else
                candidate = Solver(g, weights, q, objective).partition(code);
        }
        result.weight_exponent = weights.exponent;
    }
    result.partition_weights = std::move(candidate.masses);
    result.objective_value = result.lower_bound = result.upper_bound =
        objective_value(result.partition_weights, code, result.weight_exponent);
    result.cut_edges.reserve(candidate.cuts.size());
    for (Index v : candidate.cuts) result.cut_edges.push_back({{v, g.downstream(v)}});
    if (labels) {
        result.labels.assign(g.n, -1);
        visit_parts(g, candidate.cuts, [&](Index v, Index part) {
            result.labels[v] = static_cast<int32_t>(part + 1);
        });
    }
    return result;
}
// All input spans are borrowed only for the duration of the call.
// Raster divider masks select downstream vertices; graph divider masks
// select edge indices in the supplied undirected edge list.
template<class T = PartitionWeight>
PartitionResult partition_from_d8(
    std::span<const uint8_t> directions, size_t rows, size_t cols,
    PartitionIndex q, PartitionObjective objective, std::span<const T> weights = {},
    int nodata = -1, PartitionMask partition_mask = {}, PartitionMask divider_mask = {},
    bool return_labels = false, void (*interrupt)() = nullptr,
    std::optional<PartitionIndex> root_cell = std::nullopt) {
    Topology g(directions, rows, cols, nodata, partition_mask, divider_mask, interrupt,
               objective != PartitionObjective::max_min, root_cell);
    return partition_detail::partition(g, q, objective, weights, return_labels);
}

template<class T = PartitionWeight>
PartitionResult partition_forest(
    size_t n, std::span<const PartitionEdge> edges, PartitionIndex q,
    PartitionObjective objective, std::span<const T> weights = {},
    PartitionMask partition_mask = {}, PartitionMask divider_mask = {},
    bool return_labels = false) {
    partition_detail::Topology g(n, edges, partition_mask, divider_mask, false);
    return partition_detail::partition(g, q, objective, weights, return_labels);
}

template<class T = PartitionWeight>
PartitionResult partition_tree(
    size_t n, std::span<const PartitionEdge> edges, PartitionIndex q,
    PartitionObjective objective, std::span<const T> weights = {},
    PartitionMask partition_mask = {}, PartitionMask divider_mask = {},
    bool return_labels = false) {
    partition_detail::Topology g(n, edges, partition_mask, divider_mask, true);
    return partition_detail::partition(g, q, objective, weights, return_labels);
}

}  // namespace partition_detail

// Named entry points share the implementation and differ only in objective.
#define RICHDEM_PARTITION_FUNCTIONS(name) \
template<class T = PartitionWeight> \
PartitionResult name##_partition_from_d8( \
    std::span<const uint8_t> directions, size_t rows, size_t cols, \
    PartitionIndex q, std::span<const T> weights = {}, int nodata = -1, \
    PartitionMask partition_mask = {}, PartitionMask divider_mask = {}, \
    bool return_labels = false) { \
    return partition_detail::partition_from_d8(directions, rows, cols, q, \
        partition_detail::PartitionObjective::name, weights, nodata, \
        partition_mask, divider_mask, return_labels); \
} \
template<class T = PartitionWeight> \
PartitionResult name##_partition_from_d8( \
    std::span<const uint8_t> directions, size_t rows, size_t cols, \
    PartitionIndex q, std::span<const T> weights, int nodata, \
    PartitionMask partition_mask, PartitionMask divider_mask, \
    bool return_labels, PartitionIndex root_cell) { \
    return partition_detail::partition_from_d8(directions, rows, cols, q, \
        partition_detail::PartitionObjective::name, weights, nodata, \
        partition_mask, divider_mask, return_labels, nullptr, root_cell); \
} \
template<class T = PartitionWeight> \
PartitionResult name##_forest_partition( \
    size_t n, std::span<const PartitionEdge> edges, PartitionIndex q, \
    std::span<const T> weights = {}, PartitionMask partition_mask = {}, \
    PartitionMask divider_mask = {}, bool return_labels = false) { \
    return partition_detail::partition_forest(n, edges, q, \
        partition_detail::PartitionObjective::name, weights, partition_mask, \
        divider_mask, return_labels); \
} \
template<class T = PartitionWeight> \
PartitionResult name##_tree_partition( \
    size_t n, std::span<const PartitionEdge> edges, PartitionIndex q, \
    std::span<const T> weights = {}, PartitionMask partition_mask = {}, \
    PartitionMask divider_mask = {}, bool return_labels = false) { \
    return partition_detail::partition_tree(n, edges, q, \
        partition_detail::PartitionObjective::name, weights, partition_mask, \
        divider_mask, return_labels); \
}

RICHDEM_PARTITION_FUNCTIONS(min_max)
RICHDEM_PARTITION_FUNCTIONS(max_min)
RICHDEM_PARTITION_FUNCTIONS(min_max_abs_dev)
RICHDEM_PARTITION_FUNCTIONS(min_range)
RICHDEM_PARTITION_FUNCTIONS(min_total_abs_dev)
RICHDEM_PARTITION_FUNCTIONS(min_sum_squared_dev)
#undef RICHDEM_PARTITION_FUNCTIONS

}  // namespace richdem
