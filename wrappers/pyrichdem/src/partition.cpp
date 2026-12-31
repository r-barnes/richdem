// Compact exact partitioning of an implicit D8 forest.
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
#include <unordered_map>
#include <tuple>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

namespace py = pybind11;
namespace {
using Index = uint32_t;
using Weight = uint64_t;
constexpr Index root = UINT32_MAX, absent = root - 1;
constexpr int dr[] = {0, 0, -1, -1, -1, 0, 1, 1, 1};
constexpr int dc[] = {0, -1, -1, 0, 1, 1, 1, 0, -1};

struct Mask {
    py::array data;
    bool exclude;
    bool unrestricted;
    bool dense;

    Mask(py::object obj, bool exclude)
        : exclude(exclude), unrestricted(obj.is_none()), dense(false) {
        if (!unrestricted) {
            data = py::cast<py::array>(obj);
            dense = data.dtype().kind() == 'b';
        }
    }

    bool selected(Index v) const {
        if (unrestricted) return true;
        if (dense) return static_cast<const bool*>(data.data())[v] != exclude;
        const auto* p = static_cast<const Index*>(data.data());
        return std::binary_search(p, p + data.size(), v) != exclude;
    }
};

struct Grid {
    const Index rows, cols, n;
    const uint8_t* dirs;
    std::vector<Index> parent, order;

    Grid(py::array_t<uint8_t> directions, int nodata, const Mask& mask)
        : rows(directions.shape(0)), cols(directions.shape(1)),
          n(directions.size()), dirs(directions.data()), parent(n, absent) {
        for (Index v = 0; v < n; ++v) {
            if (!mask.selected(v) || dirs[v] == nodata) continue;
            if (dirs[v] > 8) throw std::invalid_argument("invalid D8 direction");
            parent[v] = root;
        }
        size_t valid = 0;
        for (Index v = 0; v < n; ++v) {
            if (parent[v] == absent) continue;
            ++valid;
            Index u = neighbor(v, dirs[v]);
            if (dirs[v] != 0 && u != root && parent[u] != absent) {
                parent[v] = u;
            }
        }
        // Stackless DFS gives a spatially more local postorder than
        // a raster-wide leaf queue. Each incoming neighbor is examined
        // once; the flow direction tells us where to resume on ascent.
        order.reserve(valid);
        for (Index outlet = 0; outlet < n; ++outlet) {
            if (parent[outlet] != root) continue;
            Index v = outlet;
            int next = 1;
            while (true) {
                Index c = root;
                for (; next <= 8; ++next) {
                    Index u = neighbor(v, next);
                    if (u != root && parent[u] == v) {
                        c = u;
                        break;
                    }
                }
                if (c != root) {
                    v = c;
                    next = 1;
                    continue;
                }
                order.push_back(v);
                if (v == outlet) break;
                next = (dirs[v] + 3) % 8 + 2;  // opposite direction, plus one
                v = parent[v];
            }
        }
        // In a single-receiver graph every cyclic component lacks an
        // outlet, so a complete traversal is equivalent to acyclicity.
        if (order.size() != valid) throw std::invalid_argument("D8 flow cycle");
        if (order.empty()) throw std::invalid_argument("empty partition domain");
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

Dyadic dyadic(double x) {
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
    void read(const Grid& g, const py::array& input) {
        const auto* p = static_cast<const T*>(input.data());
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
                const auto d = dyadic(p[v]);
                if (d.mantissa) common = std::min(common, d.exponent);
            }
            exponent = common == std::numeric_limits<int>::max() ? 0 : common;
            if (exponent < 0) values.resize(g.n);
            for (auto v : g.order) {
                const auto d = dyadic(p[v]);
                if (!d.mantissa) continue;
                int shift = d.exponent - exponent;
                if (shift >= 64 || d.mantissa > (UINT64_MAX >> shift))
                    throw std::overflow_error("exact scaled weight exceeds uint64");
                if (!values.empty()) values[v] = d.mantissa << shift;
            }
        } else {
            Weight bits = 0;
            for (auto v : g.order) {
                if constexpr (std::is_signed_v<T>)
                    if (p[v] < 0) throw std::invalid_argument("invalid weight");
                bits |= Weight(p[v]);
            }
            exponent = bits == 0 ? 0 : std::countr_zero(bits);
        }
    }

    Weights(const Grid& g, py::object input) {
        if (!input.is_none()) {
            auto a = py::cast<py::array>(input);
            const auto kind = a.dtype().kind();
            const auto size = a.itemsize();
            if (kind == 'f' && size == 4) read<float>(g, a);
            else if (kind == 'f' && size == 8) read<double>(g, a);
            else if (kind == 'u' && size == 1) read<uint8_t>(g, a);
            else if (kind == 'u' && size == 2) read<uint16_t>(g, a);
            else if (kind == 'u' && size == 4) read<uint32_t>(g, a);
            else if (kind == 'u' && size == 8) read<uint64_t>(g, a);
            else if (kind == 'i' && size == 1) read<int8_t>(g, a);
            else if (kind == 'i' && size == 2) read<int16_t>(g, a);
            else if (kind == 'i' && size == 4) read<int32_t>(g, a);
            else if (kind == 'i' && size == 8) read<int64_t>(g, a);
            else throw std::invalid_argument("unsupported weight dtype");
        }
        for (auto v : g.order) {
            const auto w = (*this)[v];
            if (w > UINT64_MAX - total)
                throw std::overflow_error("exact total weight exceeds uint64");
            total += w;
            largest = std::max(largest, w);
        }
    }
};

struct Solver {
    const Grid& g;
    const Weights& weights;
    const Mask& dividers;
    const Index q;
    std::vector<Weight> residual;
    Index roots = 0, eligible = 0;
    Weight lightest_tree = UINT64_MAX;
    // Only allocated when divider restrictions actually forbid an edge.
    std::vector<Index> owner, member_next;
    std::vector<Index> outlets;  // populated only for the balanced DPs

    Solver(const Grid& g, const Weights& weights, const Mask& dividers, Index q,
           bool minimize_max)
        : g(g), weights(weights), dividers(dividers), q(q), residual(g.n) {
        for (auto v : g.order) {
            auto u = g.parent[v];
            residual[v] += weights[v];
            if (u == root) {
                ++roots;
                lightest_tree = std::min(lightest_tree, residual[v]);
            } else {
                residual[u] += residual[v];
                eligible += dividers.selected(u);
            }
        }
        if (q < roots || q - roots > eligible)
            throw std::invalid_argument("infeasible partition count");
        if (minimize_max && eligible != g.order.size() - roots
            && q > 2 && q > roots && q - roots < eligible && weights.total != 0) {
            owner.resize(g.n);
            member_next.assign(g.n, root);
            for (auto it = g.order.rbegin(); it != g.order.rend(); ++it) {
                auto v = *it, u = g.parent[v];
                owner[v] = u == root || dividers.selected(u) ? v : owner[u];
                if (owner[v] != v) {
                    member_next[v] = member_next[owner[v]];
                    member_next[owner[v]] = v;
                }
            }
        }
    }

    // Non-null marks requests a witness. The array is subsequently reused
    // for the output labels. Mandatory children are merged first.
    bool minmax(Weight U, int32_t* marks = nullptr) {
        if (weights.largest > U) return false;
        Index cuts = 0;
        std::vector<Index> children;
        children.reserve(8);
        for (auto v : g.order) {
            if (!owner.empty() && owner[v] != v) continue;
            Weight w = 0;
            children.clear();
            // Contract mandatory edges logically. A contracted group may
            // have more than eight eligible incoming edges, all of which
            // must compete in the same greedy merge.
            for (Index member = v; member != root;
                 member = owner.empty() ? root : member_next[member]) {
                w += weights[member];
                for (int d = 1; d <= 8; ++d) {
                    auto c = g.neighbor(member, d);
                    if (c != root && g.parent[c] == member
                        && (owner.empty() || owner[c] != v))
                        children.push_back(c);
                }
            }
            if (w > U) return false;
            std::sort(children.begin(), children.end(),
                      [&](Index a, Index b) { return residual[a] < residual[b]; });
            for (auto c : children) {
                if (residual[c] <= U - w) w += residual[c];
                else {
                    ++cuts;
                    if (marks) marks[c] = 1;
                }
            }
            residual[v] = w;
            if (cuts > q - roots) return false;
        }
        if (marks) {
            for (auto v : g.order) {
                auto u = g.parent[v];
                if (cuts < q - roots && u != root && marks[v] == 0
                    && dividers.selected(u)) {
                    marks[v] = 1;
                    ++cuts;
                }
            }
        }
        return true;
    }

    // Each heavy child can close a part. A light root remainder must
    // absorb one of its tree's closed parts. The total mass test handles
    // trees in which no heavy part can be formed.
    bool maxmin(Weight L, int32_t* marks = nullptr) {
        if (L > lightest_tree) return false;
        std::fill(residual.begin(), residual.end(), 0);
        Index parts = 0;
        for (auto v : g.order) {
            auto u = g.parent[v];
            residual[v] += weights[v];
            if (u == root) parts += residual[v] >= L;
            else if (residual[v] >= L && dividers.selected(u)) {
                ++parts;
                if (marks) marks[v] = 1;
            } else residual[u] += residual[v];
        }
        return parts >= q;
    }

    py::tuple solve(bool minimize_max) {
        const Weight mean_floor = weights.total / q;
        const Weight mean_ceil = mean_floor + (weights.total % q != 0);
        Weight lo = minimize_max ? std::max(weights.largest, mean_ceil) : 0;
        Weight hi = minimize_max ? weights.total : std::min(mean_floor, lightest_tree);
        if (minimize_max && minmax(lo)) hi = lo;
        if (!minimize_max && maxmin(hi)) lo = hi;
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
        py::array_t<int32_t> labels({g.rows, g.cols});
        auto* label = labels.mutable_data();
        std::fill(label, label + g.n, -1);
        for (auto v : g.order) label[v] = 0;
        if (minimize_max) minmax(lo, label);
        else maxmin(lo, label);

        return finish(labels, minimize_max, lo);
    }

    py::tuple finish(py::array_t<int32_t> labels, bool minimize_max = true, Weight lo = 0) {
        auto* label = labels.mutable_data();
        py::array_t<Index> edges({py::ssize_t(q - roots), py::ssize_t(2)});
        auto* edge = edges.mutable_data();
        py::array_t<Weight> masses(q);
        auto* mass = masses.mutable_data();
        std::fill(mass, mass + q, 0);
        std::vector<bool> light(q);
        Index next = 0, cuts = 0;
        for (auto it = g.order.rbegin(); it != g.order.rend(); ++it) {
            Index v = *it, u = g.parent[v];
            if (u == root) {
                label[v] = int32_t(++next);
                light[next - 1] = !minimize_max && residual[v] < lo;
            } else if (label[v] == 1 && cuts < q - roots && !light[label[u] - 1]) {
                label[v] = int32_t(++next);
                *edge++ = v;
                *edge++ = u;
                ++cuts;
            } else {
                if (label[v] == 1) light[label[u] - 1] = false;
                label[v] = label[u];
            }
            mass[label[v] - 1] += weights[v];
        }
        if (next != q) throw std::logic_error("partition witness count mismatch");
        return py::make_tuple(labels, edges, masses, lo, weights.exponent);
    }

    py::tuple finish_cuts(const std::vector<Index>& cuts) {
        py::array_t<int32_t> labels({g.rows, g.cols});
        auto* label = labels.mutable_data();
        std::fill(label, label + g.n, -1);
        for (auto v : g.order) label[v] = 0;
        for (auto v : cuts) label[v] = 1;
        return finish(labels);
    }

    py::tuple balanced(int objective);

    py::tuple partition(int objective) {
        // These cases need only the subtree totals already computed during
        // validation. In a two-part tree all six objectives agree.
        if (q == roots || q - roots == eligible || weights.total == 0) {
            std::vector<Index> cuts;
            for (Index v : g.order) {
                if (cuts.size() == q - roots) break;
                if (g.parent[v] != root && dividers.selected(g.parent[v]))
                    cuts.push_back(v);
            }
            return finish_cuts(cuts);
        }
        if (q == 2) {
            Index best = root;
            Weight value = UINT64_MAX;
            for (Index v : g.order) {
                if (g.parent[v] == root || !dividers.selected(g.parent[v])) continue;
                Weight candidate = std::max(residual[v], weights.total - residual[v]);
                if (best == root || candidate < value) {
                    best = v;
                    value = candidate;
                }
            }
            return finish_cuts({best});
        }
        return objective < 2 ? solve(objective == 0) : balanced(objective);
    }
};

#include "partition_balanced.hpp"

py::tuple partition(py::array_t<uint8_t> dirs, Index q, int nodata,
                    py::object weights, py::object partition_mask,
                    bool partition_exclude, py::object divider_mask,
                    bool divider_exclude, int objective) {
    if (dirs.ndim() != 2 || !dirs.size() || dirs.size() > INT32_MAX
        || !(dirs.flags() & py::array::c_style) || !q || q > dirs.size())
        throw std::invalid_argument("invalid directions or partition count");
    auto check_array = [&](py::object obj, bool mask) {
        if (obj.is_none()) return;
        auto a = py::cast<py::array>(obj);
        if (!(a.flags() & py::array::c_style))
            throw std::invalid_argument("expected contiguous array");
        if (mask && a.dtype().is(py::dtype::of<Index>()) && a.ndim() == 1)
            return;
        if ((mask && !a.dtype().is(py::dtype::of<bool>()))
            || a.ndim() != 2 || a.shape(0) != dirs.shape(0) || a.shape(1) != dirs.shape(1))
            throw std::invalid_argument("invalid mask or weight array");
    };
    check_array(weights, false);
    check_array(partition_mask, true);
    check_array(divider_mask, true);
    Mask domain(partition_mask, partition_exclude);
    Mask dividers(divider_mask, divider_exclude);
    Grid grid(dirs, nodata, domain);
    Weights w(grid, weights);
    if (objective < 0 || objective > 5)
        throw std::invalid_argument("unknown partition objective");
    Solver solver(grid, w, dividers, q, objective != 1);
    return solver.partition(objective);
}
}  // namespace

PYBIND11_MODULE(_partition, m) {
    m.def("partition", &partition);
}
