// Internal implementation included by partitioning.hpp.
// Exact objective comparisons for uint64 masses without platform-specific
// 128-bit types. Products of two uint64 values and their bounded sums fit.
struct Wide {
    Weight hi = 0, lo = 0;
    Wide() = default;
    Wide(Weight value) : lo(value) {}
    Wide(Weight high, Weight low) : hi(high), lo(low) {}
    auto operator<=>(const Wide&) const = default;
    Wide operator+(Wide b) const {
        Weight low = lo + b.lo;
        return {hi + b.hi + (low < lo), low};
    }
    Wide operator-(Wide b) const {
        return {hi - b.hi - (lo < b.lo), lo - b.lo};
    }
    Wide operator/(Index d) const {
        Weight r = 0;
        auto word = [&](Weight x) {
            Weight a = (r << 32) | (x & UINT32_MAX);
            r = a % d;
            return a / d;
        };
        Weight a = word(hi >> 32), b = word(hi);
        Weight c = word(lo >> 32), e = word(lo);
        return {(a << 32) | b, (c << 32) | e};
    }
    static Wide product(Weight a, Weight b) {
        Weight a0 = a & UINT32_MAX, a1 = a >> 32;
        Weight b0 = b & UINT32_MAX, b1 = b >> 32;
        Weight t = a0 * b0, low = t & UINT32_MAX;
        t = a1 * b0 + (t >> 32);
        Weight high = t >> 32;
        t = a0 * b1 + (t & UINT32_MAX);
        return {a1 * b1 + high + (t >> 32), (t << 32) | low};
    }
};

// For fixed total W and count q, the two additive objectives reduce
// to sum of squares and sum of positive scaled deviations. Merging
// x and y raises the first by 2xy. The second changes only locally.
inline Wide merge_cost(int objective, Weight x, Weight y, Weight W, Index q) {
    if (objective == 5) return Wide::product(x, y);
    auto excess = [&](Weight m) {
        Wide scaled = Wide::product(m, q);
        return scaled > Wide(W) ? scaled - W : Wide(0);
    };
    return excess(x + y) - excess(x) - excess(y);
}

inline Wide extreme_cost(int objective, Weight lo, Weight hi, Weight W, Index q) {
    if (objective == 0) return hi;
    if (objective == 3) return hi - lo;
    return std::max(Wide::product(hi, q) - W, Wide(W) - Wide::product(lo, q));
}

// Splitting a tree of mass z into x and y leaves every other tree
// unchanged. Reverse postorder visits each outlet before its own tree.
template<class Mass>
Candidate BasicSolver<Mass>::single_cut(int objective) const {
    Weight largest = 0, second = 0;
    for (Index v : g.order) {
        g.poll();
        if (g.downstream(v) != root) continue;
        Weight x = residual[v];
        if (x >= largest) {
            second = largest;
            largest = x;
        } else second = std::max(second, x);
    }
    Index best = root;
    Wide score;
    Weight z = 0;
    for (auto it = g.order.rbegin(); it != g.order.rend(); ++it) {
        g.poll();
        Index v = *it;
        if (g.downstream(v) == root) {
            z = residual[v];
            continue;
        }
        if (!g.can_cut(v)) continue;
        Weight x = residual[v], y = z - x;
        Weight lo = std::min({lightest_tree, x, y});
        Weight hi = std::max({z == largest ? second : largest, x, y});
        Wide value = objective >= 4 ? merge_cost(objective, x, y, weights.total, q)
                                    : extreme_cost(objective, lo, hi, weights.total, q);
        if (best == root || (objective >= 4 ? value > score : value < score)) {
            score = value;
            best = v;
        }
    }
    return measure({best});
}

// With all but one eligible edge cut, exactly two mandatory groups join.
template<class Mass>
Candidate BasicSolver<Mass>::single_merge(int objective) {
    auto group = [&](Index v) { return owner.empty() ? v : owner[v]; };
    // Subtract each child group's original subtree before processing
    // its descendants. Only group representatives hold the final masses.
    for (auto it = g.order.rbegin(); it != g.order.rend(); ++it) {
        g.poll();
        Index v = *it, p = g.downstream(v);
        if (group(v) == v && p != root) residual[group(p)] -= residual[v];
    }
    // At most two of the three lightest groups can be endpoints.
    std::array<Index, 3> light{{root, root, root}};
    Weight largest = 0;
    if (objective < 4) for (Index v : g.order) {
        g.poll();
        if (group(v) != v) continue;
        largest = std::max(largest, Weight(residual[v]));
        for (auto& u : light) {
            if (u == root || residual[v] < residual[u]) std::swap(u, v);
            if (v == root) break;
        }
    }
    Index best = root;
    Wide score;
    for (Index v : g.order) {
        g.poll();
        Index p = g.downstream(v);
        if (group(v) != v || p == root) continue;
        Index u = group(p);
        Weight x = residual[v], y = residual[u];
        Wide value;
        if (objective >= 4) value = merge_cost(objective, x, y, weights.total, q);
        else {
            Weight lo = x + y;
            for (Index a : light) if (a != v && a != u) {
                lo = std::min(lo, Weight(residual[a]));
                break;
            }
            value = extreme_cost(objective, lo, std::max(largest, x + y), weights.total, q);
        }
        if (best == root || value < score) {
            score = value;
            best = v;
        }
    }
    // Reverse postorder emits component masses in label order.
    residual[group(g.downstream(best))] += residual[best];
    Candidate result;
    result.cuts.reserve(q - roots);
    result.masses.reserve(q);
    for (auto it = g.order.rbegin(); it != g.order.rend(); ++it) {
        g.poll();
        Index v = *it;
        if (group(v) != v || v == best) continue;
        result.masses.push_back(residual[v]);
        if (g.downstream(v) != root) result.cuts.push_back(v);
    }
    return result;
}

// Shared postorder fold for both DPs. Light subtrees cannot contain a
// closed component, so their whole mass is incorporated into their parent.
// The virtual forest root is never a component: every real root is closed.
template<class Table, class Initial, class Merge>
Table fold(Solver& s, Weight lower, Initial initial, Merge merge) {
    const auto& g = s.g;
    // Descend the heaviest active child first. Only a node with an
    // already processed child needs a live partial table. Parent links
    // permit a stackless traversal, even on billion-cell paths.
    auto children = [&](Index v, auto visit) {
        g.children(v, [&](Index c) {
            if (s.residual[c] >= lower) visit(c);
        });
    };
    auto key = [&](Index v) { return std::pair{s.residual[v], v}; };
    auto next_child = [&](Index v, Index previous) {
        if (!g.dirs) {
            Index c = previous == root ? s.first_child[v] : s.next_sibling[previous];
            return c != root && s.residual[c] >= lower ? c : root;
        }
        Index next = root;
        children(v, [&](Index c) {
            if ((previous == root || key(c) < key(previous))
                && (next == root || key(c) > key(next))) next = c;
        });
        return next;
    };
    auto base = [&](Index v) {
        Weight mass = s.residual[v];
        children(v, [&](Index c) { mass -= s.residual[c]; });
        return mass;
    };
    // Depth-first traversal resumes the most recently suspended parent.
    struct Partial { Index vertex; Weight mass; Table table; };
    std::vector<Partial> partial;
    Table forest = initial(0);
    Weight B = 0;
    for (Index outlet : s.outlets) {
        if (s.residual[outlet] < lower) return {};
        Index v = outlet;
        while (true) {
            g.poll();
            Index c = next_child(v, root);
            if (c != root) {
                v = c;
                continue;
            }

            Table table = initial(s.residual[v]);
            // Ascend finished subtrees until an unvisited sibling remains.
            while (v != outlet) {
                g.poll();
                Index p = g.downstream(v);
                bool resume = !partial.empty() && partial.back().vertex == p;
                Weight mass = resume ? partial.back().mass : base(p);
                Table parent = resume ? std::move(partial.back().table) : initial(mass);
                if (resume) partial.pop_back();
                mass += s.residual[v];
                table = merge(parent, table, mass, v, true, g.can_cut(v));
                if (table.empty()) return {};
                Index next = next_child(p, v);
                if (next != root) {
                    partial.push_back({p, mass, std::move(table)});
                    v = next;
                    break;
                }
                v = p;
            }
            if (v == outlet) {
                B += s.residual[outlet];
                forest = merge(forest, table, B, root, false, true);
                if (forest.empty()) return {};
                break;
            }
        }
    }
    return forest;
}

// Gap-compressed attainable mass intervals, including witness provenance.
// All gaps in a span are <= U-L. A query of that width intersects a
// span iff it intersects an attainable mass. Minkowski sums and unions
// preserve this invariant; never clip an interval to the upper bound.
enum class TraceKind { leaf, keep, cut, join };
struct Trace {
    Weight lo, hi;
    size_t a, b;
    Index edge;
    TraceKind kind;
};
struct Span {
    Index k;
    Weight lo, hi;
    size_t trace;
};
struct Window {
    Solver& s;
    Weight L, U, width;
    bool witness;
    std::vector<Trace> trace;

    Window(Solver& solver, Weight lower, Weight upper, bool recover)
        : s(solver), L(lower), U(upper), width(U - L), witness(recover) {}

    Span record(Index k, Weight lo, Weight hi, TraceKind kind,
                size_t a = 0, size_t b = 0, Index edge = root) {
        size_t id = trace.size();
        if (witness) trace.push_back({lo, hi, a, b, edge, kind});
        return {k, lo, hi, id};
    }
    bool hits(const Span& b) const { return b.lo <= U && b.hi >= L; }

    using Table = std::vector<Span>;
    Table initial(Weight x) {
        if (x > U) return {};
        return {record(0, x, x, TraceKind::leaf)};
    }
    Table merge(const Table& a, const Table& b, Weight B, Index edge,
                bool keep, bool cut) {
        Table candidates;
        const Weight remaining = s.weights.total - B;
        auto retain = [&](Index k, Weight lo, Weight hi, TraceKind kind,
                          size_t pa, size_t pb) {
            if (k > s.q || (keep && k == s.q) || lo > U) return;
            Wide min_mass = Wide::product(s.q - k, L);
            Wide max_mass = Wide::product(s.q - k, U);
            if (Wide(hi) + remaining < min_mass || Wide(lo) + remaining > max_mass)
                return;
            candidates.push_back(record(k, lo, hi, kind, pa, pb, edge));
        };
        for (const auto& x : a) for (const auto& y : b) {
            s.g.poll();
            if (x.k > s.q - y.k) break;
            Index k = x.k + y.k;
            if (keep) retain(k, x.lo + y.lo, x.hi + y.hi, TraceKind::keep, x.trace, y.trace);
            if (cut && k < s.q && hits(y))
                retain(k + 1, x.lo, x.hi, TraceKind::cut, x.trace, y.trace);
        }
        // For fixed x the keep spans are translates of the sorted child
        // spans. A span hitting [L,U] must be last for its count: the
        // next gap exceeds U-L and no span starts above U. Its cut gives
        // x at the next count, preceding every translate at that count.
        if (a.size() > 1) {
            std::sort(candidates.begin(), candidates.end(), [](const Span& x, const Span& y) {
                return std::tie(x.k, x.lo, x.hi) < std::tie(y.k, y.lo, y.hi);
            });
        }
        size_t used = 0;
        for (auto x : candidates) {
            s.g.poll();
            if (used) {
                auto& prev = candidates[used - 1];
                if (prev.k == x.k && (x.lo <= prev.hi || x.lo - prev.hi <= width)) {
                    if (x.hi > prev.hi)
                        prev = record(x.k, prev.lo, x.hi, TraceKind::join, prev.trace, x.trace);
                    continue;
                }
            }
            candidates[used++] = x;
        }
        candidates.resize(used);
        return candidates;
    }

    // Explicit stack: long drainage paths must not consume the call stack.
    void recover(size_t id, std::vector<Index>& cuts) {
        struct Frame { size_t id; Weight lo, hi, mass = 0; int stage = 0; };
        std::vector<Frame> stack{{id, 0, 0}};
        Weight returned = 0;
        while (!stack.empty()) {
            auto& f = stack.back();
            const auto& t = trace[f.id];
            const auto& a = trace[t.a];
            const auto& b = trace[t.b];
            if (t.kind == TraceKind::leaf) {
                returned = t.lo;
                stack.pop_back();
            } else if (t.kind == TraceKind::join) {
                f.id = (a.lo <= f.hi && a.hi >= f.lo) ? t.a : t.b;
            } else if (f.stage == 0) {
                f.stage = 1;
                if (t.kind == TraceKind::cut) {
                    if (t.edge != root) cuts.push_back(t.edge);
                    stack.push_back({t.b, L, U});
                } else {
                    Weight low = f.lo > b.hi ? f.lo - b.hi : 0;
                    stack.push_back({t.a, low, f.hi - b.lo});
                }
            } else if (f.stage == 1) {
                f.stage = 2;
                f.mass = returned;
                if (t.kind == TraceKind::cut)
                    stack.push_back({t.a, f.lo, f.hi});
                else
                    stack.push_back({t.b, f.lo > returned ? f.lo - returned : 0,
                                     f.hi - returned});
            } else {
                if (t.kind == TraceKind::keep) returned += f.mass;
                stack.pop_back();
            }
        }
    }

    bool solve(std::vector<Index>* cuts) {
        auto table = fold<Table>(s, L,
            [&](Weight x) { return initial(x); },
            [&](const Table& a, const Table& b, Weight B, Index edge, bool keep, bool cut) {
                return merge(a, b, B, edge, keep, cut);
            });
        for (auto state : table) if (state.k == s.q) {
            if (cuts) recover(state.trace, *cuts);
            return true;
        }
        return false;
    }
};

struct Balance {
    Solver& s;
    const Weight W;
    const Index q;
    const Candidate& minmax, &maxmin;
    Wide deviation_bound;
    Weight range_bound;
    Balance(Solver& solver, const Candidate& a, const Candidate& b)
        : s(solver), W(s.weights.total), q(s.q), minmax(a), maxmin(b),
          deviation_bound(std::max(dev(a.max()), dev(b.min()))),
          range_bound(a.max() - b.min()) {}

    Wide dev(Weight x) const {
        Wide a = Wide::product(x, q);
        return a >= Wide(W) ? a - W : Wide(W) - a;
    }
    Wide dev(const Candidate& a) const { return std::max(dev(a.min()), dev(a.max())); }
    Weight lower(Wide d) const {
        return d >= Wide(W) ? 0 : ((Wide(W) - d + (q - 1)) / q).lo;
    }
    Weight upper(Wide d) const {
        return std::min(Wide(W), (Wide(W) + d) / q).lo;
    }
    // At a vertex, every incident side lighter than the minimum part
    // must stay attached. For each possible prefix of such sides, the
    // next side caps the minimum and the attached mass bounds the maximum.
    void branch_bounds(Weight M, Weight m) {
        if (!m) return;
        std::vector<Weight> sides;
        Weight tree = 0;
        for (auto it = s.g.order.rbegin(); it != s.g.order.rend(); ++it) {
            s.g.poll();
            Index v = *it;
            sides.clear();
            if (s.g.downstream(v) == root) tree = s.residual[v];
            else if (tree - s.residual[v] < m) sides.push_back(tree - s.residual[v]);
            s.g.children(v, [&](Index c) {
                if (s.residual[c] < m) sides.push_back(s.residual[c]);
            });
            if (sides.empty()) continue;
            Weight mass = s.weights[v];
            for (Weight x : sides) mass += x;
            if (mass <= M) continue;
            std::sort(sides.begin(), sides.end());
            Wide d = dev(mass);
            Weight r = mass - m;
            for (auto side = sides.rbegin(); side != sides.rend(); ++side) {
                mass -= *side;
                Weight high = std::max(M, mass);
                d = std::min(d, std::max(dev(high), dev(*side)));
                r = std::min(r, high - *side);
                if (mass <= M) break;
            }
            deviation_bound = std::max(deviation_bound, d);
            range_bound = std::max(range_bound, r);
        }
    }
    // The upper-bound greedy pass leaves at most q parts. Within each
    // part we can peel off subtrees of mass >= L while reserving L for
    // the remainder. Splitting preserves U. Failure says nothing about
    // other upper-bound partitions.
    Candidate refine(Weight L, Weight U) {
        std::vector<Index> cuts;
        cuts.reserve(q - s.roots);
        if (!s.indexed_minmax(U, &cuts)) return {};
        for (Index v : s.outlets) if (s.residual[v] < L) return {};
        for (Index v : cuts) if (s.residual[v] < L) return {};
        if (cuts.size() == q - s.roots) return s.measure(std::move(cuts));
        std::vector<Index> part(s.g.n, root);
        for (Index v : cuts) part[v] = v;
        for (auto it = s.g.order.rbegin(); it != s.g.order.rend(); ++it) {
            s.g.poll();
            Index v = *it, p = s.g.downstream(v);
            if (p == root || part[v] == v) {
                part[v] = v;
            } else {
                part[v] = part[p];
                s.residual[v] = s.weights[v];
            }
        }
        // Part roots hold the mass still available. All other entries
        // accumulate the open subtree mass in postorder.
        for (Index v : s.g.order) {
            s.g.poll();
            if (cuts.size() == q - s.roots) break;
            if (part[v] == v) continue;
            Weight& remaining = s.residual[part[v]];
            Weight x = s.residual[v];
            if (x >= L && remaining - x >= L) {
                cuts.push_back(v);
                remaining -= x;
            } else {
                Index p = s.g.downstream(v);
                if (p != part[v]) s.residual[p] += x;
            }
        }
        if (cuts.size() != q - s.roots) return {};
        return s.measure(std::move(cuts));
    }

    bool window(Weight L, Weight U, std::vector<Index>* cuts = nullptr) {
        if (L > U || Wide::product(q, L) > Wide(W) || Wide::product(q, U) < Wide(W))
            return false;
        if (L == 0 || U == W) {
            const auto& candidate = L == 0 ? minmax : maxmin;
            if (candidate.min() < L || candidate.max() > U) return false;
            if (cuts) *cuts = candidate.cuts;
            return true;
        }
        return Window(s, L, U, cuts != nullptr).solve(cuts);
    }
    Candidate witness(Weight L, Weight U) {
        std::vector<Index> cuts;
        if (!window(L, U, &cuts)) throw std::logic_error("window witness missing");
        return s.measure(std::move(cuts));
    }
    Candidate maxdev(const Candidate& a, const Candidate& b) {
        Candidate incumbent = dev(a) <= dev(b) ? a : b;
        Wide lo = deviation_bound, hi = dev(incumbent);
        if (lo == hi) return incumbent;
        while (lo < hi) {
            Wide d = lo + (hi - lo) / 2;
            if (window(lower(d), upper(d))) hi = d;
            else lo = d + 1;
        }
        if (lo == dev(incumbent)) return incumbent;
        return witness(lower(lo), upper(lo));
    }
    Candidate range(const Candidate& a, const Candidate& b, const Candidate& d) {
        Candidate incumbent = a.spread() <= b.spread() ? a : b;
        if (d.spread() < incumbent.spread()) incumbent = d;
        Weight best = incumbent.spread(), M = a.max(), m = b.min();
        Weight bound = std::max(range_bound, ((dev(d) + (q - 1)) / q).lo);
        Weight L = M >= best ? M - best + 1 : 0, U = M;
        while (L <= m && best > bound) {
            Weight limit = m + std::min(best - 1, W - m);
            if (U > limit) break;
            Weight start = U, step = 1;
            while (!window(L, U)) {
                if (U == limit) return incumbent;
                start = U + 1;
                U += std::min(step, limit - U);
                step += std::min(step, W - step);
            }
            while (start < U) {
                Weight mid = start + (U - start) / 2;
                if (window(L, mid)) U = mid;
                else start = mid + 1;
            }
            auto candidate = witness(L, U);
            if (candidate.spread() < best) {
                best = candidate.spread();
                incumbent = std::move(candidate);
            }
            L = std::max(L + 1, U >= best ? U - best + 1 : 0);
        }
        return incumbent;
    }

    Candidate additive(const Candidate& incumbent, bool squared);
};

// A min-max witness with all remaining masses as equal as possible
// is least spread in the majorization order. The same holds for a
// max-min witness, or when both extreme bounds are attained together.
inline bool even_remainder(const Candidate& c, bool drop_min, bool drop_max) {
    auto [lo, hi] = std::minmax_element(c.masses.begin(), c.masses.end());
    Weight small = UINT64_MAX, large = 0;
    for (auto it = c.masses.begin(); it != c.masses.end(); ++it) {
        if ((drop_min && it == lo) || (drop_max && it == hi)) continue;
        small = std::min(small, *it);
        large = std::max(large, *it);
    }
    return large - small <= 1;
}

// Singleton costs are a lower bound. Joining a zero mass is free for
// either penalty. For L1, joining two masses up to the mean is free too.
inline Candidate free_merges(Solver& s, int objective, Index remaining) {
    const Weight limit = objective == 4 ? s.weights.total / s.q : 0;
    for (Index v : s.g.order) {
        s.g.poll();
        s.residual[v] = s.weights[v];
    }
    std::vector<Index> cuts;
    cuts.reserve(s.q - s.roots);
    for (Index v : s.g.order) {
        s.g.poll();
        Index p = s.g.downstream(v);
        if (p == root) continue;
        Weight x = s.residual[v], y = s.residual[p];
        if (remaining && (!x || !y || x + y <= limit)) {
            s.residual[p] += x;
            --remaining;
        } else {
            if (cuts.size() == s.q - s.roots) return {};
            cuts.push_back(v);
        }
    }
    return s.measure(std::move(cuts));
}

// Starting from singleton parts, each kept edge merges two masses.
// Both merge penalties are nondecreasing in either mass (convexity),
// so the k cheapest current penalties bound every k-merge completion.
struct MergeSearch {
    Solver& s;
    int objective;
    enum State : uint8_t { available, kept, excluded };
    std::vector<State> state;
    std::vector<std::pair<Wide, Index>> edges;
    std::vector<Index> chosen, best;
    Wide incumbent{UINT64_MAX, UINT64_MAX};
    int budget = 64;

    MergeSearch(Solver& solver, int o) : s(solver), objective(o), state(s.g.n) {}

    Index parent(Index v) const {
        Index p = s.g.downstream(v);
        while (state[p] == kept) p = s.g.downstream(p);
        return p;
    }
    Wide cost(Index v) const {
        return merge_cost(objective, s.residual[v], s.residual[parent(v)], s.weights.total, s.q);
    }
    void keep(Index v) {
        s.residual[parent(v)] += s.residual[v];
        state[v] = kept;
        chosen.push_back(v);
    }
    void undo() {
        Index v = chosen.back();
        chosen.pop_back();
        state[v] = available;
        s.residual[parent(v)] -= s.residual[v];
    }
    bool search(Index k, Wide paid) {
        // A single edge always attains its bound, so k stays positive.
        if (--budget < 0) return false;
        edges.clear();
        for (Index v : s.g.order) {
            s.g.poll();
            if (state[v] != available || s.g.downstream(v) == root) continue;
            edges.emplace_back(cost(v), v);
            if (edges.size() == 2 * k) {
                std::nth_element(edges.begin(), edges.begin() + k, edges.end());
                edges.resize(k);
            }
        }
        if (edges.size() < k) return true;
        std::nth_element(edges.begin(), edges.begin() + k, edges.end());
        edges.resize(k);
        Wide bound = paid;
        for (auto [c, v] : edges) bound = bound + c;
        if (bound >= incumbent) return true;

        // Try attaining the bound. If two merges interact, split on
        // the affected edge. Descendants reuse the same edge buffer.
        Wide actual = paid;
        Index conflict = root;
        for (auto [c, v] : edges) {
            Wide delta = cost(v);
            if (delta > c) conflict = v;
            actual = actual + delta;
            keep(v);
        }
        if (actual < incumbent) {
            incumbent = actual;
            best = chosen;
        }
        for (Index i = 0; i < k; ++i) undo();
        if (bound == incumbent) return true;
        Wide delta = cost(conflict);
        keep(conflict);
        bool complete = search(k - 1, paid + delta);
        undo();
        if (!complete || bound >= incumbent) return complete;
        state[conflict] = excluded;
        complete = search(k, paid);
        state[conflict] = available;
        return complete;
    }
    Candidate solve(Index k) {
        edges.reserve(2 * k);
        for (Index v : s.g.order) {
            s.g.poll();
            s.residual[v] = s.weights[v];
        }
        if (!search(k, 0)) return {};
        for (Index v : best) state[v] = kept;
        std::vector<Index> cuts;
        cuts.reserve(s.q - s.roots);
        for (Index v : s.g.order) {
            s.g.poll();
            if (state[v] != kept && s.g.downstream(v) != root) cuts.push_back(v);
        }
        return s.measure(std::move(cuts));
    }
};

template<>
inline Candidate Solver::balanced(int objective) {
    Candidate a = solve(true);
    if (even_remainder(a, false, true)) return a;
    Candidate b = solve(false);
    if (even_remainder(b, true, false)) return b;
    Balance balance(*this, a, b);
    const Weight M = a.max(), m = b.min();
    const auto bound = balance.deviation_bound;
    for (Candidate* c : {&a, &b}) {
        if (objective == 2 && balance.dev(*c) == bound) return std::move(*c);
        if (objective == 4) {
            Wide positive;
            for (Weight x : c->masses)
                if (x > weights.total / q) positive = positive + balance.dev(x);
            if (positive == bound) return std::move(*c);
        }
        if (c->min() == m && c->max() == M &&
            (objective == 3 || even_remainder(*c, true, true))) return std::move(*c);
    }
    Index merges = static_cast<Index>(g.order.size()) - q;
    if (objective >= 4 && owner.empty() && merges <= g.order.size() / 4) {
        auto result = free_merges(*this, objective, merges);
        if (!result.masses.empty()) return result;
    }
    // Limit both the depth of parent walks and work on unsuccessful
    // searches. A budget miss discards the entire tentative solution.
    if (objective >= 4 && owner.empty() && merges <= 16 &&
        (merges <= 8 || merges <= g.order.size() / 10)) {
        auto result = MergeSearch(*this, objective).solve(merges);
        if (!result.masses.empty()) return result;
    }
    // No contracted adjacency is needed during the general DP.
    std::vector<Index>().swap(owner);
    std::vector<Index>().swap(member_next);
    // Reuse residual storage for fixed subtree totals throughout the DP.
    auto restore = [&] {
        outlets.clear();
        std::fill(residual.begin(), residual.end(), 0);
        for (auto v : g.order) {
            g.poll();
            residual[v] += weights[v];
            if (g.downstream(v) != root) residual[g.downstream(v)] += residual[v];
            else outlets.push_back(v);
        }
    };
    restore();
    Candidate best;
    // With few parts an optimal max-deviation witness can give a
    // particularly tight additive incumbent (exact for L1 at q = 3).
    const bool direct_additive = objective >= 4 && q >= 8;
    const bool can_refine = eligible == g.order.size() - roots && q >= 4;
    if (objective <= 3 || (direct_additive && can_refine)) {
        balance.branch_bounds(M, m);
        for (Candidate* c : {&a, &b}) {
            if (objective == 2 && balance.dev(*c) == balance.deviation_bound)
                return std::move(*c);
            if (objective == 3 && c->spread() == balance.range_bound)
                return std::move(*c);
        }
        if (can_refine) {
            if (objective == 3) {
                Weight L = M > balance.range_bound ? M - balance.range_bound : 0;
                auto trial = balance.refine(L, M);
                if (!trial.masses.empty()) return trial;
            }
            auto d = balance.deviation_bound;
            best = balance.refine(balance.lower(d), balance.upper(d));
            if (!best.masses.empty() &&
                (objective == 2 || (objective == 3 && best.spread() == balance.range_bound)))
                return best;
            restore();
        }
    }
    if (!g.dirs) {
        first_child.assign(g.n, root);
        next_sibling.assign(g.n, root);
        std::vector<Index> children;
        for (Index v : g.order) {
            children.clear();
            g.children(v, [&](Index c) { children.push_back(c); });
            std::sort(children.begin(), children.end(), [&](Index x, Index y) {
                return std::pair{residual[x], x} > std::pair{residual[y], y};
            });
            if (!children.empty()) first_child[v] = children.front();
            for (size_t i = 1; i < children.size(); ++i)
                next_sibling[children[i - 1]] = children[i];
        }
    }
    if (best.masses.empty()) {
        if (direct_additive) best = balance.dev(a) <= balance.dev(b) ? a : b;
        else {
            best = balance.maxdev(a, b);
            balance.deviation_bound = balance.dev(best);
        }
    }
    if (objective == 3) best = balance.range(a, b, best);
    else if (objective >= 4) best = balance.additive(best, objective == 5);
    return best;
}

// Price each finished component at a common rate. If a variable-count
// optimum has q parts, subtracting that constant charge proves optimality
// at q. Only open mass and cost are needed as optimization coordinates.
struct ComponentPrice {
    Solver& s;
    bool square;
    struct State {
        Weight mass, cost;
        Index count, trace;
    };
    using Table = std::vector<State>;
    struct Link { Index a, b, edge; };
    std::vector<Link> links;
    Weight fee, scale;
    size_t accepted = 0;
    ComponentPrice(Solver& solver, bool squared) : s(solver), square(squared) {}

    Weight penalty(Weight x) const {
        if (square) return x * x;
        Weight u = x * s.q;
        return u > s.weights.total ? u - s.weights.total : 0;
    }

    Table merge(const Table& a, const Table& b, Index edge, bool keep, bool cut) {
        Table out;
        auto add = [&](const State& x, const State& y, bool split) {
            s.g.poll();
            Weight m = x.mass + (split ? 0 : y.mass);
            Weight c = x.cost + y.cost + (split ? fee :
                scale * (penalty(m) - penalty(x.mass) - penalty(y.mass)));
            Index k = x.count + y.count + split;
            // A lighter open mass with no greater cost wins for every
            // continuation, since future merge penalties only increase.
            for (const auto& z : out)
                if (z.mass <= m && z.cost <= c) return;
            std::erase_if(out, [&](auto& z) { return z.mass >= m && z.cost >= c; });
            ++accepted;
            // A join with only one nonempty cut list can reuse it.
            Index id;
            if (!split && !x.trace) id = y.trace;
            else if (!split && !y.trace) id = x.trace;
            else {
                id = static_cast<Index>(links.size());
                links.push_back({x.trace, y.trace, split ? edge : root});
            }
            out.push_back({m, c, k, id});
        };
        // Closing the child makes its open mass irrelevant.
        auto cheapest = std::min_element(b.begin(), b.end(),
            [](const State& x, const State& y) { return x.cost < y.cost; });
        for (const auto& x : a) {
            if (cut) add(x, *cheapest, true);
            if (keep) for (const auto& y : b) {
                add(x, y, false);
                if (out.size() > 64 || accepted > 12 * s.g.order.size()) return {};
            }
        }
        return out;
    }

    // At a breakpoint a finer optimum may also certify q. Undo cuts
    // whose penalty is exactly the saved component price, updating the
    // receiving mass after every join.
    Candidate witness(State z) {
        std::vector<Index> cuts, stack{z.trace};
        while (!stack.empty()) {
            s.g.poll();
            Index i = stack.back();
            stack.pop_back();
            if (!i) continue;
            auto l = links[i];
            if (l.edge != root) cuts.push_back(l.edge);
            stack.push_back(l.a);
            stack.push_back(l.b);
        }
        if (z.count > s.q) {
            std::vector<Index> part(s.g.n, root);
            std::vector<Weight> mass(s.g.n);
            for (Index v : cuts) part[v] = v;
            for (auto it = s.g.order.rbegin(); it != s.g.order.rend(); ++it) {
                s.g.poll();
                Index v = *it, p = s.g.downstream(v);
                if (p == root) part[v] = v;
                else if (part[v] == root) part[v] = part[p];
                mass[part[v]] += s.weights[v];
            }
            cuts.clear();
            for (Index v : s.g.order) {
                s.g.poll();
                Index p = s.g.downstream(v);
                if (p == root || part[v] != v) continue;
                Weight x = mass[v], &y = mass[part[p]];
                if (z.count > s.q && scale * (penalty(x + y) - penalty(x) - penalty(y)) == fee) {
                    y += x;
                    --z.count;
                } else cuts.push_back(v);
            }
        }
        if (z.count != s.q) return {};
        return s.measure(std::move(cuts));
    }

    Candidate solve() {
        // With B = W max(W,n), every unpriced cost and price numerator
        // is at most B. The denominator and count are at most n, so
        // 2nB bounds scaled costs, including all component charges.
        const Weight W = s.weights.total, n = s.g.order.size();
        if (n < 10 || n > UINT32_MAX / 16 || s.q < 8 || s.g.n > 2 * n || W > UINT32_MAX ||
            std::max(W, n) * W > UINT64_MAX / n / 2) return {};
        const Weight limit = square ? W * W : W;
        fee = square ? (W / s.q) * (W / s.q) : W / 2;
        scale = 1;
        State more{}, less{};
        for (int step = 0; step < 12; ++step) {
            accepted = 1;  // Count the empty traceback too.
            links.clear();
            links.push_back({0, 0, root});
            auto table = fold<Table>(s, 0, [&](Weight w) {
                return Table{{w, scale * penalty(w), 0, 0}};
            }, [&](const Table& a, const Table& b, Weight, Index edge, bool keep, bool cut) {
                return merge(a, b, edge, keep, cut);
            });
            if (table.empty()) return {};
            auto z = table.back();
            if (z.count == s.q) return witness(z);
            z.cost = (z.cost - fee * z.count) / scale;
            if (z.count > s.q) more = z;
            else less = z;
            if (less.count && more.count) {
                // Probe the intersection of the two affine costs.
                // At a repeated price the chosen count can jump over q.
                Weight next = less.cost - more.cost;
                Weight den = more.count - less.count;
                if (fee * den == next * scale) return witness(z);
                fee = next;
                scale = den;
            } else if (less.count) {
                if (!fee) break;
                fee /= 2;
            } else {
                if (fee >= limit) break;
                fee = std::min(limit, fee * 2 + 1);
            }
        }
        return {};
    }
};

// Sparse exact additive DP. For fixed q and W, minimizing sum of
// squared deviations from floor(W/q) is equivalent to using the true
// mean. For L1 it suffices to minimize positive scaled deviations.
struct Additive {
    Balance& balance;
    Solver& s;
    bool squared;
    Weight L, U, mean;
    Wide E;
    struct Entry { Wide cost; size_t trace; };
    using Key = std::pair<Index, Weight>;
    using Candidates = std::map<Key, Entry>;
    // Merge inputs are sorted by count, then mass. Only the transient
    // candidates need key lookup while combining equivalent states.
    using Table = std::vector<std::pair<Key, Entry>>;
    struct Link { size_t a, b; Index edge; };
    std::vector<Link> links{{0, 0, root}};

    Wide cost(Weight x) const {
        if (squared) {
            Weight d = x >= mean ? x - mean : mean - x;
            return Wide::product(d, d);
        }
        Wide scaled = Wide::product(x, s.q);
        return scaled > Wide(balance.W) ? scaled - balance.W : Wide(0);
    }

    Additive(Balance& b, const Candidate& incumbent, bool square)
        : balance(b), s(b.s), squared(square), mean(b.W / b.q), E(0) {
        for (Weight x : incumbent.masses) E = E + cost(x);
        if (squared) {
            Weight lo = 0, hi = b.W;
            while (lo < hi) {
                Weight d = lo + (hi - lo) / 2 + 1;
                if (Wide::product(d, d) <= E) lo = d;
                else hi = d - 1;
            }
            L = mean > lo ? mean - lo : 0;
            U = mean + std::min(lo, b.W - mean);
        } else {
            L = b.lower(E);
            U = b.upper(E);
        }
    }

    Table initial(Weight x) {
        if (x > U) return {};
        return {{{0, x}, {0, 0}}};
    }

    // Dominance envelope: for each count, as the open part grows a
    // smaller mass can overtake a larger one at most once (convex cost).
    // Compare exact costs at the first integer crossing.
    Table envelope(const Candidates& candidates, Weight remaining) {
        Table result;
        struct Hull { Key key; Entry entry; Weight start; };
        std::vector<Hull> hull;
        auto it = candidates.rbegin();
        while (it != candidates.rend()) {
            Index k = it->first.first;
            Weight limit = std::min(remaining, U - candidates.lower_bound({k, 0})->first.second);
            hull.clear();
            while (it != candidates.rend() && it->first.first == k) {
                s.g.poll();
                const auto key = it->first;
                const auto entry = it->second;
                Weight x = key.second, start = 0;
                bool useful = true;
                while (!hull.empty()) {
                    auto old = hull.back();
                    Weight y = old.key.second;
                    if (!squared) {
                        // Positive-part penalties differ by a ramp of
                        // slope q, then a plateau q*(y-x).
                        if (entry.cost <= old.entry.cost) start = 0;
                        else {
                            Wide delta = entry.cost - old.entry.cost;
                            // At equality x can only tie y, even on the
                            // plateau. One optimum witness suffices.
                            if (delta >= Wide::product(s.q, y - x)) {
                                useful = false;
                                break;
                            }
                            Wide crossing = (Wide(balance.W) + delta + (s.q - 1)) / s.q;
                            if (crossing > Wide(y) + limit) {
                                useful = false;
                                break;
                            }
                            start = crossing > Wide(y) ? (crossing - y).lo : 0;
                        }
                    } else {
                        // Difference of shifted square penalties is
                        // affine in the extension t: 2*(y-x)*t.
                        Wide a = entry.cost + cost(x), b = old.entry.cost + cost(y);
                        if (a <= b) start = 0;
                        else {
                            Wide required = a - b;
                            auto enough = [&](Weight t) {
                                Wide p = Wide::product(y - x, t);
                                return p + p >= required;
                            };
                            if (!enough(limit)) { useful = false; break; }
                            // ceil(required / (2*(y-x))) without doubling
                            // the denominator or rounding the numerator up.
                            if (!required.hi) {
                                start = (required.lo - 1) / (y - x) / 2 + 1;
                            } else {
                                Weight lo = 0, hi = limit;
                                while (lo < hi) {
                                    Weight mid = lo + (hi - lo) / 2;
                                    if (enough(mid)) hi = mid;
                                    else lo = mid + 1;
                                }
                                start = lo;
                            }
                        }
                    }
                    if (start > old.start) break;
                    hull.pop_back();
                }
                if (useful) {
                    if (hull.empty()) start = 0;
                    hull.push_back({key, entry, start});
                }
                ++it;
            }
            for (const auto& h : hull) result.emplace_back(h.key, h.entry);
        }
        std::reverse(result.begin(), result.end());
        return result;
    }

    Table merge(const Table& a, const Table& b, Weight B, Index edge, bool keep, bool cut) {
        Candidates result;
        // Only winners of the dominance test need persistent traceback.
        std::vector<Link> pending;
        std::vector<std::pair<Index, Entry>> closed;
        if (cut) for (const auto& [key, entry] : b) {
            s.g.poll();
            auto [j, y] = key;
            if (y < L || y > U) continue;
            Wide value = entry.cost + cost(y);
            if (closed.empty() || closed.back().first != j)
                closed.emplace_back(j, Entry{value, entry.trace});
            else if (value < closed.back().second.cost)
                closed.back().second = {value, entry.trace};
        }
        auto retain = [&](Index k, Weight x, Wide value, size_t pa, size_t pb, Index c) {
            if (k > s.q || (keep && k == s.q) || x > U || value >= E) return;
            Weight remaining = balance.W - B;
            if (Wide(x) + remaining < Wide::product(s.q - k, L)
                || Wide(x) + remaining > Wide::product(s.q - k, U)) return;
            // The unfinished parts must absorb x and all unseen mass.
            // Their deviations sum to a known value. Bound their cost
            // by its positive part (L1) or by Cauchy-Schwarz (L2).
            Index slots = s.q - k;
            Weight mass = x + remaining;
            Wide budget = E - value;
            if (!squared) {
                if (Wide::product(s.q, mass) >= Wide::product(slots, balance.W) + budget ||
                    (x > mean && cost(x) >= budget)) return;
            } else if (slots) {
                Weight target = slots * mean;
                Weight d = mass > target ? mass - target : target - mass;
                // Skip the product test when the budget needs two words.
                if ((x > mean && cost(x) >= budget) ||
                    (!budget.hi && Wide::product(d, d) >= Wide::product(slots, budget.lo))) return;
            }
            Key key{k, x};
            auto [it, inserted] = result.try_emplace(key, Entry{value, pending.size()});
            if (inserted) pending.push_back({pa, pb, c});
            else if (value < it->second.cost) {
                it->second.cost = value;
                pending[it->second.trace] = {pa, pb, c};
            }
        };
        for (const auto& [key, x] : a) {
            auto [i, mass] = key;
            if (keep) for (const auto& [other, y] : b) {
                s.g.poll();
                auto [j, weight] = other;
                if (j >= s.q - i) break;
                retain(i + j, mass + weight, x.cost + y.cost, x.trace, y.trace, root);
            }
            for (const auto& [j, y] : closed) {
                s.g.poll();
                if (j >= s.q - i) break;
                retain(i + j + 1, mass, x.cost + y.cost, x.trace, y.trace, edge);
            }
        }
        auto survivors = envelope(result, balance.W - B);
        for (auto& [key, entry] : survivors) {
            auto link = pending[entry.trace];
            if (link.edge == root && !link.a) entry.trace = link.b;
            else if (link.edge == root && !link.b) entry.trace = link.a;
            else {
                entry.trace = links.size();
                links.push_back(link);
            }
        }
        return survivors;
    }

    Candidate solve(const Candidate& incumbent) {
        if (E == Wide(0) || incumbent.spread() <= 1) return incumbent;
        // Signed deviations sum to zero. Their positive sum bounds the
        // largest absolute deviation. Only a proven lower bound suffices.
        if (!squared && E == balance.deviation_bound) return incumbent;
        auto trial = ComponentPrice{s, squared}.solve();
        if (!trial.masses.empty()) return trial;
        auto result = fold<Table>(s, L,
            [&](Weight x) { return initial(x); },
            [&](const Table& a, const Table& b, Weight B, Index edge, bool keep, bool cut) {
                return merge(a, b, B, edge, keep, cut);
            });
        // All forest states have zero open mass and at most q parts.
        if (result.empty() || result.back().first != Key{s.q, 0}) return incumbent;
        std::vector<size_t> stack{result.back().second.trace};
        std::vector<Index> cuts;
        while (!stack.empty()) {
            auto id = stack.back();
            stack.pop_back();
            if (id == 0) continue;
            auto link = links[id];
            if (link.edge != root) cuts.push_back(link.edge);
            stack.push_back(link.a);
            stack.push_back(link.b);
        }
        return s.measure(std::move(cuts));
    }
};

inline Candidate Balance::additive(const Candidate& incumbent, bool squared) {
    return Additive(*this, incumbent, squared).solve(incumbent);
}
