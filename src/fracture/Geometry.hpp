#pragma once

// Shared by the files of this domain only.

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <thread>
#include <utility>
#include <vector>

#if defined(__FAST_MATH__)
#error "This domain needs IEEE arithmetic: compile it with -fno-fast-math"
#endif

namespace CPH::Cutting {

struct V {
    double x, y, z;
    friend V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
    friend V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
    friend V operator*(V a, double s) { return {a.x * s, a.y * s, a.z * s}; }
    friend bool operator==(V a, V b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
    friend bool operator<(V a, V b) {
        return a.x != b.x ? a.x < b.x : a.y != b.y ? a.y < b.y : a.z < b.z;
    }
};
inline double Dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V Cross(V a, V b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double Length(V a) { return std::sqrt(Dot(a, a)); }
inline V Min(V a, V b) { return {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)}; }
inline V Max(V a, V b) { return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)}; }

struct Box {
    V lo{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
         std::numeric_limits<double>::max()};
    V hi{std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest(),
         std::numeric_limits<double>::lowest()};
    void Add(V p) {
        lo = Min(lo, p);
        hi = Max(hi, p);
    }
    [[nodiscard]] bool Contains(const Box &o) const {
        return lo.x <= o.lo.x && lo.y <= o.lo.y && lo.z <= o.lo.z && hi.x >= o.hi.x &&
               hi.y >= o.hi.y && hi.z >= o.hi.z;
    }
    [[nodiscard]] bool Touches(const Box &o, double gap) const {
        return lo.x <= o.hi.x + gap && o.lo.x <= hi.x + gap && lo.y <= o.hi.y + gap &&
               o.lo.y <= hi.y + gap && lo.z <= o.hi.z + gap && o.lo.z <= hi.z + gap;
    }
};

struct Weights {
    float a, b, c;
};
inline constexpr std::array<Weights, 3> kCorner{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};

inline std::uint64_t Mix(std::uint64_t h) {
    h ^= h >> 32;
    h *= 0xd6e8feb86659fd93ULL;
    h ^= h >> 32;
    h *= 0xd6e8feb86659fd93ULL;
    return h ^ (h >> 32);
}

// Positions to indices, equal bits only. Negative zero never gets in (see Load and Cut).
class PointIndex {
  public:
    explicit PointIndex(std::size_t expected) {
        std::size_t size = 16;
        while (size < expected * 2) {
            size *= 2;
        }
        slots_.assign(size, -1);
    }
    int operator()(V p) {
        if (points.size() * 2 > slots_.size()) {
            Grow();
        }
        std::size_t i = Slot(p);
        while (slots_[i] >= 0) {
            if (points[slots_[i]] == p) {
                return slots_[i];
            }
            i = (i + 1) & (slots_.size() - 1);
        }
        slots_[i] = static_cast<int>(points.size());
        points.push_back(p);
        return slots_[i];
    }
    std::vector<V> points;

  private:
    [[nodiscard]] std::size_t Slot(V p) const {
        std::uint64_t k[3];
        std::memcpy(k, &p, sizeof k);
        return Mix(k[0] ^ Mix(k[1] ^ Mix(k[2]))) & (slots_.size() - 1);
    }
    void Grow() {
        slots_.assign(slots_.size() * 2, -1);
        for (std::size_t n = 0; n < points.size(); n++) {
            std::size_t i = Slot(points[n]);
            while (slots_[i] >= 0) {
                i = (i + 1) & (slots_.size() - 1);
            }
            slots_[i] = static_cast<int>(n);
        }
    }
    std::vector<int> slots_;
};

class Sets {
  public:
    explicit Sets(std::size_t n) : parent_(n) { std::iota(parent_.begin(), parent_.end(), 0); }
    int Find(int i) {
        while (parent_[i] != i) {
            i = parent_[i] = parent_[parent_[i]];
        }
        return i;
    }
    void Join(int a, int b) {
        a = Find(a);
        b = Find(b);
        if (a != b) {
            parent_[std::max(a, b)] = std::min(a, b);
        }
    }

  private:
    std::vector<int> parent_;
};

// ------------------------------------------------------------------ filling loops of edges
struct P2 {
    double x, y;
};
inline double Area2(P2 a, P2 b, P2 c) { return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); }

// Triangulates closed loops of edges that lie in a plane. Every edge is used exactly once,
// whatever the loops look like: crossing loops give overlapping triangles, never a gap.
class Filler {
  public:
    struct Triangle {
        int a, b, c, region;
    };
    std::vector<Triangle> triangles;
    std::vector<double> areas;     // per region, without its holes
    std::vector<double> outer;     // per region, with them
    std::vector<int> regionOf;     // per point
    int regions = 0;

    // `normal` has length 1. Without `cover` only the regions are found.
    void Fill(const std::vector<V> &points, const std::vector<std::pair<int, int>> &edges, V normal,
              bool cover = true) {
        loops_.clear();
        triangles.clear();
        areas.clear();
        outer.clear();
        regionOf.assign(points.size(), -1);
        regions = 0;
        if (points.empty()) {
            return;
        }
        V u = Cross(std::fabs(normal.x) < 0.7 ? V{1, 0, 0} : V{0, 1, 0}, normal);
        u = u * (1 / Length(u));
        u_ = u;
        v_ = Cross(normal, u);
        origin_ = points[0];
        flat_.resize(points.size());
        for (std::size_t i = 0; i < points.size(); i++) {
            flat_[i] = Flat(points[i]);
        }
        Chain(edges);
        Group(cover);
    }

    // The smallest region around a point of the plane, -1 outside.
    [[nodiscard]] int At(V q) const {
        const P2 p = Flat(q);
        int best = -1;
        for (const Loop &l : loops_) {
            if (l.outer < 0 && Inside(l, p) && (best < 0 || outer[l.region] < outer[best])) {
                best = l.region;
            }
        }
        for (const Loop &l : loops_) {
            if (l.outer >= 0 && loops_[l.outer].region == best && best >= 0 && Inside(l, p)) {
                return -1;
            }
        }
        return best;
    }

  private:
    struct Loop {
        std::vector<int> p;
        double area = 0;
        int outer = -1, region = -1;
    };
    [[nodiscard]] P2 Flat(V p) const { return {Dot(p - origin_, u_), Dot(p - origin_, v_)}; }

    void Chain(const std::vector<std::pair<int, int>> &edges) {
        loops_.clear();
        const std::size_t n = flat_.size();
        first_.assign(n + 1, 0);
        for (const auto &e : edges) {
            first_[e.first + 1]++;
        }
        for (std::size_t i = 0; i < n; i++) {
            first_[i + 1] += first_[i];
        }
        next_.resize(edges.size());
        std::vector<int> fill(first_.begin(), first_.end() - 1);
        for (const auto &e : edges) {
            next_[fill[e.first]++] = e.second;
        }
        std::vector<int> end(fill); // unused edges of i: next_[first_[i] .. end[i])
        std::vector<int> at(n, -1);
        std::vector<int> path;
        for (std::size_t s = 0; s < n; s++) {
            while (end[s] > first_[s]) {
                path.assign(1, static_cast<int>(s));
                at[s] = 0;
                while (true) {
                    const int here = path.back();
                    if (end[here] <= first_[here]) {
                        break; // closed: nothing left at the start
                    }
                    const int to = Take(here, path.size() > 1 ? path[path.size() - 2] : -1, end);
                    if (at[to] >= 0) {
                        Loop loop;
                        loop.p.assign(path.begin() + at[to], path.end());
                        for (std::size_t i = at[to] + 1; i < path.size(); i++) {
                            at[path[i]] = -1;
                        }
                        path.resize(at[to] + 1);
                        if (loop.p.size() > 2) {
                            for (std::size_t i = 0; i < loop.p.size(); i++) {
                                const P2 a = flat_[loop.p[i]];
                                const P2 b = flat_[loop.p[(i + 1) % loop.p.size()]];
                                loop.area += (a.x * b.y - a.y * b.x) * 0.5;
                            }
                            loops_.push_back(std::move(loop));
                        }
                    } else {
                        at[to] = static_cast<int>(path.size());
                        path.push_back(to);
                    }
                }
                for (const int i : path) {
                    at[i] = -1;
                }
            }
        }
    }

    // The unused edge at `here` that turns furthest to the left, so loops that touch stay apart.
    int Take(int here, int from, std::vector<int> &end) {
        int best = first_[here];
        if (from >= 0 && end[here] - first_[here] > 1) {
            const P2 in{flat_[here].x - flat_[from].x, flat_[here].y - flat_[from].y};
            double most = -10;
            for (int i = first_[here]; i < end[here]; i++) {
                const P2 out{flat_[next_[i]].x - flat_[here].x, flat_[next_[i]].y - flat_[here].y};
                const double turn = std::atan2(in.x * out.y - in.y * out.x, in.x * out.x + in.y * out.y);
                if (turn > most) {
                    most = turn;
                    best = i;
                }
            }
        }
        const int to = next_[best];
        next_[best] = next_[--end[here]];
        return to;
    }

    [[nodiscard]] bool Inside(const Loop &loop, P2 q) const {
        bool in = false;
        for (std::size_t i = 0, j = loop.p.size() - 1; i < loop.p.size(); j = i++) {
            const P2 a = flat_[loop.p[i]];
            const P2 b = flat_[loop.p[j]];
            if ((a.y > q.y) != (b.y > q.y) && q.x < (b.x - a.x) * (q.y - a.y) / (b.y - a.y) + a.x) {
                in = !in;
            }
        }
        return in;
    }

    void Group(bool cover) {
        for (Loop &hole : loops_) {
            if (hole.area >= 0) {
                continue;
            }
            for (std::size_t i = 0; i < loops_.size(); i++) {
                const Loop &o = loops_[i];
                if (o.area > -hole.area && (hole.outer < 0 || o.area < loops_[hole.outer].area) &&
                    Inside(o, flat_[hole.p[0]])) {
                    hole.outer = static_cast<int>(i);
                }
            }
        }
        std::vector<int> ring;
        for (std::size_t i = 0; i < loops_.size(); i++) {
            if (loops_[i].outer >= 0) {
                continue;
            }
            loops_[i].region = regions;
            ring = loops_[i].p;
            std::vector<int> holes;
            for (std::size_t j = 0; j < loops_.size(); j++) {
                if (loops_[j].outer == static_cast<int>(i)) {
                    holes.push_back(static_cast<int>(j));
                }
            }
            areas.push_back(loops_[i].area);
            outer.push_back(std::fabs(loops_[i].area));
            for (const int p : ring) {
                regionOf[p] = regions;
            }
            for (const int h : holes) {
                areas.back() += loops_[h].area;
                for (const int p : loops_[h].p) {
                    regionOf[p] = regions;
                }
            }
            if (!cover) {
                regions++;
                continue;
            }
            for (const int h : holes) { // its rightmost point leads
                auto &p = loops_[h].p;
                std::rotate(p.begin(),
                            std::max_element(p.begin(), p.end(),
                                             [&](int a, int b) { return flat_[a].x < flat_[b].x; }),
                            p.end());
            }
            std::sort(holes.begin(), holes.end(), [&](int a, int b) {
                return flat_[loops_[a].p[0]].x > flat_[loops_[b].p[0]].x;
            });
            for (const int h : holes) {
                Bridge(ring, loops_[h].p);
            }
            Clip(ring, loops_[i].area < 0);
            regions++;
        }
    }

    // Joins a hole to the ring by an edge there and back.
    void Bridge(std::vector<int> &ring, const std::vector<int> &hole) const {
        const P2 m = flat_[hole[0]];
        const std::size_t n = ring.size();
        std::size_t best = n;
        double bx = std::numeric_limits<double>::max();
        for (std::size_t i = 0; i < n; i++) { // the edge hit by a ray to the right
            const std::size_t j = (i + 1) % n;
            const P2 a = flat_[ring[i]];
            const P2 b = flat_[ring[j]];
            if (a.y <= m.y && b.y >= m.y && a.y != b.y) {
                const double x = a.x + (b.x - a.x) * (m.y - a.y) / (b.y - a.y);
                if (x >= m.x && x < bx) {
                    bx = x;
                    best = a.x > b.x ? i : j;
                }
            }
        }
        if (best == n) {
            double near = std::numeric_limits<double>::max();
            for (std::size_t i = 0; i < n; i++) {
                const P2 a = flat_[ring[i]];
                const double d = (a.x - m.x) * (a.x - m.x) + (a.y - m.y) * (a.y - m.y);
                if (d < near) {
                    near = d;
                    best = i;
                }
            }
        } else { // a point inside the triangle hole - hit - end would block the view: take it
            const P2 hit{bx, m.y};
            const P2 end = flat_[ring[best]];
            double low = std::numeric_limits<double>::max();
            const std::size_t first = best;
            for (std::size_t i = 0; i < n; i++) {
                const P2 q = flat_[ring[i]];
                if (i == first || q.x < m.x) {
                    continue;
                }
                const bool up = end.y > m.y;
                const double s1 = up ? Area2(m, hit, q) : Area2(hit, m, q);
                const double s2 = up ? Area2(hit, end, q) : Area2(end, hit, q);
                const double s3 = up ? Area2(end, m, q) : Area2(m, end, q);
                if (s1 >= 0 && s2 >= 0 && s3 >= 0) {
                    const double slope = std::fabs(q.y - m.y) / std::max(q.x - m.x, 1e-300);
                    if (slope < low && Reflex(ring, i)) {
                        low = slope;
                        best = i;
                    }
                }
            }
        }
        std::vector<int> joined;
        joined.reserve(n + hole.size() + 2);
        joined.insert(joined.end(), ring.begin(), ring.begin() + static_cast<std::ptrdiff_t>(best) + 1);
        joined.insert(joined.end(), hole.begin(), hole.end());
        joined.push_back(hole[0]);
        joined.insert(joined.end(), ring.begin() + static_cast<std::ptrdiff_t>(best), ring.end());
        ring.swap(joined);
    }
    [[nodiscard]] bool Reflex(const std::vector<int> &ring, std::size_t i) const {
        const std::size_t n = ring.size();
        return Area2(flat_[ring[(i + n - 1) % n]], flat_[ring[i]], flat_[ring[(i + 1) % n]]) <= 0;
    }

    void Clip(const std::vector<int> &ring, bool clockwise) {
        int left = static_cast<int>(ring.size());
        const double sign = clockwise ? -1 : 1;
        prev_.resize(left);
        after_.resize(left);
        for (int i = 0; i < left; i++) {
            prev_[i] = i ? i - 1 : left - 1;
            after_[i] = i + 1 < left ? i + 1 : 0;
        }
        const auto area = [&](int i) {
            return sign * Area2(flat_[ring[prev_[i]]], flat_[ring[i]], flat_[ring[after_[i]]]);
        };
        reflex_.clear();
        for (int i = 0; i < left; i++) {
            if (area(i) <= 0) {
                reflex_.push_back(i);
            }
        }
        const auto ear = [&](int i) {
            const P2 a = flat_[ring[prev_[i]]];
            const P2 b = flat_[ring[i]];
            const P2 c = flat_[ring[after_[i]]];
            if (sign * Area2(a, b, c) <= 0) {
                return false;
            }
            for (const int r : reflex_) {
                const int k = ring[r];
                if (k == ring[prev_[i]] || k == ring[i] || k == ring[after_[i]]) {
                    continue;
                }
                const P2 q = flat_[k];
                if (sign * Area2(a, b, q) >= 0 && sign * Area2(b, c, q) >= 0 && sign * Area2(c, a, q) >= 0) {
                    return false;
                }
            }
            return true;
        };
        int i = 0;
        int misses = 0;
        while (left > 3) {
            if (!ear(i) && misses < left) {
                misses++;
                i = after_[i];
                continue;
            }
            if (misses >= left) { // no ear in a tangled ring: the widest corner goes
                int best = i;
                double most = area(i);
                for (int j = after_[i], n = 1; n < left; j = after_[j], n++) {
                    if (area(j) > most) {
                        most = area(j);
                        best = j;
                    }
                }
                i = best;
            }
            Emit(ring[prev_[i]], ring[i], ring[after_[i]]);
            const int p = prev_[i];
            const int q = after_[i];
            after_[p] = q;
            prev_[q] = p;
            left--;
            misses = 0;
            std::erase_if(reflex_, [&](int r) { return r == i || ((r == p || r == q) && area(r) > 0); });
            i = after_[q]; // skipping one keeps the triangles from forming a fan
        }
        Emit(ring[prev_[i]], ring[i], ring[after_[i]]);
    }
    void Emit(int a, int b, int c) {
        if (a != b && b != c && c != a) { // two equal corners cancel out
            triangles.push_back({a, b, c, regions});
        }
    }

    V u_{}, v_{}, origin_{};
    std::vector<P2> flat_;
    std::vector<Loop> loops_;
    std::vector<int> first_, next_, prev_, after_, reflex_;
};

// ------------------------------------------------------------------ making the input closed
struct Tri {
    std::array<int, 3> v;
    int source;                 // input triangle, kFilled, or a joint (see JointSource)
    std::array<Weights, 3> w;   // where the corners lie on it
};

constexpr int kFilled = -1;
// Triangles that close a joint carry its number, the same on both sides.
constexpr int JointSource(int joint) { return -2 - joint; }

struct Solid {
    std::vector<V> points;
    std::vector<Tri> tris;
    double size = 0;
};

// Calls f(first, last) for the half edges of each edge; a half edge is triangle * 3 + corner.
class Edges {
  public:
    Edges(const std::vector<Tri> &tris, std::size_t points) : tris_(tris), start_(points + 1) {
        for (const Tri &t : tris) {
            for (int k = 0; k < 3; k++) {
                start_[std::min(t.v[k], t.v[(k + 1) % 3]) + 1]++;
            }
        }
        for (std::size_t i = 0; i < points; i++) {
            start_[i + 1] += start_[i];
        }
        half_.resize(tris.size() * 3);
        std::vector<int> fill(start_.begin(), start_.end() - 1);
        for (std::size_t t = 0; t < tris.size(); t++) {
            for (int k = 0; k < 3; k++) {
                const int a = tris[t].v[k];
                const int b = tris[t].v[(k + 1) % 3];
                half_[fill[std::min(a, b)]++] = {std::max(a, b), static_cast<int>(t) * 3 + k};
            }
        }
        for (std::size_t i = 0; i < points; i++) {
            std::sort(half_.begin() + start_[i], half_.begin() + start_[i + 1]);
        }
    }
    template <typename F> void Each(F f) const {
        for (std::size_t p = 0; p + 1 < start_.size(); p++) {
            for (int i = start_[p]; i < start_[p + 1];) {
                int j = i + 1;
                while (j < start_[p + 1] && half_[j].first == half_[i].first) {
                    j++;
                }
                f(&half_[i], &half_[i] + (j - i));
                i = j;
            }
        }
    }
    // +1 when the half edge runs from the lower to the higher point.
    [[nodiscard]] int Way(int half) const {
        const Tri &t = tris_[half / 3];
        return t.v[half % 3] < t.v[(half % 3 + 1) % 3] ? 1 : -1;
    }

  private:
    const std::vector<Tri> &tris_;
    std::vector<int> start_;
    std::vector<std::pair<int, int>> half_;
};

inline void Flip(Tri &t) {
    std::swap(t.v[1], t.v[2]);
    std::swap(t.w[1], t.w[2]);
}

inline double SolidAngles(const Solid &s, const std::vector<int> &tris, V q) {
    double sum = 0;
    for (const int t : tris) {
        const V a = s.points[s.tris[t].v[0]] - q;
        const V b = s.points[s.tris[t].v[1]] - q;
        const V c = s.points[s.tris[t].v[2]] - q;
        const double la = Length(a);
        const double lb = Length(b);
        const double lc = Length(c);
        sum += 2 * std::atan2(Dot(a, Cross(b, c)),
                              la * lb * lc + Dot(a, b) * lc + Dot(b, c) * la + Dot(c, a) * lb);
    }
    return sum / (4 * 3.14159265358979323846);
}

template <typename F> void Parallel(std::size_t n, int threads, F work) {
    std::atomic<std::size_t> next{0};
    const auto run = [&] {
        for (std::size_t i = next.fetch_add(1, std::memory_order_relaxed); i < n;
             i = next.fetch_add(1, std::memory_order_relaxed)) {
            work(i);
        }
    };
    std::vector<std::thread> pool;
    for (std::size_t i = 1; i < std::min<std::size_t>(threads, n); i++) {
        pool.emplace_back(run);
    }
    run();
    for (std::thread &t : pool) {
        t.join();
    }
}

// The point where an edge crosses a plane, the same whichever way the edge runs.
inline V Cut(V a, V b, V n, double d, double &t) {
    const bool swap = b < a;
    if (swap) {
        std::swap(a, b);
    }
    const double da = Dot(a, n) - d;
    const double db = Dot(b, n) - d;
    const double f = da / (da - db);
    t = swap ? 1 - f : f;
    const V p = a + (b - a) * f;
    return {p.x + 0.0, p.y + 0.0, p.z + 0.0};
}

} // namespace CPH::Cutting
