#include "fracture/Fracture.hpp"
#include "fracture/Parts.hpp"

// Making any input closed.

namespace CPH::Cutting {
namespace {

const char *Load(const FractureInput &in, Solid &s, std::vector<int> &point, std::vector<char> &open) {
    if (in.vertexCount == 0 || in.triangleCount == 0) {
        return "the mesh has no triangles";
    }
    if (in.vertexCount > 100'000'000 || in.triangleCount > 100'000'000 || in.seedCount > 5'000) {
        return "the mesh or the number of pieces is too large";
    }
    for (std::size_t i = 0; i < in.vertexCount * 3; i++) {
        if (!std::isfinite(in.vertices[i]) || std::fabs(in.vertices[i]) > 1e30) {
            return "a vertex is not a finite number";
        }
    }
    for (std::size_t i = 0; i < in.seedCount * 3; i++) {
        if (!std::isfinite(in.seeds[i]) || std::fabs(in.seeds[i]) > 1e30) {
            return "a seed is not a finite number";
        }
    }
    for (std::size_t i = 0; i < in.triangleCount * 3; i++) {
        if (in.triangles[i] < 0 || static_cast<std::size_t>(in.triangles[i]) >= in.vertexCount) {
            return "a triangle uses a vertex that does not exist";
        }
    }
    // Pieces of the mesh that are closed by themselves stay apart from what they touch.
    // Everything else is joined where points are equal.
    s.points.resize(in.vertexCount);
    point.resize(in.vertexCount);
    std::vector<Tri> raw(in.triangleCount);
    Sets islands(in.vertexCount);
    for (std::size_t i = 0; i < in.vertexCount; i++) {
        const double *p = in.vertices + i * 3;
        s.points[i] = {p[0] + 0.0, p[1] + 0.0, p[2] + 0.0};
    }
    for (std::size_t t = 0; t < in.triangleCount; t++) {
        const std::int32_t *v = in.triangles + t * 3;
        raw[t].v = {v[0], v[1], v[2]};
        islands.Join(v[0], v[1]);
        islands.Join(v[1], v[2]);
    }
    std::vector<char> loose(in.vertexCount, 0);
    {
        const Edges edges(raw, in.vertexCount);
        edges.Each([&](const auto *a, const auto *b) {
            int sum = 0;
            const int v = raw[a->second / 3].v[a->second % 3];
            for (const auto *e = a; e != b; e++) {
                sum += edges.Way(e->second);
            }
            if (sum != 0) {
                loose[islands.Find(v)] = 1;
            }
        });
    }
    open.resize(in.vertexCount);
    PointIndex index(in.vertexCount / 2);
    std::vector<int> first;
    for (std::size_t i = 0; i < in.vertexCount; i++) {
        point[i] = static_cast<int>(i);
        open[i] = loose[islands.Find(static_cast<int>(i))];
        if (open[i]) {
            const int n = index(s.points[i]);
            if (n == static_cast<int>(first.size())) {
                first.push_back(static_cast<int>(i));
            }
            point[i] = first[n];
        }
    }
    Box box;
    for (std::size_t i = 0; i < in.triangleCount * 3; i++) {
        box.Add(s.points[point[in.triangles[i]]]);
    }
    s.size = Length(box.hi - box.lo);
    return s.size > 0 ? nullptr : "the mesh has no size";
}

void BuildTriangles(const FractureInput &in, const std::vector<int> &point, Solid &s) {
    s.tris.clear();
    s.tris.reserve(in.triangleCount);
    std::vector<std::pair<std::uint64_t, int>> seen;
    seen.reserve(in.triangleCount);
    for (std::size_t t = 0; t < in.triangleCount; t++) {
        const std::array<int, 3> v{point[in.triangles[t * 3]], point[in.triangles[t * 3 + 1]],
                                   point[in.triangles[t * 3 + 2]]};
        if (v[0] == v[1] || v[1] == v[2] || v[2] == v[0]) {
            continue;
        }
        std::array<int, 3> k = v;
        std::sort(k.begin(), k.end());
        seen.emplace_back(Mix(static_cast<std::uint64_t>(k[0]) ^
                              Mix(static_cast<std::uint64_t>(k[1]) ^ Mix(static_cast<std::uint64_t>(k[2])))),
                          static_cast<int>(s.tris.size()));
        s.tris.push_back({v, static_cast<int>(t), kCorner});
    }
    // The same triangle twice, either way round, is one triangle.
    std::sort(seen.begin(), seen.end());
    std::vector<char> drop;
    const auto key = [&](int t) {
        std::array<int, 3> k = s.tris[t].v;
        std::sort(k.begin(), k.end());
        return k;
    };
    for (std::size_t i = 0; i < seen.size(); i++) {
        for (std::size_t j = i + 1; j < seen.size() && seen[j].first == seen[i].first; j++) {
            if (key(seen[i].second) == key(seen[j].second)) {
                drop.resize(s.tris.size());
                drop[seen[j].second] = 1;
            }
        }
    }
    if (!drop.empty()) {
        std::size_t n = 0;
        for (std::size_t i = 0; i < s.tris.size(); i++) {
            if (!drop[i]) {
                s.tris[n++] = s.tris[i];
            }
        }
        s.tris.resize(n);
    }
}

// Joins open points closer than `distance`: the lowest index of a group stays.
void Weld(const Solid &s, std::vector<int> &point, const std::vector<char> &open, double distance) {
    const double cell = distance * 2;
    std::vector<std::pair<std::uint64_t, int>> grid;
    Box box;
    for (const V p : s.points) {
        box.Add(p);
    }
    const auto key = [](std::int64_t x, std::int64_t y, std::int64_t z) {
        return Mix(static_cast<std::uint64_t>(x) ^
                   Mix(static_cast<std::uint64_t>(y) ^ Mix(static_cast<std::uint64_t>(z))));
    };
    const auto at = [&](double v, double lo) { return static_cast<std::int64_t>(std::floor((v - lo) / cell)); };
    for (std::size_t i = 0; i < s.points.size(); i++) {
        if (open[i] && point[i] == static_cast<int>(i)) {
            const V p = s.points[i];
            grid.emplace_back(key(at(p.x, box.lo.x), at(p.y, box.lo.y), at(p.z, box.lo.z)), static_cast<int>(i));
        }
    }
    std::sort(grid.begin(), grid.end());
    std::vector<int> to(s.points.size());
    std::iota(to.begin(), to.end(), 0);
    for (std::size_t i = 0; i < s.points.size(); i++) {
        if (!open[i] || point[i] != static_cast<int>(i)) {
            continue;
        }
        const V p = s.points[i];
        int best = static_cast<int>(i);
        std::array<std::uint64_t, 8> keys{};
        for (int c = 0; c < 8; c++) {
            keys[c] = key(at(p.x + (c & 1 ? distance : -distance), box.lo.x),
                          at(p.y + (c & 2 ? distance : -distance), box.lo.y),
                          at(p.z + (c & 4 ? distance : -distance), box.lo.z));
        }
        std::sort(keys.begin(), keys.end());
        const auto last = std::unique(keys.begin(), keys.end());
        for (auto k = keys.begin(); k != last; ++k) {
            for (auto g = std::lower_bound(grid.begin(), grid.end(), std::pair<std::uint64_t, int>{*k, 0});
                 g != grid.end() && g->first == *k && g->second < best; ++g) {
                const V d = s.points[g->second] - p;
                if (to[g->second] == g->second && Dot(d, d) <= distance * distance) {
                    best = g->second;
                }
            }
        }
        to[i] = best;
    }
    for (int &p : point) {
        p = to[p];
    }
}

// Turns connected triangles the same way round, as most of their area already is.
void Orient(Solid &s) {
    const std::size_t count = s.tris.size();
    const Edges edges(s.tris, s.points.size());
    std::vector<std::array<int, 3>> beside(count, {-1, -1, -1});
    bool turned = false;
    edges.Each([&](const auto *a, const auto *b) {
        if (b - a == 2) {
            const int p = a[0].second;
            const int q = a[1].second;
            const bool same = edges.Way(p) == edges.Way(q);
            turned = turned || same;
            beside[p / 3][p % 3] = q / 3 * 2 + same;
            beside[q / 3][q % 3] = p / 3 * 2 + same;
        }
    });
    if (!turned) {
        return;
    }
    std::vector<signed char> way(count, 0);
    std::vector<int> stack;
    std::vector<int> group;
    for (std::size_t first = 0; first < count; first++) {
        if (way[first] != 0) {
            continue;
        }
        double kept = 0;
        group.clear();
        stack.assign(1, static_cast<int>(first));
        way[first] = 1;
        while (!stack.empty()) {
            const int t = stack.back();
            stack.pop_back();
            group.push_back(t);
            const auto &v = s.tris[t].v;
            kept += way[t] * Length(Cross(s.points[v[1]] - s.points[v[0]], s.points[v[2]] - s.points[v[0]]));
            for (const int n : beside[t]) {
                if (n >= 0 && way[n / 2] == 0) {
                    way[n / 2] = static_cast<signed char>(n % 2 ? -way[t] : way[t]);
                    stack.push_back(n / 2);
                }
            }
        }
        for (const int t : group) {
            if ((way[t] < 0) == (kept >= 0)) {
                Flip(s.tris[t]);
            }
        }
    }
}

struct Rim { // an edge used more often one way than the other
    int half, times;
};

class Closer {
  public:
    Closer(Solid &s, double thickness) : s_(s), thickness_(thickness), normal_(s.points.size()), id_(s.points.size(), -1) {}

    // Covers every hole.
    void Fill(const std::vector<Rim> &rims) {
        const std::size_t count = s_.points.size();
        Sets holes(rims.size());
        std::vector<int> used;
        for (std::size_t i = 0; i < rims.size(); i++) {
            for (const int v : Ends(rims[i])) {
                if (id_[v] < 0) {
                    id_[v] = static_cast<int>(i);
                    used.push_back(v);
                } else {
                    holes.Join(id_[v], static_cast<int>(i));
                }
            }
        }
        Reset(used);
        std::vector<std::vector<int>> groups(rims.size());
        for (std::size_t i = 0; i < rims.size(); i++) {
            groups[holes.Find(static_cast<int>(i))].push_back(static_cast<int>(i));
        }
        for (const auto &group : groups) {
            std::vector<V> points;
            std::vector<std::pair<int, int>> edges;
            V n{0, 0, 0};
            const auto local = [&](int v) {
                if (id_[v] < 0) {
                    id_[v] = static_cast<int>(used.size());
                    used.push_back(v);
                    points.push_back(s_.points[v]);
                }
                return id_[v];
            };
            for (const int i : group) {
                const auto [from, to] = Ends(rims[i]);
                const int a = local(to);
                const int b = local(from);
                for (int k = 0; k < rims[i].times; k++) {
                    edges.emplace_back(a, b);
                    n = n + Cross(points[a] - points[0], points[b] - points[0]);
                }
            }
            const double l = Length(n);
            filler_.Fill(points, edges, l > 0 ? n * (1 / l) : V{0, 0, 1});
            for (const auto &t : filler_.triangles) {
                s_.tris.push_back({{used[t.a], used[t.b], used[t.c]}, kFilled, {}});
            }
            Reset(used);
        }
        id_.resize(count);
    }

    // Gives a surface a wall: the same triangles again behind it and a strip along the rim.
    void Wall(const std::vector<int> &tris, const std::vector<Rim> &rims) {
        std::vector<int> used;
        for (const int t : tris) {
            for (const int v : s_.tris[t].v) {
                normal_[v] = {0, 0, 0};
            }
        }
        for (const int t : tris) {
            const auto &v = s_.tris[t].v;
            for (int k = 0; k < 3; k++) {
                const V a = s_.points[v[(k + 1) % 3]] - s_.points[v[k]];
                const V b = s_.points[v[(k + 2) % 3]] - s_.points[v[k]];
                const V n = Cross(a, b);
                if (const double l = Length(n); l > 0) {
                    normal_[v[k]] = normal_[v[k]] + n * (std::atan2(l, Dot(a, b)) / l);
                }
            }
        }
        const auto back = [&](int v) {
            if (id_[v] < 0) {
                const double l = Length(normal_[v]);
                const V q = l > 1e-9 ? s_.points[v] - normal_[v] * (thickness_ / l) : s_.points[v];
                id_[v] = static_cast<int>(s_.points.size());
                s_.points.push_back({q.x + 0.0, q.y + 0.0, q.z + 0.0});
                used.push_back(v);
            }
            return id_[v];
        };
        for (const int t : tris) {
            Tri b = s_.tris[t];
            b.v = {back(b.v[0]), back(b.v[1]), back(b.v[2])};
            Flip(b);
            s_.tris.push_back(b);
        }
        for (const Rim &r : rims) {
            const Tri t = s_.tris[r.half / 3];
            const int k = r.half % 3;
            const int l = (k + 1) % 3;
            for (int n = 0; n < r.times; n++) {
                s_.tris.push_back({{t.v[l], t.v[k], back(t.v[k])}, t.source, {t.w[l], t.w[k], t.w[k]}});
                s_.tris.push_back({{t.v[l], back(t.v[k]), back(t.v[l])}, t.source, {t.w[l], t.w[k], t.w[l]}});
            }
        }
        Reset(used);
    }

  private:
    [[nodiscard]] std::array<int, 2> Ends(const Rim &r) const {
        const auto &v = s_.tris[r.half / 3].v;
        return {v[r.half % 3], v[(r.half % 3 + 1) % 3]};
    }
    void Reset(std::vector<int> &used) {
        for (const int v : used) {
            id_[v] = -1;
        }
        used.clear();
    }
    Solid &s_;
    double thickness_;
    std::vector<V> normal_;
    std::vector<int> id_;
    Filler filler_;
};

void Close(const FractureInput &in, Solid &s, FractureResult &out) {
    const std::vector<int> group = Groups(s);
    std::vector<std::vector<Rim>> rims;
    std::vector<std::vector<int>> tris;
    for (std::size_t t = 0; t < group.size(); t++) {
        if (group[t] >= static_cast<int>(tris.size())) {
            tris.resize(group[t] + 1);
        }
        tris[group[t]].push_back(static_cast<int>(t));
    }
    rims.resize(tris.size());
    {
        const Edges edges(s.tris, s.points.size());
        std::vector<int> done;
        edges.Each([&](const auto *a, const auto *b) {
            done.clear();
            for (const auto *e = a; e != b; e++) {
                const int g = group[e->second / 3];
                if (std::find(done.begin(), done.end(), g) != done.end()) {
                    continue;
                }
                done.push_back(g);
                int sum = 0;
                for (const auto *f = e; f != b; f++) {
                    sum += group[f->second / 3] == g ? edges.Way(f->second) : 0;
                }
                for (const auto *f = e; f != b && sum != 0; f++) {
                    if (group[f->second / 3] == g && edges.Way(f->second) == (sum > 0 ? 1 : -1)) {
                        rims[g].push_back({f->second, std::abs(sum)});
                        break;
                    }
                }
            }
        });
    }
    Closer closer(s, in.thickness > 0 ? std::min(in.thickness, s.size) : 0.02 * s.size);
    for (std::size_t g = 0; g < rims.size(); g++) {
        if (rims[g].empty()) {
            out.solidParts++;
            continue;
        }
        out.openParts++;
        if (in.fillHoles) {
            closer.Fill(rims[g]);
        } else {
            closer.Wall(tris[g], rims[g]);
        }
    }
}

} // namespace

const char *Prepare(const FractureInput &in, std::vector<Solid> &parts, FractureResult &out) {
    Solid solid;
    std::vector<int> point;
    std::vector<char> open;
    if (const char *error = Load(in, solid, point, open)) {
        return error;
    }
    BuildTriangles(in, point, solid);
    if (in.weld > 0 && !Balanced(solid)) {
        Weld(solid, point, open, std::clamp(in.weld, 1e-9, 0.1) * solid.size);
        BuildTriangles(in, point, solid);
    }
    if (solid.tris.empty()) {
        return "the mesh has no area";
    }
    Orient(solid);
    Close(in, solid, out);
    parts = Separate(solid);
    return nullptr;
}

} // namespace CPH::Cutting
