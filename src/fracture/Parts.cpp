#include "fracture/Parts.hpp"

#include <iterator>

namespace CPH::Cutting {
namespace {

// Where a plane cuts a solid: loops of segments, grouped into regions (an outline and its holes).
struct Section {
    std::vector<int> tris;       // triangles that cross the plane
    std::vector<int> region;     // of each, -1 for specks
    std::vector<V> points;
    std::vector<std::pair<int, int>> edges; // of points; equal for a triangle that only touches
    Filler filler;

    void Make(const Solid &s, const std::vector<int> &candidates, V n, double d, bool cover) {
        tris.clear();
        edges.clear();
        std::vector<std::pair<int, int>> real;
        PointIndex index(candidates.size());
        for (const int t : candidates) {
            const auto &v = s.tris[t].v;
            bool o[3];
            for (int k = 0; k < 3; k++) {
                o[k] = Dot(s.points[v[k]], n) - d > 0;
            }
            if (o[0] == o[1] && o[1] == o[2]) {
                continue;
            }
            int leave = 0;
            int enter = 0;
            for (int k = 0; k < 3; k++) {
                const int l = (k + 1) % 3;
                if (o[k] != o[l]) {
                    double f = 0;
                    (o[l] ? leave : enter) = index(Cut(s.points[v[k]], s.points[v[l]], n, d, f));
                }
            }
            tris.push_back(t);
            edges.emplace_back(enter, leave);
            if (enter != leave) {
                real.emplace_back(enter, leave);
            }
        }
        points = std::move(index.points);
        filler.Fill(points, real, n, cover);
        region.resize(tris.size());
        for (std::size_t i = 0; i < tris.size(); i++) {
            region[i] = filler.regionOf[edges[i].first];
        }
    }
    // The region whose outline comes closest to q.
    [[nodiscard]] int Nearest(V q, double &distance) const {
        int best = -1;
        distance = std::numeric_limits<double>::max();
        for (std::size_t i = 0; i < edges.size(); i++) {
            if (region[i] < 0) {
                continue;
            }
            const V a = points[edges[i].first];
            const V b = points[edges[i].second] - a;
            const double l = Dot(b, b);
            const double t = l > 0 ? std::clamp(Dot(q - a, b) / l, 0.0, 1.0) : 0;
            const V e = a + b * t - q;
            if (const double x = Dot(e, e); x < distance) {
                distance = x;
                best = region[i];
            }
        }
        distance = std::sqrt(distance);
        return best;
    }
};

struct Arc { // one region of one slice, joining the slab below to the slab above
    int slice, below, above;
    double area;
    V at;      // a point of its outline
    V middle;  // of its outline
    bool ring; // mostly hole
};
struct Slab {
    double below = 0, above = 0, height = 0;
    [[nodiscard]] double Area() const { return std::max(below, above); }
};
// A solid cut into slabs along one direction.
struct Sweep {
    V n;
    std::vector<double> offset;
    std::vector<Arc> arcs;
    std::vector<Slab> slabs;
    std::vector<int> sample; // slab of each sample
    std::vector<int> in, inside; // triangles in layer k: inside[in[k] .. in[k + 1])
    std::vector<Section> sections; // per slice
};
struct Sample {
    int tri;
    V p;
};
struct Joint {
    V n;
    double offset, limit; // the cut may move from the one towards the other
    double area;
    V at, middle;
};
struct Candidate {
    std::vector<Joint> joints;
    std::vector<char> samples;
    int count;
    double score;
};

constexpr int kSlices = 40;
constexpr std::size_t kLooks = 64;
constexpr double kWider = 2.2;  // what lies behind a joint, in this sweep
constexpr double kLonger = 0.55; // than wide: a part is no mere bump
constexpr double kDeeper = 2.0; // and in every other direction
constexpr double kStep = 1.25;  // the same where the section widens at once

std::vector<double> Offsets(const Solid &s, V n) {
    double lo = std::numeric_limits<double>::max();
    double hi = std::numeric_limits<double>::lowest();
    for (const V p : s.points) {
        lo = std::min(lo, Dot(p, n));
        hi = std::max(hi, Dot(p, n));
    }
    const double size = hi - lo;
    // Flat faces across the direction: a slice goes between each two levels, so that a thin
    // board is not missed.
    std::vector<std::pair<double, double>> flat;
    double total = 0;
    for (const Tri &t : s.tris) {
        const V a = s.points[t.v[0]];
        const V c = Cross(s.points[t.v[1]] - a, s.points[t.v[2]] - a);
        const double l = Length(c);
        total += l;
        if (std::fabs(Dot(c, n)) > 0.999 * l && l > 0) {
            flat.emplace_back(Dot(a, n), l);
        }
    }
    std::sort(flat.begin(), flat.end());
    std::vector<double> levels;
    for (std::size_t i = 0; i < flat.size();) {
        double sum = 0;
        std::size_t j = i;
        for (; j < flat.size() && flat[j].first - flat[i].first < 1e-3 * size; j++) {
            sum += flat[j].second;
        }
        if (sum > 2e-3 * total) {
            levels.push_back((flat[i].first + flat[j - 1].first) * 0.5);
        }
        i = j;
    }
    std::vector<double> out;
    for (int i = 0; i < kSlices; i++) {
        double x = lo + size * (i + 0.5 + 0.0137) / kSlices;
        for (const double l : levels) {
            if (std::fabs(x - l) < 2e-3 * size) {
                x = l + (x < l ? -2e-3 : 2e-3) * size;
            }
        }
        out.push_back(x);
    }
    if (levels.size() < 60) {
        for (std::size_t i = 1; i < levels.size(); i++) {
            const double a = levels[i - 1];
            const double b = levels[i];
            if (std::none_of(out.begin(), out.end(), [&](double x) { return x > a && x < b; })) {
                out.push_back(a + (b - a) * 0.4937);
            }
        }
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

Sweep MakeSweep(const Solid &s, const Edges &edges, V n, const std::vector<Sample> &samples) {
    Sweep w;
    w.n = n;
    w.offset = Offsets(s, n);
    const int slices = static_cast<int>(w.offset.size());
    std::vector<int> slab(s.points.size());
    for (std::size_t i = 0; i < s.points.size(); i++) { // slices below the point
        const double x = Dot(s.points[i], n);
        int k = static_cast<int>(std::lower_bound(w.offset.begin(), w.offset.end(), x) - w.offset.begin());
        while (k < slices && x - w.offset[k] > 0) {
            k++;
        }
        while (k > 0 && !(x - w.offset[k - 1] > 0)) {
            k--;
        }
        slab[i] = k;
    }
    const std::size_t count = s.tris.size();
    std::vector<int> low(count);
    std::vector<int> start(count + 1, 0);
    std::vector<int> cross(slices + 1, 0);
    for (std::size_t t = 0; t < count; t++) {
        const auto &v = s.tris[t].v;
        low[t] = std::min({slab[v[0]], slab[v[1]], slab[v[2]]});
        const int high = std::max({slab[v[0]], slab[v[1]], slab[v[2]]});
        start[t + 1] = start[t] + high - low[t] + 1;
        for (int k = low[t]; k < high; k++) {
            cross[k + 1]++;
        }
    }
    for (int k = 0; k < slices; k++) {
        cross[k + 1] += cross[k];
    }
    std::vector<int> crossing(cross[slices]);
    {
        std::vector<int> fill(cross.begin(), cross.end() - 1);
        for (std::size_t t = 0; t < count; t++) {
            for (int k = low[t]; k + 1 < low[t] + start[t + 1] - start[t]; k++) {
                crossing[fill[k]++] = static_cast<int>(t);
            }
        }
    }
    Sets sets(start[count]);
    edges.Each([&](const auto *a, const auto *b) {
        const int t = a->second / 3;
        const int p = slab[s.tris[t].v[a->second % 3]];
        const int q = slab[s.tris[t].v[(a->second % 3 + 1) % 3]];
        for (const auto *e = a + 1; e != b; e++) {
            const int u = e->second / 3;
            for (int k = std::min(p, q); k <= std::max(p, q); k++) {
                sets.Join(start[t] + k - low[t], start[u] + k - low[u]);
            }
        }
    });
    struct Raw {
        int slice, entry;
        double area;
        V at, middle;
        double length;
        bool ring;
    };
    std::vector<Raw> raw;
    w.sections.resize(slices);
    std::vector<int> candidates;
    std::vector<int> first;
    std::vector<int> of;
    for (int k = 0; k < slices; k++) {
        candidates.assign(crossing.begin() + cross[k], crossing.begin() + cross[k + 1]);
        Section &section = w.sections[k];
        section.Make(s, candidates, n, w.offset[k], false);
        first.assign(section.filler.regions, -1);
        of.assign(section.filler.regions, -1);
        for (std::size_t i = 0; i < section.tris.size(); i++) {
            const int t = section.tris[i];
            const int e = start[t] + k - low[t];
            if (section.region[i] < 0) {
                sets.Join(e, e + 1);
                continue;
            }
            int &f = first[section.region[i]];
            const V a = section.points[section.edges[i].first];
            const V b = section.points[section.edges[i].second];
            if (f < 0) {
                f = e;
                of[section.region[i]] = static_cast<int>(raw.size());
                const auto &g = section.filler;
                raw.push_back({k, e, std::fabs(g.areas[section.region[i]]), a, {0, 0, 0}, 0,
                               g.outer[section.region[i]] > 2.5 * std::fabs(g.areas[section.region[i]])});
            } else {
                sets.Join(f, e);
                sets.Join(f + 1, e + 1);
            }
            Raw &r = raw[of[section.region[i]]];
            const double l = Length(b - a);
            r.middle = r.middle + (a + b) * (0.5 * l);
            r.length += l;
        }
    }
    std::vector<int> number(start[count], -1);
    const auto node = [&](int entry, int k) {
        int &i = number[sets.Find(entry)];
        if (i < 0) {
            i = static_cast<int>(w.slabs.size());
            const double a = k > 0 ? w.offset[k - 1] : w.offset[0] - (w.offset[1] - w.offset[0]);
            const double b = k < slices ? w.offset[k] : w.offset[slices - 1] + (w.offset[1] - w.offset[0]);
            w.slabs.push_back({0, 0, b - a});
        }
        return i;
    };
    for (const Raw &r : raw) {
        const Arc a{r.slice, node(r.entry, r.slice), node(r.entry + 1, r.slice + 1), r.area, r.at,
                    r.length > 0 ? r.middle * (1 / r.length) : r.at, r.ring};
        w.slabs[a.below].above += a.area;
        w.slabs[a.above].below += a.area;
        w.arcs.push_back(a);
    }
    w.sample.resize(samples.size());
    for (std::size_t i = 0; i < samples.size(); i++) {
        const int t = samples[i].tri;
        const double x = Dot(samples[i].p, n);
        const int k = static_cast<int>(std::lower_bound(w.offset.begin(), w.offset.end(), x) - w.offset.begin());
        const int c = std::clamp(k, low[t], low[t] + start[t + 1] - start[t] - 1);
        w.sample[i] = node(start[t] + c - low[t], c);
    }
    w.in.assign(slices + 2, 0);
    for (std::size_t t = 0; t < count; t++) {
        for (int k = 0; k < start[t + 1] - start[t]; k++) {
            w.in[low[t] + k + 1]++;
        }
    }
    for (int k = 0; k <= slices; k++) {
        w.in[k + 1] += w.in[k];
    }
    w.inside.resize(start[count]);
    std::vector<int> fill(w.in.begin(), w.in.end() - 1);
    for (std::size_t t = 0; t < count; t++) {
        for (int k = 0; k < start[t + 1] - start[t]; k++) {
            w.inside[fill[low[t] + k]++] = static_cast<int>(t);
        }
    }
    return w;
}

// Moves a joint towards the thick side as far as its section stays the same. True when the
// section widens at once there and is not the wall around a hollow.
bool Settle(const Solid &s, const Sweep &w, int layer, Joint &j) {
    const std::vector<int> near(w.inside.begin() + w.in[layer], w.inside.begin() + w.in[layer + 1]);
    Section section;
    double good = j.offset;
    double bad = j.limit;
    double beyond = 0;
    bool ring = false;
    V at = j.at;
    for (int i = 0; i < 9; i++) {
        const double x = i ? (good + bad) * 0.5 : bad;
        section.Make(s, near, j.n, x, false);
        double distance = 0;
        const int r = section.Nearest(j.at + j.n * (x - j.offset), distance);
        const double area = r < 0 ? 0 : std::fabs(section.filler.areas[r]);
        if (area > 0.5 * j.area && area <= 1.15 * j.area) {
            good = x;
            ring = section.filler.outer[r] > 2.5 * area;
            for (std::size_t e = 0; e < section.edges.size(); e++) {
                if (section.region[e] == r) {
                    at = section.points[section.edges[e].first];
                    break;
                }
            }
            if (i == 0) {
                break;
            }
        } else {
            bad = x;
            beyond = area;
        }
    }
    j.at = at;
    j.middle = j.middle + j.n * (good - j.offset);
    j.offset = good;
    return beyond >= kWider * j.area && !ring;
}

// The smallest section, in any direction, through points just behind a joint. A pipe that
// bends is no thicker there than the limb itself.
double Depth(const std::vector<Sweep> &sweeps, const Joint &j) {
    const double way = j.limit > j.offset ? 1 : -1;
    double best = 0;
    for (const double f : {0.12, 0.3, 0.5, 0.75}) {
        const V q = j.middle + j.n * (way * f * std::sqrt(j.area));
        double least = std::numeric_limits<double>::max();
        for (std::size_t d = 0; d < sweeps.size() && least > best; d++) {
            const Sweep &w = sweeps[d];
            const double x = Dot(q, w.n);
            std::size_t k = std::lower_bound(w.offset.begin(), w.offset.end(), x) - w.offset.begin();
            if (k == w.offset.size() || (k > 0 && x - w.offset[k - 1] < w.offset[k] - x)) {
                k--;
            }
            const Filler &filler = w.sections[k].filler;
            const int r = filler.At(q);
            least = std::min(least, r < 0 ? 0 : std::fabs(filler.areas[r]));
        }
        best = std::max(best, least);
    }
    return best;
}

// Groups of slabs that hang on the rest by sections much smaller than what lies behind them.
void FindCandidates(const Solid &solid, const std::vector<Sweep> &sweeps, std::size_t which, double smallest,
                    std::vector<Candidate> &out) {
    const Sweep &w = sweeps[which];
    const std::size_t nodes = w.slabs.size();
    std::vector<std::vector<int>> up(nodes);
    std::vector<std::vector<int>> down(nodes);
    for (std::size_t a = 0; a < w.arcs.size(); a++) {
        up[w.arcs[a].below].push_back(static_cast<int>(a));
        down[w.arcs[a].above].push_back(static_cast<int>(a));
    }
    const std::size_t count = w.arcs.size();
    // How the section changes over a distance of up to the width of the limb: it must stay
    // about the same to one side and grow to the other. A cone or a ball fails the first.
    std::vector<int> ahead;
    std::vector<int> behind;
    std::vector<int> swap;
    const auto level = [&](std::vector<int> &front, bool upwards, double &reached) {
        double sum = 0;
        swap.clear();
        for (const int n : front) {
            for (const int a : upwards ? up[n] : down[n]) {
                sum += w.arcs[a].area;
                reached = w.offset[w.arcs[a].slice];
                const int m = upwards ? w.arcs[a].above : w.arcs[a].below;
                if (std::find(swap.begin(), swap.end(), m) == swap.end()) {
                    swap.push_back(m);
                }
            }
        }
        front.swap(swap);
        return sum;
    };
    std::vector<char> wide[2] = {std::vector<char>(count, 0), std::vector<char>(count, 0)};
    for (std::size_t i = 0; i < count; i++) {
        const Arc &a = w.arcs[i];
        const double here = w.offset[a.slice];
        for (int u = 0; u < 2; u++) {
            ahead.assign(1, u ? a.above : a.below);
            behind.assign(1, u ? a.below : a.above);
            const double width = std::sqrt(a.area);
            bool even = true;
            double y = here;
            for (int k = 0; k < 12 && even && (k == 0 || std::fabs(y - here) < 0.4 * width); k++) {
                even = level(behind, u == 0, y) >= 0.6 * a.area;
            }
            double more = w.slabs[ahead[0]].Area();
            double x = here;
            for (int k = 0; k < 8 && even && more < kWider * a.area &&
                            std::fabs(x - here) <= std::max(0.9 * width, 1.5 * w.slabs[a.above].height); k++) {
                more = level(ahead, u != 0, x);
            }
            wide[u][i] = even && more >= kWider * a.area;
        }
    }
    // A tangled mesh has thousands of such places: only the largest get a closer look.
    std::vector<std::size_t> look;
    for (std::size_t i = 0; i < count; i++) {
        if (wide[0][i] || wide[1][i]) {
            look.push_back(i);
        }
    }
    if (look.size() > kLooks) {
        std::stable_sort(look.begin(), look.end(),
                         [&](std::size_t a, std::size_t b) { return w.arcs[a].area > w.arcs[b].area; });
        look.resize(kLooks);
    }
    std::vector<char> cut(count, 0);
    std::vector<Joint> joint(count);
    for (const std::size_t i : look) {
        const Arc &a = w.arcs[i];
        for (int u = 0; u < 2 && !cut[i]; u++) {
            if (!wide[u][i]) {
                continue;
            }
            const int node = u ? a.above : a.below;
            const auto &next = u ? up[node] : down[node];
            const auto &same = u ? down[node] : up[node];
            if (next.size() == 1 && same.size() == 1 && wide[u][next[0]] &&
                w.arcs[next[0]].area <= 1.2 * a.area) {
                continue;
            }
            const int k = a.slice + (u ? 1 : -1);
            const double here = w.offset[a.slice];
            const double limit = k < 0                                         ? here - w.slabs[a.below].height
                                 : k >= static_cast<int>(w.offset.size()) ? here + w.slabs[a.above].height
                                                                               : w.offset[k];
            joint[i] = {w.n, here, limit, a.area, a.at, a.middle};
            const bool step = Settle(solid, w, a.slice + u, joint[i]);
            cut[i] = Depth(sweeps, joint[i]) >= (step ? kStep : kDeeper) * a.area;
            wide[u][i] = cut[i];
        }
    }
    Sets sets(nodes);
    for (std::size_t i = 0; i < count; i++) {
        if (!cut[i]) {
            sets.Join(w.arcs[i].below, w.arcs[i].above);
        }
    }
    struct Group {
        double volume = 0, area = 0, most = 0;
        std::vector<Joint> joints;
        bool ok = true;
    };
    std::vector<Group> groups(nodes);
    for (std::size_t i = 0; i < nodes; i++) {
        groups[sets.Find(static_cast<int>(i))].volume += w.slabs[i].Area() * w.slabs[i].height;
    }
    for (std::size_t i = 0; i < count; i++) {
        const Arc &a = w.arcs[i];
        if (!cut[i] || sets.Find(a.below) == sets.Find(a.above)) {
            continue;
        }
        for (int u = 0; u < 2; u++) { // the group on the thin side
            Group &g = groups[sets.Find(u ? a.below : a.above)];
            if (!wide[u][i]) {
                g.ok = false;
                continue;
            }
            g.joints.push_back(joint[i]);
            g.area += a.area;
            g.most = std::max(g.most, a.area);
        }
    }
    for (std::size_t i = 0; i < nodes; i++) {
        Group &g = groups[i];
        if (!g.ok || g.joints.empty() || g.joints.size() > 8 || g.volume < smallest ||
            g.volume < kLonger * g.area * std::sqrt(g.most)) {
            continue;
        }
        Candidate c{std::move(g.joints), std::vector<char>(w.sample.size(), 0), 0, 0};
        for (std::size_t j = 0; j < w.sample.size(); j++) {
            if (sets.Find(w.sample[j]) == static_cast<int>(i)) {
                c.samples[j] = 1;
                c.count++;
            }
        }
        // Thin joints first, and of about equal ones the larger part.
        c.score = std::pow(g.most, 1.375) / std::pow(g.volume, 0.25);
        if (c.count > 0 && c.count < static_cast<int>(w.sample.size())) {
            out.push_back(std::move(c));
        }
    }
}

// Whether the solid still widens behind the joint: once the blade and the grip are off, the
// two ends of a guard are no limbs any more.
bool Widens(const Solid &s, const Joint &j) {
    std::vector<int> all(s.tris.size());
    std::iota(all.begin(), all.end(), 0);
    const double way = j.limit > j.offset ? 1 : -1;
    Section section;
    for (const double f : {0.05, 0.15, 0.35, 0.6, 0.9}) {
        const V q = j.middle + j.n * (way * f * std::sqrt(j.area));
        section.Make(s, all, j.n, Dot(q, j.n), false);
        const int r = section.filler.At(q);
        if (r >= 0 && std::fabs(section.filler.areas[r]) >= 1.8 * j.area) {
            return true;
        }
    }
    return false;
}

// Cuts through the one region at the joint; the rest of the plane is left alone.
bool CutThrough(Solid &s, const Joint &j, int number) {
    std::vector<int> all(s.tris.size());
    std::iota(all.begin(), all.end(), 0);
    Section section;
    section.Make(s, all, j.n, j.offset, true);
    double distance = 0;
    const int r = section.Nearest(j.at, distance);
    if (r < 0 || std::fabs(section.filler.areas[r]) > 1.3 * j.area) {
        return false;
    }
    // Each side gets cut points of its own. A corner that lies in the plane is inside.
    std::vector<std::array<int, 2>> id(section.points.size(), {-1, -1});
    const auto point = [&](int local, bool outside) {
        int &i = id[local][outside];
        if (i < 0) {
            i = static_cast<int>(s.points.size());
            s.points.push_back(section.points[local]);
        }
        return i;
    };
    for (std::size_t i = 0; i < section.tris.size(); i++) {
        for (const int v : s.tris[section.tris[i]].v) {
            for (const int e : {section.edges[i].first, section.edges[i].second}) {
                if (section.points[e] == s.points[v]) {
                    id[e][Dot(s.points[v], j.n) - j.offset > 0] = v;
                }
            }
        }
    }
    std::vector<char> drop(s.tris.size(), 0);
    const auto add = [&](const Tri &t) {
        if (t.v[0] != t.v[1] && t.v[1] != t.v[2] && t.v[2] != t.v[0]) {
            s.tris.push_back(t);
        }
    };
    for (std::size_t i = 0; i < section.tris.size(); i++) {
        if (section.region[i] != r) {
            continue;
        }
        const Tri t = s.tris[section.tris[i]];
        drop[section.tris[i]] = 1;
        bool o[3];
        for (int k = 0; k < 3; k++) {
            o[k] = Dot(s.points[t.v[k]], j.n) - j.offset > 0;
        }
        const int k = o[0] == o[1] ? 2 : o[0] == o[2] ? 1 : 0; // alone on its side
        const int l = (k + 1) % 3;
        const int m = (k + 2) % 3;
        double f = 0;
        double g = 0;
        Cut(s.points[t.v[k]], s.points[t.v[l]], j.n, j.offset, f);
        Cut(s.points[t.v[m]], s.points[t.v[k]], j.n, j.offset, g);
        const auto mix = [](Weights a, Weights b, double x) {
            const auto y = static_cast<float>(x);
            return Weights{a.a + (b.a - a.a) * y, a.b + (b.b - a.b) * y, a.c + (b.c - a.c) * y};
        };
        const Weights wp = mix(t.w[k], t.w[l], f);
        const Weights wq = mix(t.w[m], t.w[k], g);
        // The corner is left over the edge k-l and entered over m-k when it lies inside.
        const int p = o[k] ? section.edges[i].first : section.edges[i].second;
        const int q = o[k] ? section.edges[i].second : section.edges[i].first;
        add({{t.v[k], point(p, o[k]), point(q, o[k])}, t.source, {t.w[k], wp, wq}});
        add({{point(p, !o[k]), t.v[l], t.v[m]}, t.source, {wp, t.w[l], t.w[m]}});
        add({{point(p, !o[k]), t.v[m], point(q, !o[k])}, t.source, {wp, t.w[m], wq}});
    }
    for (const auto &t : section.filler.triangles) {
        if (t.region == r) {
            add({{point(t.a, false), point(t.b, false), point(t.c, false)}, JointSource(number), {}});
            add({{point(t.a, true), point(t.c, true), point(t.b, true)}, JointSource(number), {}});
        }
    }
    drop.resize(s.tris.size(), 0);
    std::size_t n = 0;
    for (std::size_t i = 0; i < s.tris.size(); i++) {
        if (!drop[i]) {
            s.tris[n++] = s.tris[i];
        }
    }
    s.tris.resize(n);
    return true;
}

// No edge that bends inwards: a ball, a brick, a board. Nothing sticks out of those.
bool Convex(const Solid &s, const Edges &edges) {
    bool ok = true;
    const double most = 1e-4 * s.size;
    edges.Each([&](const auto *a, const auto *b) {
        ok = ok && b - a == 2;
        for (int k = 0; k < 2 && ok; k++) {
            const auto &v = s.tris[a[k].second / 3].v;
            const int far = s.tris[a[1 - k].second / 3].v[(a[1 - k].second % 3 + 2) % 3];
            const V n = Cross(s.points[v[1]] - s.points[v[0]], s.points[v[2]] - s.points[v[0]]);
            ok = Dot(s.points[far] - s.points[v[0]], n) <= most * Length(n);
        }
    });
    return ok;
}

// Directions to sweep: the axes, the diagonals of the faces and the main axes of the shape.
std::vector<V> Directions(const Solid &s) {
    std::vector<V> out;
    const double h = std::sqrt(0.5);
    for (const V v : {V{1, 0, 0}, V{0, 1, 0}, V{0, 0, 1}, V{h, h, 0}, V{h, -h, 0}, V{h, 0, h}, V{h, 0, -h},
                      V{0, h, h}, V{0, h, -h}}) {
        out.push_back(v);
    }
    V mean{0, 0, 0};
    double total = 0;
    std::vector<std::pair<V, double>> faces;
    for (const Tri &t : s.tris) {
        const V a = s.points[t.v[0]];
        const V b = s.points[t.v[1]];
        const V c = s.points[t.v[2]];
        const double area = Length(Cross(b - a, c - a));
        faces.push_back({(a + b + c) * (1.0 / 3), area});
        mean = mean + faces.back().first * area;
        total += area;
    }
    mean = mean * (1 / total);
    double m[3][3] = {};
    for (const auto &[p, area] : faces) {
        const V q = p - mean;
        const double c[3] = {q.x, q.y, q.z};
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                m[i][j] += c[i] * c[j] * area;
            }
        }
    }
    double e[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int sweep = 0; sweep < 12; sweep++) { // Jacobi
        for (int i = 0; i < 2; i++) {
            for (int j = i + 1; j < 3; j++) {
                if (std::fabs(m[i][j]) < 1e-300) {
                    continue;
                }
                const double x = 0.5 * std::atan2(2 * m[i][j], m[j][j] - m[i][i]);
                const double c = std::cos(x);
                const double d = std::sin(x);
                for (int k = 0; k < 3; k++) {
                    const double a = m[k][i];
                    const double b = m[k][j];
                    m[k][i] = c * a - d * b;
                    m[k][j] = d * a + c * b;
                }
                for (int k = 0; k < 3; k++) {
                    const double a = m[i][k];
                    const double b = m[j][k];
                    m[i][k] = c * a - d * b;
                    m[j][k] = d * a + c * b;
                    const double p = e[k][i];
                    const double q = e[k][j];
                    e[k][i] = c * p - d * q;
                    e[k][j] = d * p + c * q;
                }
            }
        }
    }
    for (int k = 0; k < 3; k++) {
        const V v{e[0][k], e[1][k], e[2][k]};
        const double l = Length(v);
        if (l > 0 && std::none_of(out.begin(), out.end(), [&](V o) { return std::fabs(Dot(o, v)) > 0.995 * l; })) {
            out.push_back(v * (1 / l));
        }
    }
    return out;
}

std::uint64_t Next(std::uint64_t &state) {
    state += 0x9e3779b97f4a7c15ULL;
    return Mix(state);
}
double Unit(std::uint64_t &state) { return static_cast<double>(Next(state) >> 11) * 0x1.0p-53; }

std::vector<Sample> Samples(const Solid &s, int count) {
    std::vector<double> sum(s.tris.size() + 1, 0);
    for (std::size_t t = 0; t < s.tris.size(); t++) {
        const auto &v = s.tris[t].v;
        sum[t + 1] = sum[t] + Length(Cross(s.points[v[1]] - s.points[v[0]], s.points[v[2]] - s.points[v[0]]));
    }
    std::vector<Sample> out;
    std::uint64_t random = 1;
    std::size_t t = 0;
    for (int i = 0; i < count; i++) {
        const double x = (i + 0.5) / count * sum.back();
        while (t + 1 < s.tris.size() && sum[t + 1] < x) {
            t++;
        }
        const double a = std::sqrt(Unit(random));
        const double b = Unit(random);
        const auto &v = s.tris[t].v;
        out.push_back({static_cast<int>(t), s.points[v[0]] * (1 - a) + s.points[v[1]] * (a * (1 - b)) +
                                                s.points[v[2]] * (a * b)});
    }
    return out;
}

} // namespace

double Volume(const Solid &s) {
    double sum = 0;
    const V o = s.points[s.tris[0].v[0]];
    for (const Tri &t : s.tris) {
        sum += Dot(s.points[t.v[0]] - o, Cross(s.points[t.v[1]] - o, s.points[t.v[2]] - o)) / 6;
    }
    return sum;
}

bool Balanced(const Solid &s) {
    bool ok = true;
    const Edges edges(s.tris, s.points.size());
    edges.Each([&](const auto *a, const auto *b) {
        int sum = 0;
        for (; a != b; a++) {
            sum += edges.Way(a->second);
        }
        ok = ok && sum == 0;
    });
    return ok;
}

std::vector<int> Groups(const Solid &s) {
    const std::size_t count = s.tris.size();
    Sets sets(count);
    const Edges edges(s.tris, s.points.size());
    edges.Each([&](const auto *a, const auto *b) {
        if (b - a == 2) {
            sets.Join(a[0].second / 3, a[1].second / 3);
        }
    });
    // Where more than two triangles meet, whatever is not closed by itself belongs together.
    std::vector<std::pair<int, int>> sums;
    bool again = true;
    while (again) {
        again = false;
        edges.Each([&](const auto *a, const auto *b) {
            if (b - a <= 2) {
                return;
            }
            sums.clear();
            for (; a != b; a++) {
                const int g = sets.Find(a->second / 3);
                const auto f = std::find_if(sums.begin(), sums.end(), [&](const auto &x) { return x.first == g; });
                if (f == sums.end()) {
                    sums.emplace_back(g, edges.Way(a->second));
                } else {
                    f->second += edges.Way(a->second);
                }
            }
            int open = -1;
            for (const auto &[g, sum] : sums) {
                if (sum != 0) {
                    if (open >= 0) {
                        sets.Join(open, g);
                        again = true;
                    }
                    open = g;
                }
            }
        });
    }
    std::vector<int> number(count, -1);
    std::vector<int> out(count);
    int groups = 0;
    for (std::size_t t = 0; t < count; t++) {
        int &n = number[sets.Find(static_cast<int>(t))];
        if (n < 0) {
            n = groups++;
        }
        out[t] = n;
    }
    return out;
}

std::vector<Solid> Separate(const Solid &s) {
    const std::vector<int> group = Groups(s);
    struct Info {
        std::vector<int> tris;
        double volume = 0;
        Box box;
        int way = 1, home = -1;
    };
    std::vector<Info> info(static_cast<std::size_t>(*std::max_element(group.begin(), group.end())) + 1);
    for (std::size_t t = 0; t < group.size(); t++) {
        info[group[t]].tris.push_back(static_cast<int>(t));
    }
    for (Info &i : info) {
        const V o = s.points[s.tris[i.tris[0]].v[0]];
        for (const int t : i.tris) {
            const auto &v = s.tris[t].v;
            i.volume += Dot(s.points[v[0]] - o, Cross(s.points[v[1]] - o, s.points[v[2]] - o)) / 6;
            for (const int k : v) {
                i.box.Add(s.points[k]);
            }
        }
    }
    // Outside is outside: a part that is inside out is turned, unless it is the wall of a
    // hollow, which then goes with the part around it.
    std::stable_sort(info.begin(), info.end(),
                     [](const Info &a, const Info &b) { return std::fabs(a.volume) > std::fabs(b.volume); });
    for (std::size_t i = 0; i < info.size() && info.size() < 5000; i++) {
        for (std::size_t j = i; j-- > 0;) {
            if (info[j].box.Contains(info[i].box) &&
                std::fabs(SolidAngles(s, info[j].tris, s.points[s.tris[info[i].tris[0]].v[0]])) > 0.5) {
                info[i].way = (info[i].volume < 0) == (info[j].volume < 0) ? info[j].way : -info[j].way;
                info[i].home = info[i].way < 0 ? static_cast<int>(j) : -1;
                break;
            }
        }
    }
    std::vector<Solid> out;
    std::vector<int> part(info.size());
    std::vector<int> id(s.points.size(), -1);
    std::vector<std::vector<int>> walls(info.size());
    for (std::size_t i = 0; i < info.size(); i++) {
        if (info[i].home >= 0) {
            walls[info[i].home].push_back(static_cast<int>(i));
        }
    }
    for (std::size_t i = 0; i < info.size(); i++) {
        if (info[i].home >= 0) {
            continue;
        }
        Solid p;
        p.size = s.size;
        std::vector<int> group{static_cast<int>(i)};
        group.insert(group.end(), walls[i].begin(), walls[i].end());
        std::vector<int> used;
        for (const int g : group) {
            for (const int t : info[g].tris) {
                Tri tri = s.tris[t];
                for (int &v : tri.v) {
                    if (id[v] < 0) {
                        id[v] = static_cast<int>(p.points.size());
                        p.points.push_back(s.points[v]);
                        used.push_back(v);
                    }
                    v = id[v];
                }
                if ((info[g].volume < 0) != (info[g].way < 0)) {
                    Flip(tri);
                }
                p.tris.push_back(tri);
            }
        }
        for (const int v : used) {
            id[v] = -1;
        }
        out.push_back(std::move(p));
    }
    return out;
}

int CutJoints(std::vector<Solid> &parts, double smallest, double least, int threads) {
    int joints = 0;
    std::vector<Solid> done;
    for (Solid &whole : parts) {
        const double volume = Volume(whole);
        if (volume < std::max(2 * smallest, least) || whole.tris.size() < 12) {
            done.push_back(std::move(whole));
            continue;
        }
        const Edges edges(whole.tris, whole.points.size());
        if (Convex(whole, edges)) {
            done.push_back(std::move(whole));
            continue;
        }
        const std::vector<V> directions = Directions(whole);
        const std::vector<Sample> samples = Samples(whole, 3000);
        std::vector<Sweep> sweeps(directions.size());
        Parallel(directions.size(), whole.tris.size() < 300 ? 2 : threads,
                 [&](std::size_t i) { sweeps[i] = MakeSweep(whole, edges, directions[i], samples); });
        std::vector<Candidate> candidates;
        std::vector<std::vector<Candidate>> found(sweeps.size());
        Parallel(sweeps.size(), whole.tris.size() < 300 ? 2 : threads,
                 [&](std::size_t i) { FindCandidates(whole, sweeps, i, smallest, found[i]); });
        for (auto &f : found) {
            std::move(f.begin(), f.end(), std::back_inserter(candidates));
        }
        std::stable_sort(candidates.begin(), candidates.end(),
                         [](const Candidate &a, const Candidate &b) { return a.score < b.score; });
        std::vector<Solid> now;
        now.push_back(whole);
        std::vector<const Candidate *> taken;
        for (const Candidate &c : candidates) {
            if (taken.size() >= 48) {
                break;
            }
            const bool clear = std::all_of(taken.begin(), taken.end(), [&](const Candidate *t) {
                int both = 0;
                for (std::size_t i = 0; i < c.samples.size(); i++) {
                    both += c.samples[i] & t->samples[i];
                }
                const int few = std::min(c.count, t->count);
                return both <= 0.02 * few || (both >= 0.9 * few && std::max(c.count, t->count) >= 1.8 * few);
            });
            if (!clear) {
                continue;
            }
            // The piece the joints are in now.
            int home = -1;
            double least = 1e-3 * now[0].size;
            const Joint &f = c.joints[0];
            for (std::size_t i = 0; i < now.size(); i++) {
                std::vector<int> all(now[i].tris.size());
                std::iota(all.begin(), all.end(), 0);
                Section section;
                section.Make(now[i], all, f.n, f.offset, false);
                double distance = 0;
                if (section.Nearest(f.at, distance) >= 0 && distance < least) {
                    least = distance;
                    home = static_cast<int>(i);
                }
            }
            if (home < 0) {
                continue;
            }
            Solid trial = now[home];
            int number = joints;
            bool ok = true;
            for (const Joint &j : c.joints) {
                ok = ok && Widens(now[home], j) && CutThrough(trial, j, number++);
            }
            if (!ok) {
                continue;
            }
            if (!Balanced(trial)) { // regions that touch each other
                continue;
            }
            std::vector<Solid> split = Separate(trial);
            double area = 0;
            double most = 0;
            for (const Joint &j : c.joints) {
                area += j.area;
                most = std::max(most, j.area);
            }
            const double enough = std::max(smallest, kLonger * area * std::sqrt(most));
            if (split.size() < 2 ||
                std::any_of(split.begin(), split.end(), [&](const Solid &p) { return Volume(p) < enough; })) {
                continue;
            }
            joints = number;
            taken.push_back(&c);
            now[home] = std::move(split[0]);
            for (std::size_t i = 1; i < split.size(); i++) {
                now.push_back(std::move(split[i]));
            }
        }
        for (Solid &p : now) {
            done.push_back(std::move(p));
        }
    }
    parts.swap(done);
    return joints;
}

std::vector<V> SpreadInside(const Solid &s, int count, std::uint64_t random) {
    // Random points in the filled sections of the solid along its longest side.
    Box box;
    for (const V p : s.points) {
        box.Add(p);
    }
    const V size = box.hi - box.lo;
    const V n = size.x >= size.y && size.x >= size.z ? V{1, 0, 0} : size.y >= size.z ? V{0, 1, 0} : V{0, 0, 1};
    const double lo = Dot(box.lo, n);
    const double step = Dot(size, n) / 32;
    struct Flat {
        V a, b, c;
        double sum;
    };
    std::vector<Flat> flats;
    double sum = 0;
    constexpr int slices = 32;
    const auto offset = [&](int k) { return lo + step * (k + 0.5037); };
    std::vector<std::vector<int>> cross(slices);
    for (std::size_t t = 0; t < s.tris.size(); t++) {
        const auto &v = s.tris[t].v;
        const double x = Dot(s.points[v[0]], n);
        const double y = Dot(s.points[v[1]], n);
        const double z = Dot(s.points[v[2]], n);
        const double high = std::max({x, y, z});
        if (!(step > 0)) {
            break;
        }
        for (int k = std::max(0, static_cast<int>((std::min({x, y, z}) - lo) / step - 1)); k < slices; k++) {
            if (offset(k) > high) {
                break;
            }
            cross[k].push_back(static_cast<int>(t));
        }
    }
    Section section;
    for (int k = 0; k < slices; k++) {
        section.Make(s, cross[k], n, offset(k), true);
        for (const auto &t : section.filler.triangles) {
            const V a = section.points[t.a];
            const V b = section.points[t.b];
            const V c = section.points[t.c];
            sum += Length(Cross(b - a, c - a));
            flats.push_back({a, b, c, sum});
        }
    }
    std::vector<V> cloud;
    const int many = std::clamp(count * 48, 256, 20000);
    for (int i = 0; i < many; i++) {
        if (flats.empty()) {
            cloud.push_back(s.points[Next(random) % s.points.size()]);
            continue;
        }
        const double x = Unit(random) * sum;
        const auto f = std::lower_bound(flats.begin(), flats.end() - 1, x,
                                        [](const Flat &a, double y) { return a.sum < y; });
        const double a = std::sqrt(Unit(random));
        const double b = Unit(random);
        cloud.push_back(f->a * (1 - a) + f->b * (a * (1 - b)) + f->c * (a * b) + n * (step * (Unit(random) - 0.5)));
    }
    // Far apart first, then two rounds of evening out: similar pieces, but not all alike.
    std::vector<V> seeds{cloud[0]};
    std::vector<double> near(cloud.size(), std::numeric_limits<double>::max());
    while (static_cast<int>(seeds.size()) < count) {
        double total = 0;
        for (std::size_t i = 0; i < cloud.size(); i++) {
            const V d = cloud[i] - seeds.back();
            near[i] = std::min(near[i], Dot(d, d));
            total += near[i];
        }
        double x = Unit(random) * total;
        std::size_t i = 0;
        while (i + 1 < cloud.size() && (x -= near[i]) > 0) {
            i++;
        }
        seeds.push_back(cloud[i]);
    }
    for (int round = 0; round < 2; round++) {
        std::vector<V> mean(seeds.size(), {0, 0, 0});
        std::vector<int> times(seeds.size(), 0);
        for (const V p : cloud) {
            std::size_t best = 0;
            double least = std::numeric_limits<double>::max();
            for (std::size_t i = 0; i < seeds.size(); i++) {
                const V d = p - seeds[i];
                if (const double x = Dot(d, d); x < least) {
                    least = x;
                    best = i;
                }
            }
            mean[best] = mean[best] + p;
            times[best]++;
        }
        for (std::size_t i = 0; i < seeds.size(); i++) {
            if (times[i]) {
                seeds[i] = mean[i] * (1.0 / times[i]);
            }
        }
    }
    return seeds;
}

} // namespace CPH::Cutting
