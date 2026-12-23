#include "fracture/Fracture.hpp"

#include "fracture/Geometry.hpp"
#include "fracture/Parts.hpp"

namespace CPH {
using namespace Cutting;
namespace {

// ------------------------------------------------------------------ cutting
struct EdgeV {
    V a, b;
};
struct Cap {
    int cell;
    V normal;
    std::vector<EdgeV> edges;
};
struct Piece {
    std::vector<V> points;
    std::vector<int> faceStart{0}, faceSource, corners;
    std::vector<Weights> weights;
    double volume = 0;
    V moment{0, 0, 0}; // volume times centre
    Box box;
    int part = 0;
};
struct Contact { // a region of a cut face
    int cell, piece;
    double area;
    V moment, normal, sample;
};
struct CutTriangle {
    int cell, piece;
    V a, b, c;
};
struct JointFace { // a face at a joint, on one side of it
    int joint, piece;
    V normal;
    std::vector<V> p;
    Box box;
};
struct CellResult {
    std::vector<Piece> pieces;
    std::vector<Contact> contacts;
    std::vector<CutTriangle> cuts;
    std::vector<JointFace> joints;
};

class Cell {
  public:
    explicit Cell(const Solid &s) : solid_(s) {}

    void Whole() {
        tris_.resize(solid_.tris.size());
        std::iota(tris_.begin(), tris_.end(), 0);
        Reset();
    }
    void AsBox(const Box &b) {
        tris_.clear();
        Reset();
        const auto p = [&](int i) {
            return V{i & 1 ? b.hi.x : b.lo.x, i & 2 ? b.hi.y : b.lo.y, i & 4 ? b.hi.z : b.lo.z};
        };
        constexpr int faces[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
        for (const auto &f : faces) {
            for (const int i : f) {
                p_.push_back(p(i));
                w_.push_back({});
            }
            start_.push_back(static_cast<int>(p_.size()));
            of_.push_back(0);
        }
    }
    [[nodiscard]] bool Crosses(V n, double d) const {
        for (const V p : p_) {
            if (Dot(p, n) - d > 0) {
                return true;
            }
        }
        for (const Cap &c : caps_) {
            for (const EdgeV &e : c.edges) {
                if (Dot(e.a, n) - d > 0) {
                    return true;
                }
            }
        }
        return false;
    }
    [[nodiscard]] bool Empty() const { return tris_.empty() && of_.empty() && caps_.empty(); }

    // Keeps what is on the side of the plane where p.n <= d.
    void Clip(V n, double d, int cell) {
        cap_.clear();
        const std::size_t count = solid_.points.size();
        const bool all = tris_.size() * 2 > count;
        if (all) {
            out_.resize(count);
            const V *p = solid_.points.data();
            char *o = out_.data();
            for (std::size_t i = 0; i < count; i++) {
                o[i] = static_cast<char>(Dot(p[i], n) - d > 0);
            }
        }
        np_.clear();
        nw_.clear();
        nstart_.assign(1, 0);
        nof_.clear();
        std::size_t kept = 0;
        for (const int t : tris_) {
            const Tri &tri = solid_.tris[t];
            char o[3];
            for (int k = 0; k < 3; k++) {
                o[k] = all ? out_[tri.v[k]] : static_cast<char>(Dot(solid_.points[tri.v[k]], n) - d > 0);
            }
            const int sum = o[0] + o[1] + o[2];
            if (sum == 0) {
                tris_[kept++] = t;
            } else if (sum < 3) {
                const V p[3] = {solid_.points[tri.v[0]], solid_.points[tri.v[1]], solid_.points[tri.v[2]]};
                const Weights w[3] = {tri.w[0], tri.w[1], tri.w[2]};
                ClipFace(p, w, o, 3, t, n, d);
            }
        }
        tris_.resize(kept);
        for (std::size_t f = 0; f < of_.size(); f++) {
            const int first = start_[f];
            const int m = start_[f + 1] - first;
            flags_.resize(m);
            int sum = 0;
            for (int i = 0; i < m; i++) {
                flags_[i] = static_cast<char>(Dot(p_[first + i], n) - d > 0);
                sum += flags_[i];
            }
            if (sum == 0) {
                np_.insert(np_.end(), p_.begin() + first, p_.begin() + first + m);
                nw_.insert(nw_.end(), w_.begin() + first, w_.begin() + first + m);
                nstart_.push_back(static_cast<int>(np_.size()));
                nof_.push_back(of_[f]);
            } else if (sum < m) {
                ClipFace(&p_[first], &w_[first], flags_.data(), m, of_[f], n, d);
            }
        }
        p_.swap(np_);
        w_.swap(nw_);
        start_.swap(nstart_);
        of_.swap(nof_);
        for (Cap &c : caps_) {
            ClipCap(c, n, d);
        }
        std::erase_if(caps_, [](const Cap &c) { return c.edges.empty(); });
        if (!cap_.empty()) {
            caps_.push_back({cell, n, cap_});
        }
    }

    void Finish(double smallest, CellResult &out) {
        PointIndex index(tris_.size() + p_.size());
        struct Corner {
            int v;
            Weights w;
        };
        std::vector<Corner> corners;
        std::vector<int> start{0};
        std::vector<int> source;
        struct Region {
            int cap, region;
        };
        std::vector<Region> region;
        const auto add = [&](const Corner *c, int m, int tri, Region r) {
            ring_.clear();
            for (int i = 0; i < m; i++) {
                if (ring_.empty() || corners[ring_.back()].v != c[i].v) {
                    ring_.push_back(static_cast<int>(corners.size()));
                    corners.push_back(c[i]);
                }
            }
            while (ring_.size() > 1 && corners.back().v == corners[ring_[0]].v) {
                ring_.pop_back();
                corners.pop_back();
            }
            if (ring_.size() < 3) {
                corners.resize(start.back());
                return;
            }
            start.push_back(static_cast<int>(corners.size()));
            source.push_back(tri < 0 ? -1 : solid_.tris[tri].source);
            region.push_back(r);
        };
        std::vector<Corner> face;
        std::vector<int> sorted;
        for (const int t : tris_) {
            const Tri &tri = solid_.tris[t];
            face.clear();
            for (int k = 0; k < 3; k++) {
                face.push_back({index(solid_.points[tri.v[k]]), tri.w[k]});
            }
            add(face.data(), 3, t, {-1, 0});
        }
        for (std::size_t f = 0; f < of_.size(); f++) {
            face.clear();
            for (int i = start_[f]; i < start_[f + 1]; i++) {
                const Corner c{index(p_[i]), w_[i]};
                if (face.empty() || face.back().v != c.v) {
                    face.push_back(c);
                }
            }
            sorted.clear();
            for (const Corner &c : face) {
                sorted.push_back(c.v);
            }
            std::sort(sorted.begin(), sorted.end());
            if (std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end()) {
                add(face.data(), static_cast<int>(face.size()), of_[f], {-1, 0});
                continue;
            }
            for (std::size_t i = 1; i + 1 < face.size(); i++) { // touches itself: a fan
                const Corner c[3] = {face[0], face[i], face[i + 1]};
                if (c[0].v != c[1].v && c[1].v != c[2].v && c[2].v != c[0].v) {
                    add(c, 3, of_[f], {-1, 0});
                }
            }
        }
        Filler filler;
        for (std::size_t c = 0; c < caps_.size(); c++) {
            PointIndex local(caps_[c].edges.size());
            std::vector<std::pair<int, int>> edges;
            for (const EdgeV &e : caps_[c].edges) {
                const int a = local(e.a);
                edges.emplace_back(a, local(e.b));
            }
            filler.Fill(local.points, edges, caps_[c].normal * (1 / Length(caps_[c].normal)));
            for (const auto &t : filler.triangles) {
                const Corner k[3] = {{index(local.points[t.a]), {}},
                                     {index(local.points[t.b]), {}},
                                     {index(local.points[t.c]), {}}};
                add(k, 3, -1, {static_cast<int>(c), t.region});
            }
        }
        const std::size_t faces = source.size();
        Sets sets(index.points.size());
        for (std::size_t f = 0; f < faces; f++) {
            for (int i = start[f] + 1; i < start[f + 1]; i++) {
                sets.Join(corners[start[f]].v, corners[i].v);
            }
        }
        std::vector<int> number(index.points.size(), -1);
        std::vector<int> of(faces);
        struct Sum {
            double volume = 0;
            Box box;
            int to = -1;
            bool turned = false;
        };
        std::vector<Sum> sums;
        const auto &pts = index.points;
        const V o = pts.empty() ? V{0, 0, 0} : pts[0];
        for (std::size_t f = 0; f < faces; f++) {
            int &n = number[sets.Find(corners[start[f]].v)];
            if (n < 0) {
                n = static_cast<int>(sums.size());
                sums.emplace_back();
            }
            of[f] = n;
            const V a = pts[corners[start[f]].v] - o;
            sums[n].box.Add(a + o);
            for (int i = start[f] + 1; i < start[f + 1]; i++) {
                const V b = pts[corners[i].v] - o;
                sums[n].box.Add(b + o);
                if (i + 1 < start[f + 1]) {
                    sums[n].volume += Dot(a, Cross(b, pts[corners[i + 1].v] - o)) / 6;
                }
            }
        }
        // The wall of a hollow belongs to the piece around it; specks are left out. Where a
        // mesh runs through itself a piece may be inside out with nothing around: it is turned.
        std::vector<double> left(sums.size());
        for (std::size_t i = 0; i < sums.size(); i++) {
            left[i] = sums[i].volume;
            sums[i].to = sums[i].volume > smallest ? static_cast<int>(i) : -1;
        }
        for (std::size_t i = 0; i < sums.size(); i++) {
            Sum &s = sums[i];
            if (s.volume > -smallest) {
                continue;
            }
            for (std::size_t j = 0; j < sums.size(); j++) {
                if (sums[j].volume > smallest && left[j] + s.volume > smallest && sums[j].box.Contains(s.box) &&
                    (s.to < 0 || sums[j].volume < sums[s.to].volume)) {
                    s.to = static_cast<int>(j);
                }
            }
            if (s.to >= 0) {
                left[s.to] += s.volume;
            } else {
                s.to = static_cast<int>(i);
                s.turned = true;
            }
        }
        const std::size_t pieces = out.pieces.size();
        std::vector<int> piece(sums.size(), -1);
        for (std::size_t i = 0; i < sums.size(); i++) {
            if (sums[i].to == static_cast<int>(i)) {
                piece[i] = static_cast<int>(out.pieces.size());
                out.pieces.emplace_back();
            }
        }
        std::vector<int> vertex(index.points.size(), -1);
        for (std::size_t f = 0; f < faces; f++) {
            const int to = sums[of[f]].to;
            if (to < 0) {
                continue;
            }
            const int number_ = piece[to];
            Piece &p = out.pieces[number_];
            V a{};
            V b{};
            double area = 0;
            if (sums[of[f]].turned) {
                std::reverse(corners.begin() + start[f], corners.begin() + start[f + 1]);
            }
            for (int i = start[f]; i < start[f + 1]; i++) {
                int &v = vertex[corners[i].v];
                const V q = pts[corners[i].v];
                if (v < 0) {
                    v = static_cast<int>(p.points.size());
                    p.points.push_back(q);
                    p.box.Add(q);
                }
                p.corners.push_back(v);
                p.weights.push_back(corners[i].w);
                const V c = q - o;
                if (i == start[f]) {
                    a = c;
                } else if (i > start[f] + 1) {
                    const double volume = Dot(a, Cross(b, c)) / 6;
                    p.volume += volume;
                    p.moment = p.moment + ((a + b + c) * 0.25 + o) * volume;
                    area += Length(Cross(b - a, c - a)) * 0.5;
                }
                b = c;
            }
            p.faceStart.push_back(static_cast<int>(p.corners.size()));
            p.faceSource.push_back(std::max(source[f], -1));
            if (source[f] < kFilled) {
                JointFace j{-2 - source[f], number_, {0, 0, 0}, {}, {}};
                for (int i = start[f]; i < start[f + 1]; i++) {
                    j.p.push_back(pts[corners[i].v]);
                    j.box.Add(j.p.back());
                }
                j.normal = Cross(j.p[1] - j.p[0], j.p[2] - j.p[0]);
                for (std::size_t i = 3; i < j.p.size(); i++) {
                    j.normal = j.normal + Cross(j.p[i - 1] - j.p[0], j.p[i] - j.p[0]);
                }
                out.joints.push_back(std::move(j));
            }
            if (region[f].cap >= 0) {
                const Cap &cap = caps_[region[f].cap];
                const V q[3] = {pts[corners[start[f]].v], pts[corners[start[f] + 1].v], pts[corners[start[f] + 2].v]};
                const V mid = (q[0] + q[1] + q[2]) * (1.0 / 3);
                if (f == 0 || region[f - 1].cap != region[f].cap || region[f - 1].region != region[f].region ||
                    out.contacts.empty() || out.contacts.back().piece != number_) {
                    out.contacts.push_back(
                        {cap.cell, number_, 0, {0, 0, 0}, cap.normal * (1 / Length(cap.normal)), mid});
                    most_ = 0;
                }
                Contact &k = out.contacts.back();
                k.area += area;
                k.moment = k.moment + mid * area;
                if (area > most_) {
                    most_ = area;
                    k.sample = mid;
                }
                out.cuts.push_back({cap.cell, number_, q[0], q[1], q[2]});
            }
        }
        // So thin that rounding decides about the volume (a micrometre far from the origin).
        for (std::size_t i = pieces; i < out.pieces.size(); i++) {
            Piece &p = out.pieces[i];
            if (!(p.volume > smallest)) {
                p.volume = smallest;
                p.moment = (p.box.lo + p.box.hi) * (0.5 * smallest);
            }
        }
    }

  private:
    void Reset() {
        p_.clear();
        w_.clear();
        start_.assign(1, 0);
        of_.clear();
        caps_.clear();
    }

    // Walks the face; each stretch outside is replaced by the straight edge between its ends.
    void ClipFace(const V *p, const Weights *w, const char *out, int m, int of, V n, double d) {
        int first = 0;
        while (out[first] || !out[(first + m - 1) % m]) { // the first corner inside
            first++;
        }
        V leave{};
        for (int k = 0; k < m; k++) {
            const int i = (first + k) % m;
            const int j = (i + 1) % m;
            if (!out[i]) {
                np_.push_back(p[i]);
                nw_.push_back(w[i]);
            }
            if (out[i] == out[j]) {
                continue;
            }
            double t = 0;
            const V c = Cut(p[i], p[j], n, d, t);
            const float f = static_cast<float>(t);
            np_.push_back(c);
            nw_.push_back({w[i].a + (w[j].a - w[i].a) * f, w[i].b + (w[j].b - w[i].b) * f,
                           w[i].c + (w[j].c - w[i].c) * f});
            if (out[j]) {
                leave = c;
            } else if (!(leave == c)) {
                cap_.push_back({c, leave});
            }
        }
        nstart_.push_back(static_cast<int>(np_.size()));
        nof_.push_back(of);
    }

    // Loops of edges: where they leave and come back, sorted along the cut, the gaps close.
    void ClipCap(Cap &c, V n, double d) {
        leave_.clear();
        enter_.clear();
        edges_.clear();
        for (const EdgeV &e : c.edges) {
            const bool a = Dot(e.a, n) - d > 0;
            const bool b = Dot(e.b, n) - d > 0;
            if (a && b) {
                continue;
            }
            if (!a && !b) {
                edges_.push_back(e);
                continue;
            }
            double t = 0;
            const V x = Cut(e.a, e.b, n, d, t);
            const EdgeV k = b ? EdgeV{e.a, x} : EdgeV{x, e.b};
            (b ? leave_ : enter_).push_back(x);
            if (!(k.a == k.b)) {
                edges_.push_back(k);
            }
        }
        const V along = Cross(c.normal, n);
        const auto by = [&](V a, V b) {
            const double x = Dot(a, along);
            const double y = Dot(b, along);
            return x != y ? x < y : a < b;
        };
        std::sort(leave_.begin(), leave_.end(), by);
        std::sort(enter_.begin(), enter_.end(), by);
        for (std::size_t i = 0; i < std::min(leave_.size(), enter_.size()); i++) {
            if (!(leave_[i] == enter_[i])) {
                edges_.push_back({leave_[i], enter_[i]});
                cap_.push_back({enter_[i], leave_[i]});
            }
        }
        c.edges.swap(edges_);
    }

    const Solid &solid_;
    std::vector<int> tris_;     // untouched triangles
    std::vector<V> p_, np_;     // cut triangles: convex faces
    std::vector<Weights> w_, nw_;
    std::vector<int> start_, nstart_, of_, nof_;
    std::vector<Cap> caps_;     // cut faces, as loops of edges
    std::vector<EdgeV> cap_, edges_;
    std::vector<V> leave_, enter_;
    std::vector<char> out_, flags_;
    std::vector<int> ring_;
    double most_ = 0;
};

struct Bond {
    int a, b;
    BondKind kind;
    double area;
    V moment, normal;
};

bool Holds(const CutTriangle &t, V q, V n) {
    return Dot(Cross(t.b - t.a, q - t.a), n) >= 0 && Dot(Cross(t.c - t.b, q - t.b), n) >= 0 &&
           Dot(Cross(t.a - t.c, q - t.c), n) >= 0;
}

// What two convex faces in about the same plane have in common.
double Overlap(const std::vector<V> &a, const std::vector<V> &b, V normal, V &moment) {
    std::vector<V> p = a;
    std::vector<V> q;
    V turn{0, 0, 0};
    for (std::size_t i = 2; i < b.size(); i++) {
        turn = turn + Cross(b[i - 1] - b[0], b[i] - b[0]);
    }
    const double way = Dot(turn, normal) < 0 ? -1 : 1;
    for (std::size_t i = 0; i < b.size() && p.size() > 2; i++) {
        const V side = Cross(normal, b[(i + 1) % b.size()] - b[i]) * way;
        q.clear();
        for (std::size_t k = 0; k < p.size(); k++) {
            const V c = p[k];
            const V d = p[(k + 1) % p.size()];
            const double x = Dot(c - b[i], side);
            const double y = Dot(d - b[i], side);
            if (x >= 0) {
                q.push_back(c);
            }
            if ((x >= 0) != (y >= 0)) {
                q.push_back(c + (d - c) * (x / (x - y)));
            }
        }
        p.swap(q);
    }
    double area = 0;
    for (std::size_t i = 2; i < p.size(); i++) {
        const double x = 0.5 * Length(Cross(p[i - 1] - p[0], p[i] - p[0]));
        area += x;
        moment = moment + (p[0] + p[i - 1] + p[i]) * (x / 3);
    }
    return area;
}

// Bonds between the shards of one part share a cut face.
void BondsInside(const std::vector<CellResult> &cells, const std::vector<int> &first, std::vector<Bond> &bonds) {
    for (std::size_t i = 0; i < cells.size(); i++) {
        for (const Contact &c : cells[i].contacts) {
            if (c.cell < static_cast<int>(i)) {
                continue; // seen from the other side
            }
            for (const CutTriangle &t : cells[c.cell].cuts) {
                if (t.cell == static_cast<int>(i) && Holds(t, c.sample, c.normal * -1)) {
                    bonds.push_back({first[i] + c.piece, first[c.cell] + t.piece, BondKind::Inside, c.area,
                                     c.moment, c.normal});
                    break;
                }
            }
        }
    }
}

// Both sides of a joint were cut on their own: what their faces share holds them.
void BondsAtJoints(const std::vector<CellResult> &cells, const std::vector<int> &first, int joints,
                   std::vector<Bond> &bonds) {
    struct Side {
        int piece;
        const JointFace *face;
    };
    std::vector<std::vector<Side>> at(joints);
    for (std::size_t i = 0; i < cells.size(); i++) {
        for (const JointFace &f : cells[i].joints) {
            at[f.joint].push_back({first[i] + f.piece, &f});
        }
    }
    for (const auto &sides : at) {
        for (std::size_t i = 0; i < sides.size(); i++) {
            const double l = Length(sides[i].face->normal);
            if (!(l > 0)) {
                continue;
            }
            const V n = sides[i].face->normal * (1 / l);
            for (std::size_t j = i + 1; j < sides.size(); j++) {
                if (sides[i].piece == sides[j].piece || Dot(n, sides[j].face->normal) >= 0 ||
                    !sides[i].face->box.Touches(sides[j].face->box, 0)) {
                    continue;
                }
                V moment{0, 0, 0};
                const double area = Overlap(sides[i].face->p, sides[j].face->p, n, moment);
                if (area > 0) {
                    bonds.push_back({sides[i].piece, sides[j].piece, BondKind::Joint, area, moment, n});
                }
            }
        }
    }
}

bool Pierces(V a, V b, const std::vector<V> &face) {
    const V n = Cross(face[1] - face[0], face[2] - face[0]);
    const double x = Dot(a - face[0], n);
    const double y = Dot(b - face[0], n);
    if ((x > 0) == (y > 0)) {
        return false;
    }
    const V q = a + (b - a) * (x / (x - y));
    for (std::size_t i = 0; i < face.size(); i++) {
        if (Dot(Cross(face[(i + 1) % face.size()] - face[i], q - face[i]), n) < 0) {
            return false;
        }
    }
    return true;
}

// Pieces of the mesh that were never connected but touch, such as the boards of a crate:
// faces lying against each other, or an estimate where they run into each other.
bool Touch(const Piece &a, const Piece &b, double gap, Bond &bond) {
    struct Face {
        std::vector<V> p;
        V normal;
        Box box;
    };
    Box common;
    common.lo = Max(a.box.lo, b.box.lo) - V{gap, gap, gap};
    common.hi = Min(a.box.hi, b.box.hi) + V{gap, gap, gap};
    const auto faces = [&](const Piece &p) {
        std::vector<Face> out;
        for (std::size_t f = 0; f + 1 < p.faceStart.size() && out.size() < 1500; f++) {
            Face k;
            for (int i = p.faceStart[f]; i < p.faceStart[f + 1]; i++) {
                k.p.push_back(p.points[p.corners[i]]);
                k.box.Add(k.p.back());
            }
            if (!k.box.Touches(common, 0)) {
                continue;
            }
            k.normal = {0, 0, 0};
            for (std::size_t i = 2; i < k.p.size(); i++) {
                k.normal = k.normal + Cross(k.p[i - 1] - k.p[0], k.p[i] - k.p[0]);
            }
            if (const double l = Length(k.normal); l > 0) {
                k.normal = k.normal * (1 / l);
                out.push_back(std::move(k));
            }
        }
        return out;
    };
    const std::vector<Face> fa = faces(a);
    const std::vector<Face> fb = faces(b);
    bond.area = 0;
    bond.moment = {0, 0, 0};
    bond.normal = {0, 0, 0};
    bool crossed = false;
    for (const Face &x : fa) {
        for (const Face &y : fb) {
            if (!x.box.Touches(y.box, gap)) {
                continue;
            }
            if (Dot(x.normal, y.normal) < -0.98 && std::fabs(Dot(y.p[0] - x.p[0], x.normal)) < gap) {
                const double area = Overlap(x.p, y.p, x.normal, bond.moment);
                bond.area += area;
                bond.normal = bond.normal + x.normal * area;
            }
            for (std::size_t i = 0; i < x.p.size() && !crossed; i++) {
                crossed = Pierces(x.p[i], x.p[(i + 1) % x.p.size()], y.p);
            }
            for (std::size_t i = 0; i < y.p.size() && !crossed; i++) {
                crossed = Pierces(y.p[i], y.p[(i + 1) % y.p.size()], x.p);
            }
        }
    }
    if (bond.area > 0) {
        return true;
    }
    if (!crossed) {
        return false;
    }
    const V ca = a.moment * (1 / a.volume);
    const V cb = b.moment * (1 / b.volume);
    const double l = Length(cb - ca);
    bond.area = 0.25 * std::pow(std::min(a.volume, b.volume), 2.0 / 3);
    bond.moment = (common.lo + common.hi) * (0.5 * bond.area);
    bond.normal = l > 0 ? (cb - ca) * (1 / l) : V{0, 0, 1};
    return true;
}

// One bond per pair of shards.
void Combine(std::vector<Bond> &bonds) {
    for (Bond &b : bonds) {
        if (b.a > b.b) {
            std::swap(b.a, b.b);
            b.normal = b.normal * -1;
        }
        b.normal = b.normal * b.area;
    }
    std::stable_sort(bonds.begin(), bonds.end(),
                     [](const Bond &x, const Bond &y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
    std::size_t n = 0;
    for (const Bond &b : bonds) {
        if (b.a == b.b || !(b.area > 0)) {
            continue;
        }
        if (n && bonds[n - 1].a == b.a && bonds[n - 1].b == b.b) {
            Bond &c = bonds[n - 1];
            c.area += b.area;
            c.moment = c.moment + b.moment;
            c.normal = c.normal + b.normal;
            c.kind = std::min(c.kind, b.kind);
        } else {
            bonds[n++] = b;
        }
    }
    bonds.resize(n);
    for (Bond &b : bonds) {
        const double l = Length(b.normal);
        b.normal = l > 0 ? b.normal * (1 / l) : V{0, 0, 1};
    }
}

// The part of the solid that is closer to seed i than to any other.
void CutCell(const Solid &solid, const std::vector<V> &seeds, std::size_t i, int base, double smallest,
             CellResult &out) {
    struct Plane {
        double distance;
        int cell;
    };
    std::vector<Plane> planes;
    for (std::size_t j = 0; j < seeds.size(); j++) {
        const V d = seeds[j] - seeds[i];
        const double l = Dot(d, d);
        if (l > 0) {
            planes.push_back({l, static_cast<int>(j)});
        } else if (j < i) {
            return; // the same seed again
        }
    }
    std::sort(planes.begin(), planes.end(), [](const Plane &a, const Plane &b) {
        return a.distance != b.distance ? a.distance < b.distance : a.cell < b.cell;
    });
    Cell cell(solid);
    cell.Whole();
    if (!planes.empty()) {
        Box box;
        for (const V p : solid.points) {
            box.Add(p);
        }
        const V margin = V{1, 1, 1} * (0.01 * Length(box.hi - box.lo));
        box.lo = box.lo - margin;
        box.hi = box.hi + margin;
        Cell room(solid);
        room.AsBox(box);
        for (const Plane &p : planes) {
            // The lower seed defines the plane, so both sides use the same numbers.
            const bool swap = p.cell < static_cast<int>(i);
            const V a = swap ? seeds[p.cell] : seeds[i];
            const V b = swap ? seeds[i] : seeds[p.cell];
            V n = b - a;
            double d = Dot(n, (a + b) * 0.5);
            if (swap) {
                n = n * -1;
                d = -d;
            }
            if (room.Crosses(n, d)) {
                room.Clip(n, d, base + p.cell);
                cell.Clip(n, d, base + p.cell);
                if (cell.Empty()) {
                    return;
                }
            }
        }
    }
    cell.Finish(smallest, out);
}

} // namespace

const char *Fracture(const FractureInput &in, FractureResult &out) {
    std::vector<Solid> parts;
    if (const char *error = Prepare(in, parts, out)) {
        return error;
    }
    int threads = in.threads;
    if (threads <= 0) {
        threads = std::clamp(static_cast<int>(std::thread::hardware_concurrency()), 1, 8);
    }
    std::vector<double> volumes;
    double whole = 0;
    double size = 0;
    const auto measure = [&] {
        whole = 0;
        volumes.clear();
        for (const Solid &p : parts) {
            volumes.push_back(std::max(Volume(p), 0.0));
            whole += volumes.back();
            size = p.size;
        }
    };
    measure();
    if (!(whole > 0)) {
        return "nothing solid is left of the mesh";
    }
    const std::size_t pieces = std::clamp(in.pieces, 1, 5'000);
    int joints = 0;
    if (in.findParts && parts.size() < pieces) {
        const double one = 1.0 / static_cast<double>(pieces);
        joints = CutJoints(parts, std::max(4e-3, 0.05 * one) * whole, one * whole, threads);
        measure();
    }
    // More parts than pieces wanted: the smallest ones go along whole with a larger one.
    std::vector<int> order(parts.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return volumes[a] > volumes[b]; });
    std::vector<char> rides(parts.size(), 0);
    const std::size_t mains = std::min(parts.size(), std::max<std::size_t>(pieces, joints ? 48 : 1));
    for (std::size_t i = mains; i < order.size(); i++) {
        rides[order[i]] = 1;
    }
    std::vector<int> share(parts.size(), 1); // of the pieces, by volume
    if (in.seedCount == 0) {
        std::vector<std::pair<double, int>> rest;
        for (std::size_t i = 0; i < mains; i++) {
            const int p = order[i];
            const double wanted = volumes[p] / whole * static_cast<double>(pieces);
            share[p] = std::max(1, static_cast<int>(wanted));
            rest.emplace_back(wanted - share[p], p);
        }
        std::size_t sum = 0;
        for (std::size_t i = 0; i < mains; i++) {
            sum += share[order[i]];
        }
        std::stable_sort(rest.begin(), rest.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
        for (std::size_t i = 0; i < rest.size() && sum < pieces && rest[i].first > 0; i++, sum++) {
            share[rest[i].second]++;
        }
    }
    struct Task {
        int part;
        std::size_t seed;
    };
    std::vector<std::vector<V>> seeds(parts.size());
    Parallel(parts.size(), threads, [&](std::size_t p) {
        if (rides[p]) {
            seeds[p].push_back({0, 0, 0});
        } else if (in.seedCount > 0) {
            for (std::size_t i = 0; i < in.seedCount; i++) {
                const double *s = in.seeds + i * 3;
                seeds[p].push_back({s[0] + 0.0, s[1] + 0.0, s[2] + 0.0});
            }
        } else if (share[p] == 1) {
            seeds[p].push_back({0, 0, 0});
        } else {
            seeds[p] = SpreadInside(parts[p], share[p], Mix(in.random * 1000003 + p + 1));
        }
    });
    std::vector<Task> tasks;
    std::vector<int> base(parts.size());
    std::size_t work = 0;
    for (std::size_t p = 0; p < parts.size(); p++) {
        base[p] = static_cast<int>(tasks.size());
        for (std::size_t i = 0; i < seeds[p].size(); i++) {
            tasks.push_back({static_cast<int>(p), i});
        }
        work += seeds[p].size() * (parts[p].tris.size() + 50);
    }
    if (work < 5000) {
        threads = std::min(threads, 2); // starting threads would cost more than it saves
    }
    std::vector<CellResult> cells(tasks.size());
    Parallel(tasks.size(), threads, [&](std::size_t i) {
        const int p = tasks[i].part;
        CutCell(parts[p], seeds[p], tasks[i].seed, base[p], 1e-12 * whole, cells[i]);
    });

    std::vector<int> first(cells.size() + 1, 0);
    std::vector<const Piece *> piece;
    for (std::size_t i = 0; i < cells.size(); i++) {
        for (Piece &p : cells[i].pieces) {
            p.part = tasks[i].part;
            piece.push_back(&p);
        }
        first[i + 1] = static_cast<int>(piece.size());
    }
    const int count = static_cast<int>(piece.size());
    if (count == 0) {
        return "nothing solid is left of the mesh";
    }
    std::vector<Bond> bonds;
    BondsInside(cells, first, bonds);
    BondsAtJoints(cells, first, joints, bonds);

    Sets groups(count);
    std::vector<double> volume(count);
    for (int i = 0; i < count; i++) {
        volume[i] = piece[i]->volume;
    }
    {   // Riders go with the nearest piece that does not ride.
        std::vector<int> bases;
        for (int i = 0; i < count; i++) {
            if (!rides[piece[i]->part]) {
                bases.push_back(i);
            }
        }
        std::vector<int> to(count, -1);
        Parallel(count, count - static_cast<int>(bases.size()) > 500 ? threads : 1, [&](std::size_t i) {
            if (!rides[piece[i]->part]) {
                return;
            }
            const V c = piece[i]->moment * (1 / piece[i]->volume);
            double least = std::numeric_limits<double>::max();
            for (const int b : bases) {
                const V d = Max(Max(piece[b]->box.lo - c, c - piece[b]->box.hi), {0, 0, 0});
                const V e = piece[b]->moment * (1 / piece[b]->volume) - c;
                if (const double x = Dot(d, d) + 1e-3 * Dot(e, e); x < least) {
                    least = x;
                    to[i] = b;
                }
            }
        });
        for (int i = 0; i < count; i++) {
            if (to[i] >= 0) {
                groups.Join(i, to[i]);
            }
        }
        struct Pair {
            int a, b;
            Bond bond;
            bool ok;
        };
        const double gap = 2e-3 * size;
        std::vector<Pair> pairs;
        for (std::size_t i = 0; i < bases.size(); i++) {
            for (std::size_t j = i + 1; j < bases.size(); j++) {
                const Piece &a = *piece[bases[i]];
                const Piece &b = *piece[bases[j]];
                if (a.part != b.part && a.box.Touches(b.box, gap)) {
                    pairs.push_back({bases[i], bases[j], {}, false});
                }
            }
        }
        if (joints) { // those are held by their joint already
            std::vector<std::pair<int, int>> held;
            for (const Bond &b : bonds) {
                if (b.kind == BondKind::Joint) {
                    held.emplace_back(std::min(piece[b.a]->part, piece[b.b]->part),
                                      std::max(piece[b.a]->part, piece[b.b]->part));
                }
            }
            std::sort(held.begin(), held.end());
            std::erase_if(pairs, [&](const Pair &p) {
                return std::binary_search(held.begin(), held.end(),
                                          std::pair{std::min(piece[p.a]->part, piece[p.b]->part),
                                                    std::max(piece[p.a]->part, piece[p.b]->part)});
            });
        }
        Parallel(pairs.size(), pairs.size() > 16 ? threads : 1, [&](std::size_t i) {
            pairs[i].ok = Touch(*piece[pairs[i].a], *piece[pairs[i].b], gap, pairs[i].bond);
        });
        for (Pair &p : pairs) {
            if (p.ok) {
                p.bond.a = p.a;
                p.bond.b = p.b;
                p.bond.kind = BondKind::Touch;
                bonds.push_back(p.bond);
            }
        }
    }
    Combine(bonds);

    // Small shards join the neighbour of the same part they share the largest area with.
    if (in.minVolume > 0) {
        const double least = in.minVolume * whole;
        std::vector<std::vector<int>> at(count);
        for (std::size_t b = 0; b < bonds.size(); b++) {
            if (bonds[b].kind == BondKind::Inside) {
                at[bonds[b].a].push_back(static_cast<int>(b));
                at[bonds[b].b].push_back(static_cast<int>(b));
            }
        }
        std::vector<int> small(count);
        std::iota(small.begin(), small.end(), 0);
        std::stable_sort(small.begin(), small.end(), [&](int a, int b) { return volume[a] < volume[b]; });
        for (const int i : small) {
            if (volume[groups.Find(i)] >= least) {
                continue;
            }
            int best = -1;
            for (const int b : at[i]) {
                const int other = bonds[b].a == i ? bonds[b].b : bonds[b].a;
                if (groups.Find(other) != groups.Find(i) && (best < 0 || bonds[b].area > bonds[best].area)) {
                    best = b;
                }
            }
            if (best >= 0) {
                const double sum = volume[groups.Find(bonds[best].a)] + volume[groups.Find(bonds[best].b)];
                groups.Join(bonds[best].a, bonds[best].b);
                volume[groups.Find(i)] = sum;
            }
        }
    }
    std::vector<int> shard(count, -1);
    std::vector<std::vector<int>> members;
    for (int i = 0; i < count; i++) {
        const int g = groups.Find(i);
        if (shard[g] < 0) {
            shard[g] = static_cast<int>(members.size());
            members.emplace_back();
        }
        shard[i] = shard[g];
        members[shard[i]].push_back(i);
    }
    for (Bond &b : bonds) {
        b.a = shard[b.a];
        b.b = shard[b.b];
    }
    Combine(bonds);

    const std::size_t shards = members.size();
    out.shardVertex.assign(shards + 1, 0);
    out.shardFace.assign(shards + 1, 0);
    std::vector<int> corner(shards + 1, 0);
    for (std::size_t s = 0; s < shards; s++) {
        int v = 0;
        int f = 0;
        int c = 0;
        for (const int p : members[s]) {
            v += static_cast<int>(piece[p]->points.size());
            f += static_cast<int>(piece[p]->faceSource.size());
            c += static_cast<int>(piece[p]->corners.size());
        }
        out.shardVertex[s + 1] = out.shardVertex[s] + v;
        out.shardFace[s + 1] = out.shardFace[s] + f;
        corner[s + 1] = corner[s] + c;
    }
    out.vertices.resize(static_cast<std::size_t>(out.shardVertex[shards]) * 3);
    out.faceStart.resize(static_cast<std::size_t>(out.shardFace[shards]) + 1);
    out.faceStart.back() = corner[shards];
    out.faceSource.resize(out.shardFace[shards]);
    out.corners.resize(corner[shards]);
    out.weights.resize(static_cast<std::size_t>(corner[shards]) * 3);
    out.volume.resize(shards);
    out.center.resize(shards * 3);
    out.part.resize(shards);

    const int directions = std::clamp(in.hullPoints, 8, 256);
    std::vector<V> direction(directions);
    for (int i = 0; i < directions; i++) { // evenly spread over a sphere
        const double z = 1 - (2.0 * i + 1) / directions;
        const double r = std::sqrt(1 - z * z);
        direction[i] = {r * std::cos(i * 2.399963229728653), r * std::sin(i * 2.399963229728653), z};
    }
    std::vector<std::vector<int>> hull(shards);
    Parallel(shards, threads, [&](std::size_t s) {
        int v = out.shardVertex[s];
        int f = out.shardFace[s];
        int c = corner[s];
        double sum = 0;
        double most = -1;
        V moment{0, 0, 0};
        for (const int p : members[s]) {
            const Piece &q = *piece[p];
            const int from = v - out.shardVertex[s];
            std::memcpy(&out.vertices[static_cast<std::size_t>(v) * 3], q.points.data(), q.points.size() * sizeof(V));
            for (std::size_t i = 0; i < q.faceSource.size(); i++) {
                out.faceStart[f + i] = c + q.faceStart[i];
                out.faceSource[f + i] = q.faceSource[i];
            }
            for (std::size_t i = 0; i < q.corners.size(); i++) {
                out.corners[c + i] = q.corners[i] + from;
            }
            std::memcpy(&out.weights[static_cast<std::size_t>(c) * 3], q.weights.data(),
                        q.weights.size() * sizeof(Weights));
            v += static_cast<int>(q.points.size());
            f += static_cast<int>(q.faceSource.size());
            c += static_cast<int>(q.corners.size());
            sum += q.volume;
            moment = moment + q.moment;
            if (q.volume > most) {
                most = q.volume;
                out.part[s] = q.part;
            }
        }
        out.volume[s] = sum;
        const V center = moment * (1 / sum);
        std::memcpy(&out.center[s * 3], &center, sizeof center);

        const V *pts = reinterpret_cast<const V *>(&out.vertices[static_cast<std::size_t>(out.shardVertex[s]) * 3]);
        const int n = v - out.shardVertex[s];
        if (n <= directions) {
            hull[s].resize(n);
            std::iota(hull[s].begin(), hull[s].end(), 0);
            return;
        }
        for (const V d : direction) {
            int best = 0;
            double far = Dot(pts[0], d);
            for (int i = 1; i < n; i++) {
                if (const double x = Dot(pts[i], d); x > far) {
                    far = x;
                    best = i;
                }
            }
            hull[s].push_back(best);
        }
        std::sort(hull[s].begin(), hull[s].end());
        hull[s].erase(std::unique(hull[s].begin(), hull[s].end()), hull[s].end());
    });
    out.shardHull.assign(1, 0);
    for (std::size_t s = 0; s < shards; s++) {
        for (const int i : hull[s]) {
            for (int k = 0; k < 3; k++) {
                out.hull.push_back(static_cast<float>(
                    out.vertices[(static_cast<std::size_t>(out.shardVertex[s]) + i) * 3 + k]));
            }
        }
        out.shardHull.push_back(static_cast<int>(out.hull.size() / 3));
    }
    for (const Bond &b : bonds) {
        const V c = b.moment * (1 / b.area);
        out.bondShards.insert(out.bondShards.end(), {b.a, b.b});
        out.bondKind.push_back(static_cast<std::int32_t>(b.kind));
        out.bondArea.push_back(b.area);
        out.bondCenter.insert(out.bondCenter.end(), {c.x, c.y, c.z});
        out.bondNormal.insert(out.bondNormal.end(), {b.normal.x, b.normal.y, b.normal.z});
    }
    return nullptr;
}

} // namespace CPH
