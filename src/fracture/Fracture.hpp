#pragma once

// Breaks a triangle mesh into shards. Independent of Python and Jolt.
//
// The mesh is taken apart first: pieces that are separate stay whole parts, and limbs come
// off where a thin section meets a thick one (legs, handles, necks). Each part is then cut
// into Voronoi cells of its own, more for a large part, none for a small one.
//
// Any triangle soup is accepted. Closed parts are cut as solids; open parts get a wall
// thickness (or have their holes filled) first, so everything that is cut is closed.
// Every sign and every cut point is computed from the same bits on both sides of an edge,
// so each shard is closed by construction. That needs IEEE arithmetic: this domain must be
// compiled without -ffast-math and without contraction (see CMakeLists.txt).

#include <cstddef>
#include <cstdint>
#include <vector>

namespace CPH {

struct FractureInput {
    const double *vertices{};
    std::size_t vertexCount{};
    const std::int32_t *triangles{};
    std::size_t triangleCount{};
    int pieces{30};          // about this many shards in all, at most 5000
    std::uint64_t random{};
    bool findParts{true};    // take limbs off at their joints
    const double *seeds{};   // cut at these points instead of spreading `pieces`
    std::size_t seedCount{};
    double thickness{}; // wall of open parts, 0: 2% of the size
    double weld{};      // distance below which vertices count as one, relative to the size
    double minVolume{}; // pieces below this share of the whole join a neighbour
    int hullPoints{48}; // at most this many points per shard for its collision hull
    int threads{};      // 0: one per core, at most 8
    bool fillHoles{};   // close open parts instead of giving them a wall
};

enum class BondKind : std::int32_t {
    Inside, // within one part
    Joint,  // where a limb was taken off
    Touch,  // separate pieces of the mesh that touch; the area is an estimate
};

struct FractureResult {
    // Shard s owns vertices[shardVertex[s] .. shardVertex[s + 1]), faces likewise.
    std::vector<std::int32_t> shardVertex, shardFace, shardHull;
    std::vector<double> vertices;          // x, y, z
    std::vector<std::int32_t> faceStart;   // into corners, one more than faces
    std::vector<std::int32_t> faceSource;  // input triangle, -1 for a cut face
    std::vector<std::int32_t> corners;     // vertex within the shard
    std::vector<float> weights;            // 3 per corner: weights of the source's corners
    std::vector<float> hull;               // x, y, z
    std::vector<double> volume;            // per shard
    std::vector<double> center;            // x, y, z of the centre of mass
    std::vector<std::int32_t> part;        // the part of the mesh the shard comes from
    // Bonds between shards that touch.
    std::vector<std::int32_t> bondShards;  // 2 per bond
    std::vector<std::int32_t> bondKind;    // see BondKind
    std::vector<double> bondArea;
    std::vector<double> bondCenter;        // x, y, z
    std::vector<double> bondNormal;        // x, y, z from the first to the second
    std::int32_t solidParts{}, openParts{};
};

// nullptr when it worked, otherwise what is wrong with the input.
[[nodiscard]] const char *Fracture(const FractureInput &input, FractureResult &result);

} // namespace CPH
