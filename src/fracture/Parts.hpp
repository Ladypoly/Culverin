#pragma once

#include "fracture/Geometry.hpp"

#include <vector>

namespace CPH {
struct FractureInput;
struct FractureResult;
}

namespace CPH::Cutting {

// The connected group of each triangle. Groups that only touch along an edge stay apart if
// each of them is closed.
[[nodiscard]] std::vector<int> Groups(const Solid &solid);

// Splits a closed solid into its connected parts, each turned outside out. The wall of a
// hollow stays with the part around it.
[[nodiscard]] std::vector<Solid> Separate(const Solid &solid);

// Cuts parts off where a thin section meets a thick one: legs, handles, necks, stems, arms.
// `smallest` is the volume below which something is no part; solids below `least` are left
// alone. Returns the number of joints.
int CutJoints(std::vector<Solid> &parts, double smallest, double least, int threads);

// `count` points spread evenly through the solid.
[[nodiscard]] std::vector<V> SpreadInside(const Solid &solid, int count, std::uint64_t random);

// Closed solids out of any triangles. nullptr, or what is wrong with the input.
[[nodiscard]] const char *Prepare(const FractureInput &input, std::vector<Solid> &parts, FractureResult &result);

[[nodiscard]] double Volume(const Solid &solid);

// Every edge is used as often one way as the other.
[[nodiscard]] bool Balanced(const Solid &solid);

} // namespace CPH::Cutting
