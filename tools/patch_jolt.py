#!/usr/bin/env python3
"""Culverin's change to Jolt: contact points that touch count more than points still apart.

A manifold with more than 4 contact points is pruned to 4. Jolt prefers the deepest ones, but takes
the squared distance between the two bodies as the depth: a speculative point 10 mm above the ground
outweighs one that touches it. A body made of several shapes (contacts of all of them end up in one
manifold) then loses the contacts it rests on, sinks, is pushed out again, and hops along forever.

Run from anywhere, any number of times; CMakeLists.txt does so when it builds Jolt from source, the
workflows before they prebuild it:  python tools/patch_jolt.py [path to JoltPhysics]
"""
import pathlib
import sys

FILE = "Jolt/Physics/Collision/ManifoldBetweenTwoFaces.cpp"
MARK = "// Culverin: "
EDITS = [
    ("""	StaticArray<float, 64> penetration_depth_sq;
""", """	StaticArray<float, 64> penetration_depth_sq;
	StaticArray<float, 64> touching; // Culverin: 1 for points that touch, less the further the bodies are apart
"""),
    ("""		penetration_depth_sq.push_back(max(cMinDistanceSq, (v2 - v1).LengthSq()));
""", """		// Culverin: the distance has a sign, a speculative point is not a deep one
		float depth = (v1 - v2).Dot(inPenetrationAxis);
		float depth_sq = max(cMinDistanceSq, Square(depth));
		penetration_depth_sq.push_back(depth >= 0.0f? depth_sq : Square(cMinDistanceSq) / depth_sq);
		touching.push_back(depth >= 0.0f? 1.0f : Sqrt(cMinDistanceSq / depth_sq));
"""),
    ("""			float v = perp.Dot(projected[i] - point1v);
""", """			float v = perp.Dot(projected[i] - point1v) * touching[i]; // Culverin: was without touching
"""),
]


def main():
    root = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else \
        pathlib.Path(__file__).resolve().parents[1] / "extern" / "JoltPhysics"
    path = root / FILE
    raw = path.read_bytes().decode("utf-8")
    if MARK in raw:
        print(f"patch_jolt: {path} is patched already")
        return
    text = raw.replace("\r\n", "\n")
    for old, new in EDITS:
        if text.count(old) != 1:
            sys.exit(f"patch_jolt: Jolt changed, this is no longer in {path} once:\n{old}")
        text = text.replace(old, new)
    path.write_bytes((text.replace("\n", "\r\n") if "\r\n" in raw else text).encode("utf-8"))
    print(f"patch_jolt: patched {path}")


if __name__ == "__main__":
    main()
