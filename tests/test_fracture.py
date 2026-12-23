import math
import threading
import time
import unittest

import culverin
import numpy as np

TYPES = {
    "shard_vertex": "i4", "shard_face": "i4", "shard_hull": "i4", "vertices": "f8",
    "face_start": "i4", "face_source": "i4", "corners": "i4", "weights": "f4", "hull": "f4",
    "volume": "f8", "center": "f8", "part": "i4", "bond_shards": "i4", "bond_kind": "i4",
    "bond_area": "f8", "bond_center": "f8", "bond_normal": "f8",
}  # fmt: skip
ROWS = {"vertices", "weights", "hull", "center", "bond_center", "bond_normal"}


def cut(vertices, triangles, **options):
    vertices = np.ascontiguousarray(vertices, "f8")
    triangles = np.ascontiguousarray(triangles, "i4")
    shards = culverin.fracture(vertices, triangles, **options)
    out = {k: np.frombuffer(shards[k], t) for k, t in TYPES.items()}
    for k in ROWS:
        out[k] = out[k].reshape(-1, 3)
    out["bond_shards"] = out["bond_shards"].reshape(-1, 2)
    out["open_parts"] = shards["open_parts"]
    out["solid_parts"] = shards["solid_parts"]
    return out


def volume(vertices, triangles):
    a, b, c = (vertices[triangles[:, k]] for k in range(3))
    return float(np.einsum("ij,ij->", a, np.cross(b, c))) / 6


def box(lo, hi):
    lo, hi = np.array(lo, "f8"), np.array(hi, "f8")
    v = np.array([[hi[k] if i >> k & 1 else lo[k] for k in range(3)] for i in range(8)])
    quads = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
    t = [(q[0], q[k], q[k + 1]) for q in quads for k in (1, 2)]
    return v, np.array(t, "i4")


def grid(rows, columns, point, wrap_rows):
    """A surface of rows x columns points, closed around the columns."""
    v = np.array([point(i, j) for i in range(rows) for j in range(columns)], "f8")
    t = []
    for i in range(rows if wrap_rows else rows - 1):
        for j in range(columns):
            a, b = i * columns + j, i * columns + (j + 1) % columns
            c, d = (i + 1) % rows * columns + j, (i + 1) % rows * columns + (j + 1) % columns
            t += [(a, b, d), (a, d, c)]
    return v, np.array(t, "i4")


def torus(rows=48, columns=16, big=1.0, small=0.3):
    def point(i, j):
        a, b = 2 * math.pi * i / rows, 2 * math.pi * j / columns
        r = big + small * math.cos(b)
        return r * math.cos(a), r * math.sin(a), small * math.sin(b)

    v, t = grid(rows, columns, point, True)
    return v, t if volume(v, t) > 0 else t[:, ::-1]


def lathe(profile, columns=24):
    """A solid of revolution; the profile starts and ends on the axis."""

    def point(i, j):
        r, z = profile[i + 1]
        return r * math.cos(2 * math.pi * j / columns), r * math.sin(2 * math.pi * j / columns), z

    rows = len(profile) - 2
    v, t = grid(rows, columns, point, False)
    v = np.vstack([v, [(0, 0, profile[0][1]), (0, 0, profile[-1][1])]])
    n, last = rows * columns, (rows - 1) * columns
    caps = [(n, (j + 1) % columns, j) for j in range(columns)]
    caps += [(n + 1, last + j, last + (j + 1) % columns) for j in range(columns)]
    t = np.vstack([t, np.array(caps, "i4")])
    return v, t if volume(v, t) > 0 else t[:, ::-1]


class TestFracture(unittest.TestCase):
    def check(self, r, vertices=None, triangles=None):
        """Every shard is closed, outside out, and its corners lie on their source triangle."""
        start, corners = r["face_start"], r["corners"]
        size = np.diff(start)
        self.assertTrue((size >= 3).all())
        shard = np.repeat(np.repeat(np.arange(len(r["volume"])), np.diff(r["shard_face"])), size)
        own = np.diff(r["shard_vertex"])[shard]
        self.assertTrue(((corners >= 0) & (corners < own)).all())
        a = corners + r["shard_vertex"][shard]
        after = np.arange(len(a)) + 1
        after[start[1:] - 1] = start[:-1]
        b = a[after]
        key = np.minimum(a, b).astype("i8") * len(r["vertices"]) + np.maximum(a, b)
        edge = np.unique(key, return_inverse=True)[1]
        self.assertTrue((np.bincount(edge, np.where(a < b, 1, -1)) == 0).all(), "not closed")
        self.assertTrue((r["volume"] > 0).all())
        for k in ("vertices", "volume", "center", "hull", "bond_area", "bond_normal"):
            self.assertTrue(np.isfinite(r[k]).all(), k)
        self.assertTrue((r["bond_shards"][:, 0] < r["bond_shards"][:, 1]).all())
        if vertices is None:
            return
        source = np.repeat(r["face_source"], size)
        on = source >= 0
        at = np.einsum("ij,ijk->ik", r["weights"][on], vertices[triangles[source[on]]])
        reach = np.linalg.norm(np.ptp(vertices, axis=0))
        self.assertLess(np.abs(at - r["vertices"][a[on]]).max(), 1e-5 * reach)
        self.assertAlmostEqual(r["volume"].sum() / volume(vertices, triangles), 1, places=6)

    def test_solids(self):
        for name, (v, t) in {"box": box((0, 0, 0), (1, 2, 3)), "torus": torus()}.items():
            for pieces in (1, 2, 30, 200):
                with self.subTest(name, pieces=pieces):
                    r = cut(v, t, pieces=pieces)
                    self.check(r, v, t)
                    self.assertEqual(len(np.unique(r["part"])), 1)
                    self.assertGreaterEqual(len(r["volume"]), pieces)
                    self.assertEqual((r["solid_parts"], r["open_parts"]), (1, 0))

    def test_limbs_come_off_at_the_joint(self):
        foot, stem, bowl = 0.03, 0.2, 0.32
        profile = [(0, 0), (0.1, 0), (0.1, foot), (0.015, foot), (0.015, stem),
                   (0.09, stem), (0.09, bowl), (0, bowl)]  # fmt: skip
        v, t = lathe(profile)
        r = cut(v, t, pieces=12)
        self.check(r, v, t)
        parts = [np.flatnonzero(r["part"] == p) for p in np.unique(r["part"])]
        self.assertEqual(len(parts), 3)
        spans = []
        for shards in parts:
            z = np.concatenate(
                [r["vertices"][r["shard_vertex"][s] : r["shard_vertex"][s + 1], 2] for s in shards]
            )
            spans.append((round(z.min(), 2), round(z.max(), 2)))
        self.assertEqual(sorted(spans), [(0, foot), (foot, stem), (stem, bowl)])
        self.assertIn(1, r["bond_kind"])
        self.assertEqual(len(np.unique(cut(v, t, find_parts=False)["part"])), 1)

    def test_open_surface_gets_a_wall(self):
        v, t = box((0, 0, 0), (1, 1, 1))
        t = t[2:]  # no bottom
        r = cut(v, t, thickness=0.05)
        self.check(r)
        self.assertEqual((r["solid_parts"], r["open_parts"]), (0, 1))
        self.assertLess(r["volume"].sum(), 0.4)
        r = cut(v, t, fill_holes=True)
        self.check(r)
        self.assertAlmostEqual(r["volume"].sum(), 1, places=9)

    def test_separate_pieces_that_touch(self):
        a, t = box((0, 0, 0), (1, 1, 1))
        b, _ = box((1, 0, 0), (2, 1, 1))
        r = cut(np.vstack([a, b]), np.vstack([t, t + 8]), pieces=2)
        self.check(r)
        self.assertEqual(r["bond_kind"].tolist(), [2])
        self.assertAlmostEqual(r["bond_area"][0], 1)
        self.assertAlmostEqual(abs(r["bond_normal"][0, 0]), 1)

    def test_split_vertices(self):
        v, t = torus()
        r = cut(v[t].reshape(-1, 3), np.arange(len(t) * 3).reshape(-1, 3))
        self.check(r)
        self.assertAlmostEqual(r["volume"].sum() / volume(v, t), 1, places=6)

    def test_seeds_and_repeatable(self):
        v, t = box((0, 0, 0), (2, 1, 1))
        r = cut(v, t, seeds=np.array([(0.5, 0.5, 0.5), (1.5, 0.5, 0.5)]))
        self.check(r, v, t)
        self.assertEqual(r["volume"].round(9).tolist(), [1, 1])
        self.assertAlmostEqual(r["bond_area"][0], 1)
        v, t = torus()
        first = culverin.fracture(v, t.astype("i4").copy(), random=5, threads=1)
        self.assertEqual(first, culverin.fracture(v, t.astype("i4").copy(), random=5, threads=6))
        self.assertNotEqual(first, culverin.fracture(v, t.astype("i4").copy(), random=6))

    def test_small_shards_join_a_neighbour(self):
        v, t = torus()
        r = cut(v, t, pieces=100, min_volume=0.01)
        self.check(r, v, t)
        self.assertGreater(r["volume"].min() / r["volume"].sum(), 0.01)

    def test_any_soup(self):
        rng = np.random.default_rng(1)
        done = 0
        for i in range(120):
            v, t = torus(16, 8) if i % 2 else box((0, 0, 0), (1, 1, 0.2))
            v, t = v.copy(), t[rng.random(len(t)) > rng.uniform(0, 0.4)]
            turn = rng.random(len(t)) < rng.uniform(0, 0.5)
            t[turn] = t[turn][:, ::-1]
            extra = rng.integers(0, len(v), (int(rng.integers(0, 40)), 3))
            t = np.vstack([t, extra, t[: i % 5]]).astype("i4")
            v += rng.normal(size=v.shape) * 10 ** rng.uniform(-9, -1)
            if i % 7 == 0:
                v[:, 2] = 0
            try:
                r = cut(v, t, pieces=int(rng.integers(1, 40)), fill_holes=bool(i % 3 == 0))
            except ValueError:
                continue
            self.check(r)
            done += 1
        self.assertGreater(done, 90)

    def test_bad_input(self):
        v, t = box((0, 0, 0), (1, 1, 1))
        v = v.copy()
        for vertices, triangles in (
            (v, t + 1),
            (v, -t),
            (v, t[:0]),
            (v[:0], t),
            (v * np.nan, t),
            (v * 0, t),
            (v.tobytes()[:-1], t),
            (v, t.tobytes()[:-4]),
        ):
            with self.assertRaises(ValueError):
                culverin.fracture(vertices, triangles)
        with self.assertRaises(TypeError):
            culverin.fracture(v)
        for bad in (math.nan, math.inf, -1.0, 1e300):
            self.check(cut(v, t[2:], thickness=bad, weld=bad, min_volume=bad, pieces=5))

    def test_other_threads_keep_running(self):
        v, t = torus(700, 200)
        t = np.ascontiguousarray(t, "i4")
        ticks = []
        worker = threading.Thread(target=culverin.fracture, args=(v, t))
        worker.start()
        while worker.is_alive():
            ticks.append(time.perf_counter())
            time.sleep(0.001)
        worker.join()
        self.assertGreater(len(ticks), 5)


if __name__ == "__main__":
    unittest.main()
