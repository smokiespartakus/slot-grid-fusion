"""Run with:  python tests/test_slotcore.py   (no Fusion needed)"""
import math
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import slotcore as sc


def circle(cu, cv, r, n=72):
    return [(cu + r * math.cos(2 * math.pi * i / n),
             cv + r * math.sin(2 * math.pi * i / n)) for i in range(n)]


def rect(w, h):
    return [(0, 0), (w, 0), (w, h), (0, h)]


def trace(profile, n=12):
    """Points along a profile, checking that arcs are true arcs."""
    pts = []
    for a, b, c, mid in profile:
        if c is None:
            pts += [(a[0] + (b[0] - a[0]) * k / n, a[1] + (b[1] - a[1]) * k / n)
                    for k in range(n)]
            continue
        r = math.dist(a, c)
        assert abs(math.dist(b, c) - r) < 1e-9
        assert abs(math.dist(mid, c) - r) < 1e-9
        a0 = math.atan2(a[1] - c[1], a[0] - c[0])
        sweep = (math.atan2(b[1] - c[1], b[0] - c[0]) - a0) % (2 * math.pi)
        half = (math.atan2(mid[1] - c[1], mid[0] - c[0]) - a0) % (2 * math.pi)
        assert abs(half - sweep / 2) < 1e-6
        pts += [(c[0] + r * math.cos(a0 + sweep * k / n),
                 c[1] + r * math.sin(a0 + sweep * k / n)) for k in range(n)]
    return pts


class Base(unittest.TestCase):
    def check(self, wall, slots, margin, rib, scale=1.0):
        """Every slot keeps the margin, and cannot be made much taller.
        (Keepouts go up to 1.5% too far at corners, hence the 0.08.)"""
        for s in slots:
            prof = s.profile()
            for i, seg in enumerate(prof):
                self.assertLess(math.dist(prof[i - 1][1], seg[0]), 1e-9)
            pts = [(s.u + x * scale, v) for x, v in trace(prof)]
            for p in pts:
                self.assertTrue(wall.inside(p))
                self.assertGreater(wall.dist(p), margin - 1e-3)
            for end in (1, -1):
                grown = [(u, v + end * 0.08) for u, v in pts]
                self.assertLess(min(wall.dist(p) for p in grown), margin)
        for a, b in zip(slots, slots[1:]):
            if b.u - a.u > 1e-9:
                self.assertGreaterEqual(b.u - a.u, a.width + rib - 1e-6)


class Flat(Base):
    def slots(self, loops, width=1.0, rib=0.5, margin=0.5, radius=9):
        wall = sc.Wall([(lp, 0.0) for lp in loops])
        out = sc.make_slots(wall, width, rib, margin, margin, radius)
        self.check(wall, out, margin, rib)
        return out

    def test_rectangle(self):
        for radius in (0, 0.2, 9):
            for loop in (rect(10, 6), rect(10, 6)[::-1]):
                s = self.slots([loop], radius=radius)
                self.assertEqual(len(s), 6)
                self.assertAlmostEqual(s[0].u + s[-1].u, 10)
                for k in s:
                    self.assertAlmostEqual(k.v0, 0.5, places=4)
                    self.assertAlmostEqual(k.v1, 5.5, places=4)

    def test_exact_fit(self):
        for radius in (0, 0.2, 9):
            self.assertEqual(len(self.slots([rect(5, 6)], radius=radius)), 3)
            self.assertEqual(len(self.slots([rect(2, 2)], radius=radius)), 1)
            self.assertEqual(self.slots([rect(1.99, 6)], radius=radius), [])
            self.assertEqual(self.slots([rect(6, 1.99)], radius=radius), [])

    def test_corner_on_the_centre_of_a_column(self):
        gable = [(0, 0), (5, 0), (10, 0), (10, 4), (5, 7), (0, 4)]
        s = self.slots([gable, circle(5, 2, 0.3)], rib=1.0)
        self.assertGreater(max(k.v1 for k in s), 5.5)
        notch = [(0, 0), (10, 0), (10, 6), (5, 3), (0, 6)]
        self.slots([notch], rib=1.0)

    def test_window_splits_a_column(self):
        s = self.slots([rect(10, 12), [(3, 5), (7, 5), (7, 7), (3, 7)]])
        us = [round(k.u, 6) for k in s]
        self.assertGreater(len(us), len(set(us)))

    def test_step_and_slope(self):
        self.slots([[(0, 0), (12, 0), (12, 4), (5, 4), (4, 8), (0, 8)]])

    def test_round_plate(self):
        for radius in (0, 0.2, 9):
            self.slots([circle(0, 0, 5)], radius=radius)

    def test_random(self):
        rnd = random.Random(3)
        for _ in range(60):
            self.slots([[(0, 0), (11, rnd.uniform(-2, 1)),
                         (rnd.uniform(7, 11), 8), (1, rnd.uniform(5, 9))],
                        circle(rnd.uniform(4, 6), 3.5, 0.6, 40)],
                       rnd.uniform(0.3, 2), rnd.uniform(0.1, 1),
                       rnd.uniform(0.1, 0.8), rnd.choice((0, 0.1, 9)))

    def test_two_margins(self):
        wall = sc.Wall([(rect(10, 8), 0.0)])
        for radius in (0, 0.2, 9):
            for mh, mv, n in ((2, 0.5, 4), (0.5, 2, 6), (1.75, 1.25, 4)):
                s = sc.make_slots(wall, 1, 0.5, mh, mv, radius)
                self.assertEqual(len(s), n)
                self.assertGreaterEqual(s[0].u - 0.5, mh - 1e-4)
                for k in s:
                    self.assertAlmostEqual(k.v0, mv, places=4)
                    self.assertAlmostEqual(k.v1, 8 - mv, places=4)

    def test_two_margins_any_outline(self):
        rnd = random.Random(5)
        found = 0
        for _ in range(60):
            wall = sc.Wall([(lp, 0.0) for lp in (
                [(0, 0), (11, rnd.uniform(-2, 1)), (rnd.uniform(7, 11), 8),
                 (1, rnd.uniform(5, 9))],
                circle(rnd.uniform(4, 6), 3.5, 0.6, 40))])
            mh, mv = rnd.uniform(0.1, 1.5), rnd.uniform(0.1, 1.5)
            for s in sc.make_slots(wall, rnd.uniform(0.3, 1.5), 0.3, mh, mv,
                                   rnd.choice((0, 0.1, 9))):
                found += 1
                for x, v in trace(s.profile()):
                    p = (s.u + x, v)
                    self.assertGreater(wall.dist(p), min(mh, mv) - 1e-3)
                    for k in range(-10, 11):
                        t = k / 10 * 0.999
                        self.assertTrue(wall.inside((p[0] + t * mh, v)))
                        self.assertTrue(wall.inside((p[0], v + t * mv)))
        self.assertGreater(found, 50)

    def test_too_many(self):
        wall = sc.Wall([(rect(1000, 5), 0.0)])
        with self.assertRaises(sc.SlotError):
            sc.make_slots(wall, 0.1, 0.1, 0.5, 0.5, 1, limit=100)


class Round(Base):
    def ring(self, r, z, n=60):
        return [(2 * math.pi * i / n - math.pi, z) for i in range(n)]

    def check_ribs(self, slots, r, inner, rib):
        for a, b in zip(slots, slots[1:]):
            free = (b.u - a.u) / r - 2 * math.asin(a.width / 2 / inner)
            self.assertGreaterEqual(free * inner, rib - 1e-6)

    def test_full_tube(self):
        r = 4.0
        wall = sc.Wall([sc.unroll(self.ring(r, z), r) for z in (0, 8)],
                       2 * math.pi * r)
        for inner in (3.8, 4.0):
            s = sc.make_slots(wall, 1, 0.5, 0.5, 0.5, 9, inner)
            self.check(wall, s, 0.5, 0.5)
            self.check_ribs(s, r, inner, 0.5)
            step = {round(b.u - a.u, 9) for a, b in zip(s, s[1:])}
            step.add(round(wall.period - s[-1].u + s[0].u, 9))
            self.assertEqual(len(step), 1)

    def test_half_tube_across_the_seam(self):
        r = 4.0
        arc = [2.0 + math.pi * i / 40 for i in range(41)]
        pts = [(math.remainder(a, 2 * math.pi), 0) for a in arc] + \
              [(math.remainder(a, 2 * math.pi), 8) for a in reversed(arc)]
        wall = sc.Wall([sc.unroll(pts, r)], 2 * math.pi * r)
        s = sc.make_slots(wall, 1, 0.5, 0.5, 0.5, 9, 3.8)
        self.assertEqual(len(s), 7)
        self.check(wall, s, 0.5, 0.5)
        self.check_ribs(s, r, 3.8, 0.5)

    def test_too_wide(self):
        wall = sc.Wall([sc.unroll(self.ring(1, z), 1.0) for z in (0, 8)],
                       2 * math.pi)
        with self.assertRaises(sc.SlotError):
            sc.make_slots(wall, 1.8, 0.2, 0.5, 0.5, 9, 0.9)

    def test_reach(self):
        lo, hi = sc.round_reach(1.0, 3.8, 4.0)
        self.assertAlmostEqual(math.hypot(lo, 0.5), 3.8)
        self.assertEqual(hi, 4.0)


class Helpers(unittest.TestCase):
    def test_depth(self):
        t = sc.typical_thickness([0.2, 0.2, 5.0, 0.2, 9.0])
        self.assertEqual(t, 0.2)
        self.assertEqual(sc.pick_depth([5.0], t), 0.2)
        self.assertEqual(sc.pick_depth([0.2, 0.25], t), 0.25)


if __name__ == '__main__':
    unittest.main()
