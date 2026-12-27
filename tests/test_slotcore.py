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
                # Where a hole only just grazes a slot, the two halves can
                # nearly touch or overlap. Those ends cannot be judged.
                tip = s.v1 if end > 0 else s.v0
                if any(o is not s and abs(o.u - s.u) < 1e-9 and
                       o.v0 - 0.1 < tip < o.v1 + 0.1 for o in slots):
                    continue
                grown =[(u, v + end * 0.08) for u, v in pts]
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

    def test_nothing_beside_a_hole(self):
        """Two keepouts that meet beside a hole leave no room between them."""
        for k in range(200):
            hole = circle(4.0 + k / 200, 3.5, 0.6, 40)
            wall = sc.Wall([(rect(10, 7), 0.0), (hole, 0.0)])
            for s in sc.make_slots(wall, 1.56, 0.4, 0.78, 0.78, 9):
                self.assertGreater(min(wall.dist((s.u + x, v)) for x, v in
                                       trace(s.profile())), 0.779)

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

    def test_number_of_slots(self):
        for w, count, rib, mh in ((10, 5, 0.5, 0.5), (23.7, 9, 0.31, 1.7),
                                  (10, 1, 0.5, 4.0), (31, 40, 0.2, 0.1)):
            wall = sc.Wall([(rect(w, 6), 0.0)])
            width = sc.slot_width(wall, count, rib, mh)
            s = sc.make_slots(wall, width, rib, mh, 0.5, 9)
            self.assertEqual(len(s), count)
            self.assertAlmostEqual(s[0].u - width / 2, mh)
            self.assertAlmostEqual(s[-1].u + width / 2, w - mh)
            for a, b in zip(s, s[1:]):
                self.assertAlmostEqual(b.u - a.u, width + rib)
        with self.assertRaises(sc.SlotError):
            sc.slot_width(sc.Wall([(rect(10, 6), 0.0)]), 20, 0.5, 0.5)

    def test_too_many(self):
        wall = sc.Wall([(rect(1000, 5), 0.0)])
        with self.assertRaises(sc.SlotError):
            sc.make_slots(wall, 0.1, 0.1, 0.5, 0.5, 1, limit=100)


class Uneven(Base):
    """Faces that are not equally wide everywhere."""

    def flared(self, w=4.48, h=4.0, out=0.07, tall=0.45, right=True):
        """A face w wide whose sides curve out by `out` near the bottom."""
        curve = [(out * (1 - k / 8) ** 2, tall * k / 8) for k in range(9)]
        left = [(-x, y) for x, y in curve]
        side = [(w + x, y) for x, y in curve] if right else [(w, 0)]
        return side + [(w, h), (0, h)] + left[::-1]

    def row(self, loops, count, rib=0.3, mh=0.1, mv=0.5, radius=9):
        wall = sc.Wall([(lp, 0.0) for lp in loops])
        span = sc.usable_span(wall, count, rib, mh, mv, radius)
        width = sc.slot_width(wall, count, rib, mh, None, span)
        slots = sc.make_slots(wall, width, rib, mh, mv, radius, span=span)
        for s in slots:
            for x, v in trace(s.profile()):
                self.assertTrue(wall.inside((s.u + x, v)))
                self.assertGreater(wall.dist((s.u + x, v)), min(mh, mv) - 1e-3)
        for a, b in zip(slots, slots[1:]):
            if b.u - a.u > 1e-6:
                self.assertAlmostEqual(b.u - a.u - width, rib, places=6)
        return wall, slots, width

    def test_flared_corners(self):
        for radius in (0, 9):
            for right in (True, False):
                _, s, width = self.row([self.flared(right=right)], 5,
                                       radius=radius)
                self.assertEqual(len(s), 5)
                self.assertAlmostEqual(width, (4.48 - 0.2 - 1.2) / 5, places=3)
                self.assertAlmostEqual(s[0].u - width / 2, 0.1, places=3)
                self.assertAlmostEqual(s[-1].u + width / 2, 4.38, places=3)
                for k in s:
                    self.assertAlmostEqual(k.v0, 0.5, places=3)
                    self.assertAlmostEqual(k.v1, 3.5, places=3)

    def test_leaning_sides_give_full_height(self):
        _, s, _ = self.row([[(0, 0), (6, 0), (5.8, 5), (0.2, 5)]], 5)
        self.assertEqual(len(s), 5)
        for k in s:
            self.assertGreater(k.v1 - k.v0, 3.99)

    def test_openings_do_not_move_the_ends(self):
        face = self.flared()
        _, a, _ = self.row([face], 5)
        _, b, _ = self.row([face, circle(2.24, 2, 0.15)], 5)
        self.assertAlmostEqual(a[0].u, b[0].u)
        self.assertAlmostEqual(a[-1].u, b[-1].u)

    def test_round_plate(self):
        for count in (3, 6, 11):
            _, s, _ = self.row([circle(0, 0, 5)], count)
            self.assertEqual(len(s), count)
            self.assertAlmostEqual(s[0].u, -s[-1].u, places=2)

    def test_fixed_width_keeps_the_outer_slots(self):
        # At its widest the face has room for 5, elsewhere for 4.
        wall = sc.Wall([(self.flared(), 0.0)])
        s = sc.make_slots(wall, 0.64, 0.3, 0.1, 0.5, 9)
        self.assertEqual(len(s), 4)
        self.assertAlmostEqual(s[0].u + s[-1].u, 4.48, places=6)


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

    def test_number_of_slots(self):
        r = 4.0
        tube = sc.Wall([sc.unroll(self.ring(r, z), r) for z in (0, 8)],
                       2 * math.pi * r)
        arc = [2.0 + math.pi * i / 40 for i in range(41)]
        half = sc.Wall([sc.unroll(
            [(math.remainder(a, 2 * math.pi), 0) for a in arc] +
            [(math.remainder(a, 2 * math.pi), 8) for a in reversed(arc)],
            r)], 2 * math.pi * r)
        for inner in (3.8, 4.0):
            for wall, count in ((tube, 7), (tube, 20), (half, 4), (half, 9)):
                width = sc.slot_width(wall, count, 0.5, 0.6, inner)
                s = sc.make_slots(wall, width, 0.5, 0.6, 0.5, 9, inner)
                self.assertEqual(len(s), count)
                for a, b in zip(s, s[1:]):
                    free = (b.u - a.u) / r - 2 * math.asin(width / 2 / inner)
                    self.assertAlmostEqual(free * inner, 0.5)
                if wall is half:
                    self.assertAlmostEqual(s[0].u - s[0].left,
                                           wall.box[0] + 0.6)
        with self.assertRaises(sc.SlotError):
            sc.slot_width(tube, 2, 0.5, 0.5, 3.8)

    def test_too_wide(self):
        wall = sc.Wall([sc.unroll(self.ring(1, z), 1.0) for z in (0, 8)],
                       2 * math.pi)
        with self.assertRaises(sc.SlotError):
            sc.make_slots(wall, 1.8, 0.2, 0.5, 0.5, 9, 0.9)

    def test_reach(self):
        lo, hi = sc.round_reach(1.0, 3.8, 4.0)
        self.assertAlmostEqual(math.hypot(lo, 0.5), 3.8)
        self.assertEqual(hi, 4.0)


class Joined(unittest.TestCase):
    """Flat walls that run into round ends, around the Z axis."""
    Z = (0.0, 0.0, 1.0)

    def flat(self, key, a, b, n, h=6.0):
        """Flat sheet from a to b (x, y), with edges named by corner."""
        p = [(*a, 0.0), (*b, 0.0), (*b, h), (*a, h)]
        edges = {(key, 'low'): p[:2], ('up', b): p[1:3],
                 (key, 'top'): p[2:], ('up', a): [p[3], p[0]]}
        return sc.Sheet(self.Z, p[0], edges, n=n)

    def arc(self, key, c, r, a0, a1, ends, sign=1.0, h=6.0):
        def ring(z):
            return [(c[0] + r * math.cos(a0 + (a1 - a0) * i / 40),
                     c[1] + r * math.sin(a0 + (a1 - a0) * i / 40), z)
                    for i in range(41)]
        low, top = ring(0.0), ring(h)
        edges = {(key, 'low'): low, (key, 'top'): top,
                 ('up', ends[0]): [low[0], top[0]],
                 ('up', ends[1]): [low[-1], top[-1]]}
        return sc.Sheet(self.Z, (*c, 1.0), edges, radius=r, sign=sign)

    def links(self, sheets):
        out = []
        for i, a in enumerate(sheets):
            for j in range(i + 1, len(sheets)):
                for e in a.edges:
                    if e in sheets[j].edges:
                        out.append((i, j, a.edges[e][0], e))
        return out

    def stadium(self, r, sign, closed):
        """Straight sides 8 long at y = -r and r, round ends."""
        A, B, C, D = (0.0, -r), (8.0, -r), (8.0, r), (0.0, r)
        q = math.pi / 2
        sheets = [self.flat('front', A, B, (0.0, -sign, 0.0)),
                  self.arc('right', (8.0, 0.0), r, -q, q, (B, C), sign),
                  self.flat('back', C, D, (0.0, sign, 0.0))]
        if closed:
            sheets.append(self.arc('left', (0.0, 0.0), r, q, 3 * q, (D, A),
                                   sign))
        strip = sc.Strip(sheets, self.links(sheets))
        strip.lay_out()
        return strip

    def check(self, strip, r, sign, width=1.0, rib=0.5, mh=0.5, mv=0.5,
              depth=0.2, radius=9):
        """Follow every straight cut through the wall and compare it with its
        neighbours, on the front and on the back."""
        wall = strip.wall()
        slots = sc.strip_slots(strip, wall, width, rib, mh, mv, radius, depth)
        self.assertGreater(len(slots), 3)
        slots.sort(key=lambda s: s.u)
        n = 4000
        length = wall.box[2] - wall.box[0]
        rows = [[] for _ in slots]     # open u values, front and back
        for back in (0.0, depth):
            pts = []
            for k in range(n):
                u = wall.box[0] + length * (k + 0.5) / n
                p, m = strip.at((u, 0.0))
                pts.append((u, sc.add(p, m, -back)))
            for s, row in zip(slots, rows):
                p0, n0 = strip.at((s.u, 0.0))
                side = sc.cross(self.Z, n0)
                low, high = strip.reach(s, depth)
                self.assertLess(-low, 3 * (depth + width))
                hit = []
                for u, p in pts:
                    d = sc.add(p, p0, -1.0)
                    if abs(sc.dot(d, side)) > width / 2 or \
                            math.dist(p, p0) > 2 * width:
                        continue
                    h = sc.dot(d, n0)      # cut goes clean through
                    self.assertTrue(low - 1e-9 <= h <= high + 1e-9)
                    hit.append((u, p))
                    off = u - s.u
                    if wall.closed:
                        off = math.remainder(off, wall.period)
                    self.assertTrue(-s.left - 1e-6 <= off <= s.right + 1e-6)
                self.assertTrue(hit)
                row.append(hit)
        gaps = []
        pairs = list(zip(rows, rows[1:]))
        if wall.closed:
            pairs.append((rows[-1], rows[0]))
        for a, b in pairs:
            gaps.append(min(math.dist(p, q) for x, y in zip(a, b)
                            for _, p in x[::3] + x[:1] + x[-1:]
                            for _, q in y[::3] + y[:1] + y[-1:]))
        # The chord of a rib is a little shorter than the rib itself.
        self.assertGreater(min(gaps), rib - rib ** 3 / 24 / (r - depth) ** 2
                           - 1e-3)
        for s in slots:
            self.assertAlmostEqual(s.v0, mv, places=3)
            self.assertAlmostEqual(s.v1, 6 - mv, places=3)
        if not wall.closed:
            a = slots[0].u - slots[0].left - wall.box[0]
            b = wall.box[2] - slots[-1].u - slots[-1].right
            self.assertAlmostEqual(a, b, places=5)
            self.assertGreater(a, mh - 1e-5)
            self.assertLess(a, mh + (width * 1.3 + rib * 1.3))
        return strip, slots, gaps

    def test_round_end(self):
        for sign in (1.0, -1.0):
            for width, crossing in ((1.0, 0), (1.2, 2)):
                strip, slots, gaps = self.check(
                    self.stadium(3.0, sign, False), 3.0, sign, width)
                self.assertEqual(sum(strip.bends(s) for s in slots), crossing)
                self.assertLess(max(gaps), 0.6)

    def test_closed_all_round(self):
        for sign in (1.0, -1.0):
            strip, slots, gaps = self.check(self.stadium(3.0, sign, True),
                                            3.0, sign)
            self.assertAlmostEqual(strip.period, 16 + 6 * math.pi, places=6)
            self.assertLess(max(gaps) - min(gaps), 0.12)

    def random_sizes(self, seed):
        rnd = random.Random(seed)
        for _ in range(4):
            sign = rnd.choice((1.0, -1.0))
            self.check(self.stadium(3.0, sign, rnd.random() < 0.5), 3.0, sign,
                       rnd.uniform(0.3, 2.0), rnd.uniform(0.1, 0.8),
                       rnd.uniform(0.2, 1.0), rnd.uniform(0.2, 1.0),
                       rnd.uniform(0.1, 0.5), rnd.choice((0, 0.1, 9)))

    def test_random_sizes_1(self):
        self.random_sizes(1)

    def test_random_sizes_2(self):
        self.random_sizes(2)

    def test_random_sizes_3(self):
        self.random_sizes(3)

    def test_same_as_a_plain_cylinder(self):
        q = math.pi / 2
        for sign, inner in ((1.0, 2.8), (-1.0, 3.0)):
            strip = sc.Strip([self.arc('a', (0.0, 0.0), 3.0, -q, q,
                                       ((0, -3), (0, 3)), sign)], [])
            strip.lay_out()
            wall = strip.wall()
            got = sc.strip_slots(strip, wall, 1, 0.5, 0.5, 0.5, 9, 0.2)
            wall.period = 6 * math.pi
            want = sc.make_slots(wall, 1, 0.5, 0.5, 0.5, 9, inner)
            self.assertEqual(len(got), len(want))
            for a, b in zip(got, want):
                self.assertAlmostEqual(a.u, b.u, places=5)
                self.assertAlmostEqual(a.v1, b.v1, places=5)
                lo, hi = strip.reach(a, 0.2)
                if sign > 0:
                    self.assertAlmostEqual(
                        3 + lo, sc.round_reach(1, 2.8, 3)[0], places=2)

    def test_number_of_slots(self):
        for sign in (1.0, -1.0):
            for closed in (False, True):
                for count in (8, 13):
                    strip = self.stadium(3.0, sign, closed)
                    wall = strip.wall()
                    width = sc.strip_width(strip, wall, count, 0.4, 0.7, 0.2)
                    s = sc.strip_slots(strip, wall, width, 0.4, 0.7, 0.5, 0,
                                       0.2)
                    self.assertEqual(len(s), count)
                    s.sort(key=lambda k: k.u)
                    for a, b in zip(s, s[1:]):
                        self.assertAlmostEqual(
                            strip.advance(a.u + a.right, 0.4, 0.2),
                            b.u - b.left, places=5)
                    if not closed:
                        self.assertAlmostEqual(s[0].u - s[0].left,
                                               wall.box[0] + 0.7, places=5)
                        self.assertAlmostEqual(s[-1].u + s[-1].right,
                                               wall.box[2] - 0.7, places=5)
        strip = self.stadium(3.0, 1.0, False)
        for count in (1, 200):         # too wide, too many
            with self.assertRaises(sc.SlotError):
                sc.strip_width(strip, strip.wall(), count, 0.4, 0.7, 0.2)

    def test_number_of_slots_with_a_flared_end(self):
        st = self.stadium(3.0, 1.0, False)
        sheets = st.sheets
        sheets[0].edges[('up', (0.0, -3.0))] = [
            (0.0, -3.0, 6.0), (0.0, -3.0, 0.5), (-0.03, -3.0, 0.2),
            (-0.1, -3.0, 0.0)]
        sheets[0].edges[('front', 'low')] = [(-0.1, -3.0, 0.0),
                                             (8.0, -3.0, 0.0)]
        strip = sc.Strip(sheets, self.links(sheets))
        strip.lay_out()
        wall = strip.wall()
        start = strip.sheets[0].flat((0.0, -3.0, 3.0))[0]
        span = sc.usable_span(wall, 13, 0.4, 0.2, 0.5, 9)
        self.assertAlmostEqual(span[0], start, places=3)
        width = sc.strip_width(strip, wall, 13, 0.4, 0.2, 0.2, span)
        s = sc.strip_slots(strip, wall, width, 0.4, 0.2, 0.5, 9, 0.2,
                           span=span)
        self.assertEqual(len(s), 13)
        self.assertAlmostEqual(s[0].u - s[0].left, start + 0.2, places=3)
        self.assertAlmostEqual(s[-1].u + s[-1].right, wall.box[2] - 0.2,
                               places=4)

    def test_too_tight(self):
        strip = self.stadium(0.4, 1.0, False)
        with self.assertRaises(sc.SlotError):
            sc.strip_slots(strip, strip.wall(), 1.0, 0.3, 0.3, 0.3, 9, 0.1)

    def test_solid(self):
        strip = self.stadium(3.0, 1.0, False)
        with self.assertRaises(sc.SlotError):
            sc.strip_slots(strip, strip.wall(), 1.0, 0.3, 0.3, 0.3, 9, 6.0)


class Helpers(unittest.TestCase):
    def test_depth(self):
        t = sc.typical_thickness([0.2, 0.2, 5.0, 0.2, 9.0])
        self.assertEqual(t, 0.2)
        self.assertEqual(sc.pick_depth([5.0], t), 0.2)
        self.assertEqual(sc.pick_depth([0.2, 0.25], t), 0.25)


if __name__ == '__main__':
    unittest.main()
