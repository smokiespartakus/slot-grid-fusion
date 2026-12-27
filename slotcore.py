"""Geometry for Slot Grid, in plain Python with no Fusion dependency.

A wall is described by its outline in flat (u, v) coordinates. For a flat
face these are ordinary in-plane coordinates; for a cylinder the surface is
unrolled, with u running around it and v along the axis. Faces that run
smoothly into each other are unrolled together, as a Strip. Everything is in cm.

Each column gets a slot as tall as the outline allows. A rounded rectangle is
a plain rectangle swept by a disc of the corner radius, so it keeps `margin`
to the outline exactly when the plain one keeps `margin + radius`. That area
is covered by "keepouts" (convex polygons along the outline), and the free
heights in a column are the gaps between them.

With different horizontal and vertical margins, the smaller one is kept in
every direction this way. The rest of the larger one is added by widening the
column (horizontal) or shortening the gaps (vertical).
"""

import bisect
import math

EPS = 1e-5                 # 0.0001 mm of slack, so slots that just fit do fit
MIN_WIDTH = 0.05           # narrowest slot, 0.5 mm
MITRE = math.radians(20)   # outline corners shallower than this are mitred


class SlotError(Exception):
    """A problem to show to the user."""


# --------------------------------------------------------------------------
# 3D vectors as plain tuples
# --------------------------------------------------------------------------

def add(a, b, s=1.0):
    return (a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def norm(a):
    n = math.sqrt(dot(a, a))
    return (a[0] / n, a[1] / n, a[2] / n)


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

def _bbox(poly):
    us, vs = [p[0] for p in poly], [p[1] for p in poly]
    return min(us), min(vs), max(us), max(vs)


def _seg_dist(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy)
    t = min(1.0, max(0.0, t))
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)


def _simplify(pts, shift=0.0, tol=1e-5):
    """Remove points that lie on the line between their neighbours, and
    repeated points. `shift` is how far u advances once round the loop."""
    pts = list(pts)
    least = 1 if shift else 3
    changed = True
    while changed and len(pts) > least:
        changed = False
        i = 0
        while i < len(pts) and len(pts) > least:
            n = len(pts)
            a, p, b = pts[i - 1], pts[i], pts[(i + 1) % n]
            if i == 0:
                a = (a[0] - shift, a[1])
            if i == n - 1:
                b = (b[0] + shift, b[1])
            if math.dist(a, p) < tol or (
                    math.dist(a, b) > tol and _seg_dist(p, a, b) < tol):
                del pts[i]
                changed = True
            else:
                i += 1
    return pts


# --------------------------------------------------------------------------
# Wall outline
# --------------------------------------------------------------------------

def chain_loops(polylines, tol=1e-3, period=None):
    """Join edge polylines end to end into closed loops of points. With a
    period the points are (u, v), and u may differ by whole periods."""
    def gap(p, q):
        if period:
            return math.hypot(math.remainder(p[0] - q[0], period), p[1] - q[1])
        return math.dist(p, q)

    left = [list(p) for p in polylines if len(p) > 1]
    loops = []
    while left:
        loop = left.pop()
        while len(loop) < 3 or gap(loop[0], loop[-1]) > tol:
            best = min(((gap(loop[-1], p[e]), i, e)
                        for i, p in enumerate(left) for e in (0, -1)),
                       default=None)
            if best is None or best[0] > tol:
                raise SlotError('A face outline is not closed.')
            nxt = left.pop(best[1])
            loop += (nxt if best[2] == 0 else nxt[::-1])[1:]
        loops.append(loop[:-1])
    return loops


def unroll(loop, radius):
    """Unroll a loop of (angle, z) into (u, v). Returns (points, shift),
    where shift is +/- the circumference if the loop goes round the
    cylinder, else 0."""
    out, a = [], loop[0][0]
    prev = a
    for ang, z in loop + [loop[0]]:
        a += (ang - prev + math.pi) % (2 * math.pi) - math.pi
        prev = ang
        out.append((a * radius, z))
    turns = round((out[-1][0] - out[0][0]) / (2 * math.pi * radius))
    return out[:-1], turns * 2 * math.pi * radius


class Wall:
    """The outline of a wall in (u, v), with the material on the left of
    every segment.

    loops : list of (points, shift), as returned by unroll()
    period: circumference for a cylinder, None for a flat wall
    """

    def __init__(self, loops, period=None):
        self.period = period
        self.closed = any(shift for _, shift in loops)
        loops = [(_simplify(pts, shift), shift) for pts, shift in loops]

        if period:
            # Loops can come out whole turns apart; bring them together.
            def width(lp):
                box = _bbox(lp[0])
                return box[2] - box[0]
            u0 = 0.0 if self.closed else _bbox(max(loops, key=width)[0])[0]
            moved = []
            for pts, shift in loops:
                k = math.floor((_bbox(pts)[0] - u0) / period + 1e-9)
                moved.append(([(u - k * period, v) for u, v in pts], shift))
            loops = moved
        every = [p for pts, _ in loops for p in pts]
        self.box = _bbox(every)
        if self.closed:
            self.box = (0.0, self.box[1], period, self.box[3])

        self.loops = loops
        self.segs = self._all_segs()
        self.loops = [self._oriented(pts, shift) for pts, shift in loops]
        self.segs = self._all_segs()

    def _copies(self):
        return [k * self.period for k in range(-2, 3)] if self.closed else [0.0]

    def _near(self, box):
        """Drop far-away copies of the outline of a closed cylinder."""
        return not self.closed or (box[2] > -self.period and
                                   box[0] < 2 * self.period)

    def _all_segs(self):
        return [((a[0] + d, a[1]), (b[0] + d, b[1]))
                for pts, shift in self.loops
                for a, b in self._loop_segs(pts, shift)
                for d in self._copies()
                if self._near(_bbox([(a[0] + d, 0), (b[0] + d, 0)]))]

    @staticmethod
    def _loop_segs(pts, shift):
        nxt = pts[1:] + [(pts[0][0] + shift, pts[0][1])]
        return list(zip(pts, nxt))

    def _oriented(self, pts, shift):
        a, b = max(self._loop_segs(pts, shift), key=lambda s: math.dist(*s))
        ln = math.dist(a, b)
        mid = (a[0] + (b[0] - a[0]) * 0.4871, a[1] + (b[1] - a[1]) * 0.4871)
        left = (mid[0] - (b[1] - a[1]) / ln * 1e-4,
                mid[1] + (b[0] - a[0]) / ln * 1e-4)
        if self.inside(left):
            return pts, shift
        return pts[::-1], -shift

    def inside(self, p):
        # Count crossings straight up. This also works on a closed cylinder,
        # where the outline never closes in u.
        hit = False
        for a, b in self.segs:
            if (a[0] > p[0]) != (b[0] > p[0]):
                v = a[1] + (p[0] - a[0]) * (b[1] - a[1]) / (b[0] - a[0])
                if v > p[1]:
                    hit = not hit
        return hit

    def outer(self):
        """The wall without the openings in it."""
        def within(p, pts):
            hit = False
            for a, b in zip(pts, pts[1:] + pts[:1]):
                if (a[0] > p[0]) != (b[0] > p[0]) and p[1] < a[1] + (
                        p[0] - a[0]) * (b[1] - a[1]) / (b[0] - a[0]):
                    hit = not hit
            return hit
        keep = [lp for lp in self.loops
                if not any(within(lp[0][0], other[0])
                           for other in self.loops if other is not lp)]
        return self if self.closed or len(keep) == len(self.loops) \
            else Wall(keep, self.period)

    def dist(self, p):
        return min(_seg_dist(p, a, b) for a, b in self.segs)

    def keepouts(self, margin):
        """Convex polygons covering everything within `margin` of the
        outline, on the material side. Each comes with its bounding box."""
        out = []
        for pts, shift in self.loops:
            segs = self._loop_segs(pts, shift)
            dirs = [math.atan2(b[1] - a[1], b[0] - a[0]) for a, b in segs]
            n = len(segs)
            # turn[i] is the turn at the start of segment i; negative turns
            # are corners that stick into the material.
            turn = [(dirs[i] - dirs[i - 1] + math.pi) % (2 * math.pi) - math.pi
                    for i in range(n)]
            polys = []

            def offset(p, ang, r):
                return (p[0] - math.sin(ang) * r, p[1] + math.cos(ang) * r)

            for i, (a, b) in enumerate(segs):
                t0, t1 = turn[i], turn[(i + 1) % n]
                d = dirs[i]
                pa, pb = offset(a, d, margin), offset(b, d, margin)
                if -MITRE <= t0 < 0:
                    pa = offset(a, d - t0 / 2, margin / math.cos(t0 / 2))
                if -MITRE <= t1 < 0:
                    pb = offset(b, d + t1 / 2, margin / math.cos(t1 / 2))
                polys.append([a, b, pb, pa])
                if t0 < -MITRE:
                    k = math.ceil(-t0 / MITRE)
                    step = -t0 / k
                    fan = [a, offset(a, d, margin)]
                    fan += [offset(a, d + step * (j + 0.5),
                                   margin / math.cos(step / 2))
                            for j in range(k)]
                    fan.append(offset(a, d - t0, margin))
                    polys.append(fan)
            for poly in polys:
                for d in self._copies():
                    c = [(u + d, v) for u, v in poly]
                    if self._near(_bbox(c)):
                        out.append((c, _bbox(c)))
        return out


# --------------------------------------------------------------------------
# Strips: flat and round faces that run smoothly into each other
# --------------------------------------------------------------------------

class Sheet:
    """One flat or round face of a strip, and how it unrolls: v runs along
    the strip's axis and u across it, so that u x v points out of the wall.

    axis  : the direction shared by the whole strip
    origin: a point on the plane, or on the axis of the cylinder
    edges : {edge id: 3D points} for the outline of the face
    n     : outward normal of a flat face
    radius: radius of a round face, else 0
    sign  : 1 if the outside of the cylinder is the wall's surface, -1 if the
            inside is
    """

    def __init__(self, axis, origin, edges, n=None, radius=0.0, sign=1.0):
        self.axis, self.edges = axis, edges
        self.origin = add(origin, axis, -dot(origin, axis))
        self.radius, self.sign = radius, sign
        self.shift = 0.0
        if radius:
            # Measure angles from the middle of the face, away from the jump
            # at half a turn.
            x = norm(cross(axis, (1.0, 0.0, 0.0) if abs(axis[0]) < 0.9
                           else (0.0, 1.0, 0.0)))
            self.x, self.y = x, cross(axis, x)
            turns = sorted(self._angle(p) for e in edges.values() for p in e)
            gap, i = max(((turns[k] - turns[k - 1]) % (2 * math.pi), k)
                         for k in range(len(turns)))
            mid = turns[i] + (2 * math.pi - gap) / 2
            self.x = add(tuple(c * math.cos(mid) for c in x), self.y,
                         math.sin(mid))
            self.y = cross(axis, self.x)
        else:
            self.n, self.u = n, cross(axis, n)

    def _angle(self, p):
        d = add(p, self.origin, -1.0)
        return math.atan2(dot(d, self.y), dot(d, self.x))

    def flat(self, p):
        """(u, v) of a 3D point on the face."""
        if self.radius:
            u = self.sign * self.radius * self._angle(p)
        else:
            u = dot(add(p, self.origin, -1.0), self.u)
        return u + self.shift, dot(p, self.axis)

    def at(self, q):
        """3D point and outward normal at (u, v)."""
        u = q[0] - self.shift
        if self.radius:
            a = self.sign * u / self.radius
            out = add(tuple(c * math.cos(a) for c in self.x), self.y,
                      math.sin(a))
            p = add(self.origin, out, self.radius)
            n = tuple(self.sign * c for c in out)
        else:
            p, n = add(self.origin, self.u, u), self.n
        return add(p, self.axis, q[1]), n

    def scale(self, depth):
        """How much a length across the strip shrinks `depth` into the
        wall."""
        return 1 - self.sign * depth / self.radius if self.radius else 1.0


class Strip:
    """Sheets unrolled together. Call lay_out() before placing slots.

    links: (i, j, point, edge id) for sheets i and j that continue in each
           other. The point lies on both surfaces.
    period: length once round, if the strip closes on itself, else None
    """

    def __init__(self, sheets, links):
        self.sheets = sheets
        self.period = None
        placed, todo = {0}, [0]
        sheets[0].shift = 0.0
        while todo:
            i = todo.pop(0)
            for a, b, p, _ in links:
                if i not in (a, b):
                    continue
                j = b if a == i else a
                off = sheets[i].flat(p)[0] - sheets[j].flat(p)[0]
                if j not in placed:
                    sheets[j].shift += off
                    placed.add(j)
                    todo.append(j)
                elif abs(off) > 1e-3:
                    self.period = abs(off)

        hidden = {(k, e) for a, b, _, e in links for k in (a, b)}
        self.lines = [[s.flat(p) for p in pts]
                      for i, s in enumerate(sheets)
                      for e, pts in s.edges.items() if (i, e) not in hidden]
        self.boxes = [_bbox([s.flat(p) for pts in s.edges.values()
                             for p in pts]) for s in sheets]
        self.spans = None

    def wall(self):
        loops = chain_loops(self.lines, period=self.period)
        if not self.period:
            return Wall([(lp, 0.0) for lp in loops])
        r = self.period / (2 * math.pi)
        return Wall([unroll([(u / r, v) for u, v in lp], r) for lp in loops],
                    self.period)

    def lay_out(self):
        """List which sheet lies where along u: (start, sheet, offset)."""
        # A strip that closes on itself is listed for one turn from here.
        self.start = self.boxes[0][0]
        rows = []
        for s, b in zip(self.sheets, self.boxes):
            if not self.period:
                rows.append((b[0], b[2], s, 0.0))
                continue
            d = -math.floor((b[0] - self.start) / self.period + 1e-6) \
                * self.period
            rows += [(b[0] + k, b[2] + k, s, k) for k in (d, d - self.period)]
        rows.sort(key=lambda r: r[:2])
        spans, end = [], -math.inf
        for u0, u1, s, d in rows:
            if spans and end - u0 > 1e-3:
                _, t, e = spans[-1]
                u = (u0 + min(u1, end)) / 2
                if math.dist(s.at((u - d, 0.0))[0],
                             t.at((u - e, 0.0))[0]) > 1e-3:
                    raise SlotError('Different curves lie above each other.')
            if u1 > end + 1e-6:
                spans.append((max(u0, end), s, d))
                end = u1
        self.spans = spans
        self.starts = [s[0] for s in spans]

    def _span(self, u):
        """(index in spans, u moved to where the spans are)"""
        if self.period:
            u = self.start + (u - self.start) % self.period
        return max(bisect.bisect_right(self.starts, u) - 1, 0), u

    def sheet(self, u):
        return self.spans[self._span(u)[0]][1]

    def at(self, q):
        """3D point and outward normal at (u, v)."""
        i, u = self._span(q[0])
        _, sheet, d = self.spans[i]
        return sheet.at((u - d, q[1]))

    def edge(self, c, side, half, depth):
        """How far, in u, a straight cut centred on c reaches to one side
        (-1 or 1). half is half its true width. Looks at the front of the
        wall and at its back, `depth` further in, and takes the larger."""
        p0, n0 = self.at((c, 0.0))
        across = cross(self.sheets[0].axis, n0)
        reach = 0.0
        for d in (0.0, depth):
            u = c
            for _ in range(60):
                p, n = self.at((u, 0.0))
                turn = dot(n, n0)
                if turn < math.cos(1.0):
                    raise SlotError('The slots are too wide for this curve.')
                x = side * dot(add(add(p, n, -d), p0, -1.0), across)
                if abs(half - x) < 1e-8:
                    break
                u += side * (half - x) / (turn * self.sheet(u).scale(d))
            reach = max(reach, side * (u - c))
        return reach

    def advance(self, u, rib, depth):
        """The u that lies a rib further on, measured where the wall is
        narrowest: at the inside of a curve."""
        while True:
            i, w = self._span(u)
            scale = min(1.0, self.spans[i][1].scale(depth))
            if i + 1 < len(self.spans):
                room = self.starts[i + 1] - w
            else:
                room = self.start + self.period - w if self.period \
                    else math.inf
            if rib <= room * scale:
                return u + rib / scale
            rib -= room * scale
            u += room + 1e-9

    def bends(self, slot):
        """True if the slot crosses from one surface to another."""
        first = self.sheet(slot.u - slot.left)
        return any(self.sheet(u) is not first
                   for u in (slot.u, slot.u + slot.right))

    def reach(self, slot, depth, steps=32):
        """Where a straight cutter must start and end to pass through the
        wall, measured along the normal at the middle of the slot."""
        p0, n0 = self.at((slot.u, 0.0))
        low, high, bulge = 0.0, 0.0, 0.0
        step = (slot.left + slot.right) / steps
        for k in range(steps + 1):
            u = slot.u - slot.left + k * step
            p, n = self.at((u, 0.0))
            h = dot(add(p, p0, -1.0), n0)
            low = min(low, h - depth * dot(n, n0))
            high = max(high, h)
            r = self.sheet(u).radius
            if r:              # what the wall can bulge between two steps
                bulge = max(bulge, (r + depth) * (step / r) ** 2 / 8)
        return low - bulge, high + bulge


# --------------------------------------------------------------------------
# Slots
# --------------------------------------------------------------------------

class Slot:
    """One opening: centred on u, from v0 to v1. width and radius are true
    sizes, not unrolled ones. left and right are how far it reaches in u."""

    def __init__(self, u, v0, v1, width, radius, left, right):
        self.left, self.right = left, right
        self.u, self.v0, self.v1 = u, v0, v1
        self.width, self.radius = width, radius

    def centreline(self):
        """Points to measure the wall at. Several, spread unevenly, so that
        a shelf behind the wall cannot be under most of them."""
        return [(self.u, self.v0 + (self.v1 - self.v0) * k)
                for k in (0.08, 0.27, 0.46, 0.71, 0.92)]

    def rim(self):
        """Points around the edge of the slot."""
        h, r = self.width / 2, self.radius
        return [(self.u, self.v0), (self.u, self.v1)] + \
               [(self.u + s * h, v) for s in (-1, 1)
                for v in (self.v0 + r, self.v1 - r)]

    def profile(self):
        """Outline as segments (start, end, centre, middle), counter-
        clockwise, with x measured from the middle of the slot. centre and
        middle are None for straight segments."""
        h, r = self.width / 2, self.radius
        x, lo, hi = h - r, self.v0 + r, self.v1 - r
        if r < EPS:
            c = [(-h, self.v0), (h, self.v0), (h, self.v1), (-h, self.v1)]
            return [(c[i], c[(i + 1) % 4], None, None) for i in range(4)]
        if hi - lo < EPS:
            lo = hi = (lo + hi) / 2
        # (centre, start angle, sweep), in degrees
        if x < EPS:
            arcs = [((0.0, lo), 180, 180), ((0.0, hi), 0, 180)]
            r = h
        else:
            arcs = [((x, lo), 270, 90), ((x, hi), 0, 90),
                    ((-x, hi), 90, 90), ((-x, lo), 180, 90)]

        def at(c, deg):
            # Exact at quarter turns, so that corners meet exactly.
            q = {0: (1, 0), 90: (0, 1), 180: (-1, 0), 270: (0, -1)}
            a = math.radians(deg)
            dx, dy = q.get(deg % 360) or (math.cos(a), math.sin(a))
            return (c[0] + r * dx, c[1] + r * dy)

        out = []
        for i, (c, a, sweep) in enumerate(arcs):
            end = at(c, a + sweep)
            out.append((at(c, a), end, c, at(c, a + sweep / 2)))
            c2, a2, _ = arcs[(i + 1) % len(arcs)]
            nxt = at(c2, a2)
            if math.dist(end, nxt) > EPS / 2:
                out.append((end, nxt, None, None))
        return out


def _v_range(poly, u0, u1):
    """Lowest and highest v of a convex polygon between u0 and u1."""
    vs = [v for u, v in poly if u0 <= u <= u1]
    for i in range(len(poly)):
        a, b = poly[i - 1], poly[i]
        for u in (u0, u1):
            if (a[0] - u) * (b[0] - u) < 0:
                vs.append(a[1] + (u - a[0]) * (b[1] - a[1]) / (b[0] - a[0]))
    return (min(vs), max(vs)) if vs else None


def _columns(wall, width, rib, margin, limit, fewer=0):
    """Centre of every column, in u. fewer: leave out this many."""
    u0, _, u1, _ = wall.box
    pitch = width + rib
    if wall.closed:
        # Spread evenly round the cylinder, so the row meets up.
        n = math.floor(wall.period / pitch + 1e-9)
        pitch, first = wall.period / max(n, 1), 0.0
    else:
        n = math.floor((u1 - u0 - 2 * margin + rib) / pitch + 1e-6)
        n = max(n - fewer, 0)
        first = (u0 + u1) / 2 - (n - 1) / 2 * pitch
    if n > limit:
        raise SlotError('That is too many slots. Use wider slots.')
    return [first + i * pitch for i in range(n)]


def make_slots(wall, width, rib, margin_h, margin_v, radius, inner=None,
               limit=3000, span=None):
    """All slots for a wall. rib is the material left between neighbours,
    margin_h and margin_v what is left beside and above/below a slot.
    span: from usable_span(), to fill exactly that part.

    inner: for a cylinder, the radius of the inside of the wall. Slots are
    cut straight, so ribs are narrowest there, and that is where the rib
    width is kept."""
    uw, urib = width, rib
    if wall.period:
        if width / 2 > inner * math.sin(1.0):
            raise SlotError('The slots are too wide for this cylinder.')
        r = wall.period / (2 * math.pi)
        uw = 2 * r * math.asin(width / 2 / inner)
        urib = rib * r / inner

    def columns(fewer):
        if span and not wall.closed:
            n = round((span[1] - span[0] - 2 * margin_h + urib) / (uw + urib))
            first = span[0] + margin_h + uw / 2
            centres = [first + i * (uw + urib) for i in range(n)]
        else:
            centres = _columns(wall, uw, urib, margin_h, limit, fewer)
        return [(c, uw / 2, uw / 2) for c in centres]
    return _best_fill(wall, columns, width, margin_h, margin_v, radius,
                      bool(span))


def _best_fill(wall, columns, width, margin_h, margin_v, radius, exact):
    """Fill as many columns as there is room for at the widest part of the
    wall, or one fewer if that opens more: where the wall is narrower, the
    outer two may not fit. Openings in the wall do not count for this."""
    many = columns(0)
    if many and not exact and not wall.closed:
        outer = wall.outer()

        def opened(cols):
            return sum(s.v1 - s.v0 for s in _fill(
                outer, cols, width, margin_h, margin_v, radius))
        few = columns(1)
        if opened(few) > opened(many) + 1e-6:
            many = few
    return _fill(wall, many, width, margin_h, margin_v, radius)


def usable_span(wall, count, rib, margin_h, margin_v, radius):
    """The part of the wall, in u, that `count` slots should fill. That is all
    of it if the sides are straight. Where the wall is narrower than at its
    widest, slots at the very ends would be short or not fit at all, so the
    ends move in to where all slots fit and together open the most."""
    if wall.closed:
        return None
    outer = wall.outer()
    u0, _, u1, _ = outer.box

    def score(left, right):
        """(columns with a slot, total height x width, is it level)"""
        a, b = u0 + left + margin_h, u1 - right - margin_h
        width = (b - a - (count - 1) * rib) / count
        if width < MIN_WIDTH:
            return 0, 0.0, False
        slots = _fill(outer, [(a + width / 2 + i * (width + rib), width / 2,
                               width / 2) for i in range(count)],
                      width, margin_h, margin_v, radius)
        tall = [s.v1 - s.v0 for s in slots]
        return (len({s.u for s in slots}), round(sum(tall) * width, 6),
                len(tall) == count and max(tall) - min(tall) < 1e-4)

    if score(0.0, 0.0)[2]:
        return u0, u1

    def search(at):
        """Best inset: a coarse look, then ever closer around the best."""
        lo, hi, n, best = 0.0, 0.4 * (u1 - u0), 16, None
        for _ in range(8):
            step = (hi - lo) / n
            for i in range(n + 1):
                x = lo + i * step
                found = at(x)[:2] + (-x,)
                if best is None or found > best:
                    best = found
            lo, hi, n = max(0.0, -best[2] - step), -best[2] + step, 8
        return -best[2]

    left = right = search(lambda x: score(x, x))
    left = search(lambda x: score(x, right))
    right = search(lambda x: score(left, x))
    # A hair more, so that rounding cannot push a slot into the margin.
    return (u0 + left + (1e-5 if left else 0.0),
            u1 - right - (1e-5 if right else 0.0))


def _fill(wall, columns, width, margin_h, margin_v, radius):
    """The slots in every column. A column is (centre, reach to the left,
    reach to the right), in u."""
    radius = min(radius, width / 2)
    margin = min(margin_h, margin_v)
    extra_v = margin_v - margin
    cuts = wall.keepouts(margin + radius - 2 * EPS)
    slots = []
    for c, left, right in columns:
        lo = c - max(left - radius + margin_h - margin, EPS)
        hi = c + max(right - radius + margin_h - margin, EPS)
        blocked = sorted(filter(None, (
            _v_range(poly, lo, hi) for poly, box in cuts
            if box[0] < hi and box[2] > lo)))
        if not blocked:
            continue
        top = blocked[0][1]
        for a, b in blocked[1:]:
            # Shorter than wide is not a vertical slot any more: leave it out.
            low, high = top + extra_v, a - extra_v
            # A gap of next to nothing is only rounding between two keepouts.
            if high - low > EPS and high - low + 2 * radius >= width - EPS and \
                    wall.inside((c, (low + high) / 2)):
                slots.append(Slot(c, low - radius, high + radius, width,
                                  radius, left, right))
            top = max(top, b)
    return slots


def slot_width(wall, count, rib, margin_h, inner=None, span=None):
    """Width at which `count` slots fill the wall exactly, with a rib between
    neighbours and margin_h at both ends. inner as for make_slots, span from
    usable_span()."""
    u0, u1 = span or (wall.box[0], wall.box[2])
    scale = 1.0
    if wall.period:
        r = wall.period / (2 * math.pi)
        scale = r / inner
    if wall.closed:
        free = wall.period - count * rib * scale
    else:
        free = u1 - u0 - 2 * margin_h \
            - (count - 1) * rib * scale
    width = free / count
    if wall.period and width > 0:
        if width / (2 * r) > 1.0:
            raise SlotError('The slots are too wide for this cylinder. Use '
                            'more slots.')
        width = 2 * inner * math.sin(width / (2 * r))
    return _checked(width, count)


def _checked(width, count):
    if width < MIN_WIDTH:
        raise SlotError('No room for {} slots with this margin and rib '
                        'width.'.format(count))
    return width


class _Row:
    """Places slots of one width side by side along a strip. A column is
    (centre, reach to the left, reach to the right), in u."""

    def __init__(self, strip, width, depth, limit=math.inf):
        self.strip, self.half = strip, width / 2
        self.depth, self.limit = depth, limit

    def after(self, start):
        """The column whose left side is at start."""
        c = start + self.half
        for _ in range(60):
            nxt = start + self.strip.edge(c, -1, self.half, self.depth)
            done, c = abs(nxt - c) < 1e-8, nxt
            if done:
                break
        return c, c - start, self.strip.edge(c, 1, self.half, self.depth)

    def first(self):
        """Where to start on a strip that closes on itself: in the middle of
        a flat part."""
        sheets, boxes = self.strip.sheets, self.strip.boxes
        i = next((i for i, s in enumerate(sheets) if not s.radius), 0)
        c = (boxes[i][0] + boxes[i][2]) / 2
        return (c, self.strip.edge(c, -1, self.half, self.depth),
                self.strip.edge(c, 1, self.half, self.depth))

    def fill(self, col, rib, end, count=math.inf):
        """Columns from col on, up to `count` or until `end` is passed, and
        the one that would come next."""
        cols = []
        while len(cols) < count and col[0] + col[2] <= end + 1e-6:
            cols.append(col)
            if len(cols) > self.limit:
                raise SlotError('That is too many slots. Use wider slots.')
            col = self.after(self.strip.advance(col[0] + col[2], rib,
                                                self.depth))
        return cols, col


def _check_hollow(strip, depth):
    if any(s.radius and s.sign > 0 and depth > 0.95 * s.radius
           for s in strip.sheets):
        raise SlotError('The curved part is solid, or its wall is too thick '
                        'to cut.')


def strip_width(strip, wall, count, rib, margin_h, depth=0.0, span=None):
    """slot_width() for a strip."""
    u0, u1 = span or (wall.box[0], wall.box[2])
    _check_hollow(strip, depth)

    def excess(width):
        """How far `count` slots run past the end."""
        row = _Row(strip, width, depth)
        if wall.closed:
            first = row.first()
            _, nxt = row.fill(first, rib, math.inf, count)
            return nxt[0] - first[0] - wall.period
        cols, _ = row.fill(row.after(u0 + margin_h), rib, math.inf, count)
        return cols[-1][0] + cols[-1][2] - (u1 - margin_h)

    lo, hi = 0.0, (u1 - u0) / count
    for _ in range(36):
        mid = (lo + hi) / 2
        try:
            fits = excess(mid) <= 0
        except SlotError:          # too wide for the curve
            fits = False
        lo, hi = (mid, hi) if fits else (lo, mid)
    _checked(lo, count)
    try:
        excess(lo + 1e-6)
    except SlotError:
        raise SlotError('The slots are too wide for this curve. Use more '
                        'slots.')
    return lo - 1e-7               # so that the last one surely fits


def strip_slots(strip, wall, width, rib, margin_h, margin_v, radius,
                depth=0.0, limit=3000, span=None):
    """All slots for a strip. depth is the thickness of its curved walls. The
    slots are not evenly spaced in u: ribs keep their width where they are
    narrowest, and that differs between flat and round parts."""
    _check_hollow(strip, depth)
    row = _Row(strip, width, depth, limit)
    if wall.closed:
        # Widen the ribs until the row meets up.
        first = row.first()
        goal = first[0] + wall.period
        cols, _ = row.fill(first, rib, goal + first[2])
        n = len(cols) - 1      # the last one becomes the first again
        lo, hi = rib, rib + wall.period
        for _ in range(60):
            if n < 1 or hi - lo < 1e-9:
                break
            mid = (lo + hi) / 2
            cols, nxt = row.fill(first, mid, math.inf, n)
            lo, hi = (mid, hi) if nxt[0] < goal else (lo, mid)
        cols = [(c % wall.period, a, b) for c, a, b in cols[:n]]
        return _fill(wall, cols, width, margin_h, margin_v, radius)

    u0, u1 = span or (wall.box[0], wall.box[2])
    start, end = u0 + margin_h, u1 - margin_h
    full, _ = row.fill(row.after(start), rib, end)

    def columns(fewer):
        """The same space at both ends."""
        cols, n, t = [], max(len(full) - fewer, 0), 0.0
        for _ in range(40 if n else 0):
            cols, _ = row.fill(row.after(start + t), rib, math.inf, n)
            off = (end - cols[-1][0] - cols[-1][2] - t) / 2
            t += off
            if abs(off) < 1e-7:
                break
        return cols
    return _best_fill(wall, columns, width, margin_h, margin_v, radius,
                      bool(span))


def typical_thickness(samples):
    """Median, so a few rays that run into a shelf or a corner do not count."""
    s = sorted(samples)
    return s[(len(s) - 1) // 2]


def pick_depth(samples, typical):
    """Deepest sample that still looks like the wall itself."""
    near = [s for s in samples if s <= 1.5 * typical]
    return max(near) if near else typical


def round_reach(width, lo, hi):
    """How far from the axis a straight cutter must start and end to pass
    through a cylinder wall between radius lo and hi."""
    return math.sqrt(lo * lo - width * width / 4), hi
