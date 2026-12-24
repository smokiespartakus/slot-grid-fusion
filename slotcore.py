"""Geometry for Slot Grid, in plain Python with no Fusion dependency.

A wall is described by its outline in flat (u, v) coordinates. For a flat
face these are ordinary in-plane coordinates; for a cylinder the surface is
unrolled, with u running around it and v along the axis. Everything is in cm.

Each column gets a slot as tall as the outline allows. A rounded rectangle is
a plain rectangle swept by a disc of the corner radius, so it keeps `margin`
to the outline exactly when the plain one keeps `margin + radius`. That area
is covered by "keepouts" (convex polygons along the outline), and the free
heights in a column are the gaps between them.

With different horizontal and vertical margins, the smaller one is kept in
every direction this way. The rest of the larger one is added by widening the
column (horizontal) or shortening the gaps (vertical).
"""

import math

EPS = 1e-5                 # 0.0001 mm of slack, so slots that just fit do fit
MITRE = math.radians(20)   # outline corners shallower than this are mitred


class SlotError(Exception):
    """A problem to show to the user."""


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

def chain_loops(polylines, tol=1e-3):
    """Join 3D edge polylines end to end into closed loops of points."""
    left = [list(p) for p in polylines if len(p) > 1]
    loops = []
    while left:
        loop = left.pop()
        while len(loop) < 3 or math.dist(loop[0], loop[-1]) > tol:
            best = min(((math.dist(loop[-1], p[e]), i, e)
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
# Slots
# --------------------------------------------------------------------------

class Slot:
    """One opening: centred on u, from v0 to v1. width and radius are true
    sizes, not unrolled ones."""

    def __init__(self, u, v0, v1, width, radius):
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


def _columns(wall, width, rib, margin, limit):
    """Centre of every column, in u."""
    u0, _, u1, _ = wall.box
    pitch = width + rib
    if wall.closed:
        # Spread evenly round the cylinder, so the row meets up.
        n = math.floor(wall.period / pitch + 1e-9)
        pitch, first = wall.period / max(n, 1), 0.0
    else:
        n = math.floor((u1 - u0 - 2 * margin + rib) / pitch + 1e-6)
        first = (u0 + u1) / 2 - (n - 1) / 2 * pitch
    if n > limit:
        raise SlotError('That is too many slots. Use wider slots.')
    return [first + i * pitch for i in range(n)]


def make_slots(wall, width, rib, margin_h, margin_v, radius, inner=None,
               limit=3000):
    """All slots for a wall. rib is the material left between neighbours,
    margin_h and margin_v what is left beside and above/below a slot.

    inner: for a cylinder, the radius of the inside of the wall. Slots are
    cut straight, so ribs are narrowest there, and that is where the rib
    width is kept."""
    radius = min(radius, width / 2)
    uw, urib = width, rib
    if wall.period:
        if width / 2 > inner * math.sin(1.0):
            raise SlotError('The slots are too wide for this cylinder.')
        r = wall.period / (2 * math.pi)
        uw = 2 * r * math.asin(width / 2 / inner)
        urib = rib * r / inner

    margin = min(margin_h, margin_v)
    extra_v = margin_v - margin
    cuts = wall.keepouts(margin + radius - 2 * EPS)
    half = max(uw / 2 - radius + margin_h - margin, EPS)
    slots = []
    for c in _columns(wall, uw, urib, margin_h, limit):
        lo, hi = c - half, c + half
        blocked = sorted(filter(None, (
            _v_range(poly, lo, hi) for poly, box in cuts
            if box[0] < hi and box[2] > lo)))
        if not blocked:
            continue
        top = blocked[0][1]
        for a, b in blocked[1:]:
            # Shorter than wide is not a vertical slot any more: leave it out.
            low, high = top + extra_v, a - extra_v
            if high > low and high - low + 2 * radius >= width - EPS and \
                    wall.inside((c, (low + high) / 2)):
                slots.append(Slot(c, low - radius, high + radius, width,
                                  radius))
            top = max(top, b)
    return slots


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
