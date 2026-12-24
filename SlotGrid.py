"""Slot Grid - Fusion add-in.

Cuts a row of vertical rounded slots through the walls you select. Works on
flat and cylindrical faces. A solid margin is kept along every edge of a face,
and every slot is as tall as that margin allows.

The outline and slot maths live in slotcore.py. This file reads faces from
Fusion, measures the wall behind them, and cuts the result.
"""

import importlib
import json
import math
import os
import traceback

import adsk.core
import adsk.fusion

from . import slotcore
importlib.reload(slotcore)     # pick up edits on Stop / Run

CMD_ID = 'SlotGrid_CutSlotGridCmd'
CMD_NAME = 'Slot Grid'
CMD_DESC = 'Cut a row of vertical rounded slots through the selected walls.'
PANEL_ID = 'SolidModifyPanel'

OVER = 0.001           # cutters stick out 0.01 mm so the cut is clean
STROKE_TOL = 0.002     # curved outlines are followed to within 0.02 mm
MAX_SLOTS = 1000

_app = None
_ui = None
_handlers = []

# Last-used settings, so the dialog reopens with what you used before (cm).
_last = {'width': 1.0, 'rib': 0.5, 'margin_h': 0.5, 'margin_v': 0.5,
         'full': True, 'radius': 0.2, 'turn': False, 'preview': True}


def _version():
    """Version from the manifest, so it is defined in one place."""
    try:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            'SlotGrid.manifest')
        with open(path, encoding='utf-8') as f:
            return json.load(f).get('version', '?')
    except Exception:
        return '?'


# --------------------------------------------------------------------------
# Small vector helpers on plain tuples
# --------------------------------------------------------------------------

def _add(a, b, s=1.0):
    return (a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _norm(a):
    n = math.sqrt(_dot(a, a))
    return (a[0] / n, a[1] / n, a[2] / n)


def _pt(a):
    return adsk.core.Point3D.create(a[0], a[1], a[2])


def _vec(a):
    return adsk.core.Vector3D.create(a[0], a[1], a[2])


def _tup(p):
    return (p.x, p.y, p.z)


# --------------------------------------------------------------------------
# Reading faces
# --------------------------------------------------------------------------

class _Patch:
    """Selected faces of one body that lie on the same plane or cylinder.
    They are treated as one wall, so the row runs across the edges between
    them."""

    def __init__(self, body, face):
        self.body = body
        self.faces = [face]
        geo = face.geometry
        self.round = (geo.surfaceType ==
                      adsk.core.SurfaceTypes.CylinderSurfaceType)

        # Find which way is out of the material.
        p = _tup(face.pointOnFace)
        if self.round:
            self.origin = _tup(geo.origin)
            self.axis = _norm(_tup(geo.axis))
            self.radius = geo.radius
            d = _add(p, self.origin, -1.0)
            n = _norm(_add(d, self.axis, -_dot(d, self.axis)))
        else:
            self.origin = _tup(geo.origin)
            n = _norm(_tup(geo.normal))
        inside = adsk.fusion.PointContainment.PointInsidePointContainment
        self.sign = -1.0 if body.pointContainment(
            _pt(_add(p, n, 0.001))) == inside else 1.0
        if not self.round:
            self.n = (n[0] * self.sign, n[1] * self.sign, n[2] * self.sign)

    def same_wall(self, other):
        if self.body != other.body or self.round != other.round:
            return False
        off = _add(other.origin, self.origin, -1.0)
        if not self.round:
            return (_dot(self.n, other.n) > 1 - 1e-9 and
                    abs(_dot(off, self.n)) < 1e-4)
        off = _add(off, self.axis, -_dot(off, self.axis))
        return (self.sign == other.sign and
                abs(_dot(self.axis, other.axis)) > 1 - 1e-9 and
                abs(self.radius - other.radius) < 1e-4 and
                math.sqrt(_dot(off, off)) < 1e-4)


def _collect(sel):
    """Group the selected faces into patches, in their own component's
    coordinates."""
    patches, seen = [], []
    for i in range(sel.selectionCount):
        face = adsk.fusion.BRepFace.cast(sel.selection(i).entity)
        if not face:
            continue
        if face.assemblyContext:
            face = face.nativeObject
        body = face.body
        if any(f.tempId == face.tempId and f.body == body for f in seen):
            continue           # same face picked through two occurrences
        seen.append(face)
        new = _Patch(body, face)
        for p in patches:
            if p.same_wall(new):
                p.faces.append(face)
                break
        else:
            patches.append(new)
    return patches


def _outline(patch):
    """Outline of the patch as closed 3D loops, plus the direction of its
    longest straight edge (or None). Edges used twice are not outline: they
    lie between two selected faces, or are the seam of a cylinder."""
    uses = {}
    for face in patch.faces:
        for loop in face.loops:
            for co in loop.coEdges:
                edge = co.edge
                uses.setdefault(edge.tempId, [edge, 0])[1] += 1

    lines, longest, along = [], 0.0, None
    for edge, n in uses.values():
        if n != 1:
            continue
        ev = edge.evaluator
        ok, t0, t1 = ev.getParameterExtents()
        ok2, pts = ev.getStrokes(t0, t1, STROKE_TOL) if ok else (False, [])
        if not ok or not ok2:
            raise slotcore.SlotError('An edge of the face could not be read.')
        pts = [_tup(p) for p in pts]
        lines.append(pts)
        if edge.geometry.curveType == \
                adsk.core.Curve3DTypes.Line3DCurveType:
            ln = math.dist(pts[0], pts[-1])
            if ln > longest:
                longest, along = ln, _norm(_add(pts[-1], pts[0], -1.0))
    return slotcore.chain_loops(lines), along


def _up(n, along):
    """In-plane 'up' for the slots: the component's Z on upright faces, else
    square to the longest straight edge."""
    z = (0.0, 0.0, 1.0)
    if abs(_dot(n, z)) < 0.9:
        return _norm(_add(z, n, -_dot(z, n)))
    if along:
        return _norm(_cross(n, along))
    y = (0.0, 1.0, 0.0)
    return _norm(_add(y, n, -_dot(y, n)))


def _ray(patch, point, direction):
    """Distance through the material from a point on the wall, and the face
    where the ray leaves the body. (None, None) if nothing is hit."""
    skip = 0.001
    start = _add(point, direction, skip)
    hits = adsk.core.ObjectCollection.create()
    found = patch.body.parentComponent.findBRepUsingRay(
        _pt(start), _vec(direction),
        adsk.fusion.BRepEntityTypes.BRepFaceEntityType, -1, False, hits)
    best, face = None, None
    for i in range(found.count):
        f = adsk.fusion.BRepFace.cast(found.item(i))
        if not f or f.body != patch.body:
            continue
        d = _dot(_add(_tup(hits.item(i)), start, -1.0), direction)
        if d > 1e-5 and (best is None or d < best):
            best, face = d, f
    return (None, None) if best is None else (best + skip, face)


def _measure(patch, slots, locate):
    """Wall thickness at every slot, and the typical one."""
    samples, everything = [], []
    for s in slots:
        got, slanted = [], False
        for q in s.centreline():
            d, back = _ray(patch, *locate(q))
            if d is not None:
                got.append(d)
                slanted = slanted or not _parallel(patch, back)
        everything += got
        if slanted:
            # The back is not parallel to the front: measure at the edge of
            # the slot too, so the cut always goes through.
            for q in s.rim():
                d = _ray(patch, *locate(q))[0]
                if d is not None:
                    got.append(d)
        samples.append(got)
    if not everything:
        raise slotcore.SlotError('The wall thickness could not be measured.')
    typical = slotcore.typical_thickness(everything)
    return [slotcore.pick_depth(got, typical) for got in samples], typical


def _patch_cutters(patch, opts):
    """Cutters for one patch, as (profile, frame, low, high): the profile is
    extruded from low to high along n, with frame = (origin, u, v, n)."""
    loops, along = _outline(patch)

    def fit(wall, inner=None):
        slots = slotcore.make_slots(wall, opts['width'], opts['rib'],
                                    opts['margin_h'], opts['margin_v'],
                                    opts['radius'], inner, MAX_SLOTS)
        if not slots:
            raise slotcore.SlotError('No room for slots inside the margin.')
        return slots

    if not patch.round:
        o, n = patch.origin, patch.n
        v = _up(n, along)
        if opts['turn']:
            v = _cross(v, n)
        u = _cross(v, n)
        wall = slotcore.Wall([([(_dot(_add(p, o, -1.0), u),
                                 _dot(_add(p, o, -1.0), v)) for p in lp], 0.0)
                              for lp in loops])
        into_flat = (-n[0], -n[1], -n[2])

        def locate(q):
            return _add(_add(o, u, q[0]), v, q[1]), into_flat

        slots = fit(wall)
        depths, _ = _measure(patch, slots, locate)
        return [(s.profile(), (_add(o, u, s.u), u, v, n), -d - OVER, OVER)
                for s, d in zip(slots, depths)]

    o, axis, r = patch.origin, patch.axis, patch.radius
    x = _norm(_cross(axis, (1.0, 0.0, 0.0) if abs(axis[0]) < 0.9
                     else (0.0, 1.0, 0.0)))
    y = _cross(axis, x)

    def unrolled(p):
        d = _add(p, o, -1.0)
        return math.atan2(_dot(d, y), _dot(d, x)), _dot(d, axis)

    def outward(u):
        c, s = math.cos(u / r), math.sin(u / r)
        return _add((x[0] * c, x[1] * c, x[2] * c), y, s)

    def locate(q):
        out = outward(q[0])
        into = tuple(-patch.sign * k for k in out)
        return _add(_add(o, out, r), axis, q[1]), into

    wall = slotcore.Wall([slotcore.unroll([unrolled(p) for p in lp], r)
                          for lp in loops], 2 * math.pi * r)
    slots = fit(wall, r)
    depths, typical = _measure(patch, slots, locate)
    if patch.sign > 0:
        # Outside picked: now that the inside radius is known, space the
        # slots for it.
        if r - 1.5 * typical < 0.05 * r:
            raise slotcore.SlotError('The cylinder is solid, or its wall is '
                                     'too thick to cut.')
        slots = fit(wall, r - typical)
        depths, _ = _measure(patch, slots, locate)

    cutters = []
    for s, d in zip(slots, depths):
        lo, hi = (r - d, r) if patch.sign > 0 else (r, r + d)
        if s.width / 2 >= lo:
            raise slotcore.SlotError('The slots are too wide for this '
                                     'cylinder.')
        lo, hi = slotcore.round_reach(s.width, lo, hi)
        out = outward(s.u)
        cutters.append((s.profile(), (o, _cross(axis, out), axis, out),
                        lo - OVER, hi + OVER))
    return cutters


def _parallel(patch, back):
    geo = back.geometry
    if patch.round:
        if geo.surfaceType != adsk.core.SurfaceTypes.CylinderSurfaceType:
            return False
        off = _add(_tup(geo.origin), patch.origin, -1.0)
        off = _add(off, patch.axis, -_dot(off, patch.axis))
        return (abs(_dot(_norm(_tup(geo.axis)), patch.axis)) > 1 - 1e-9 and
                math.sqrt(_dot(off, off)) < 1e-4)
    return (geo.surfaceType == adsk.core.SurfaceTypes.PlaneSurfaceType and
            abs(_dot(_norm(_tup(geo.normal)), patch.n)) > 1 - 1e-9)


# --------------------------------------------------------------------------
# Building and cutting
# --------------------------------------------------------------------------

def _make_body(profile, frame, low, high):
    """Temporary B-Rep body: a profile extruded from low to high along n.
    The rounded parts become true cylinder faces."""
    o, u, v, n = frame
    bd = adsk.fusion.BRepBodyDefinition.create()
    count = len(profile)

    def at(p, h):
        return _add(_add(_add(o, u, p[0]), v, p[1]), n, h)

    verts = [[bd.createVertexDefinition(_pt(at(seg[0], h)))
              for seg in profile] for h in (low, high)]
    rims = []                  # bottom and top edges, along the profile
    for level, h in enumerate((low, high)):
        rim = []
        for i, (a, b, centre, mid) in enumerate(profile):
            if centre:
                curve = adsk.core.Arc3D.createByThreePoints(
                    _pt(at(a, h)), _pt(at(mid, h)), _pt(at(b, h)))
            else:
                curve = adsk.core.Line3D.create(_pt(at(a, h)), _pt(at(b, h)))
            rim.append(bd.createEdgeDefinitionByCurve(
                verts[level][i], verts[level][(i + 1) % count], curve))
        rims.append(rim)
    posts = [bd.createEdgeDefinitionByCurve(
        verts[0][i], verts[1][i],
        adsk.core.Line3D.create(_pt(at(seg[0], low)), _pt(at(seg[0], high))))
        for i, seg in enumerate(profile)]

    shell = bd.lumpDefinitions.add().shellDefinitions.add()

    def face(surface, co_edges):
        """co_edges: (edge, runs backwards), counter-clockwise from outside."""
        co = shell.faceDefinitions.add(
            surface, False).loopDefinitions.add().bRepCoEdgeDefinitions
        for edge, opposed in co_edges:
            co.add(edge, opposed)

    face(adsk.core.Plane.create(_pt(at(profile[0][0], high)), _vec(n)),
         [(e, False) for e in rims[1]])
    face(adsk.core.Plane.create(_pt(at(profile[0][0], low)),
                                _vec((-n[0], -n[1], -n[2]))),
         [(e, True) for e in reversed(rims[0])])
    for i, (a, b, centre, _) in enumerate(profile):
        if centre:
            surface = adsk.core.Cylinder.create(
                _pt(at(centre, low)), _vec(n), math.dist(a, centre))
        else:
            along = _norm(_add(at(b, low), at(a, low), -1.0))
            surface = adsk.core.Plane.create(_pt(at(a, low)),
                                             _vec(_cross(along, n)))
        face(surface, [(rims[0][i], False), (posts[(i + 1) % count], False),
                       (rims[1][i], True), (posts[i], True)])

    body = bd.createBody()
    if not body:
        raise RuntimeError('Fusion could not build a cutter: {}'.format(
            '; '.join(bd.outcomeInfo or [])))
    return body


def _cut(design, body, cutters):
    """Cut the slots out of a body, as one timeline group."""
    comp = body.parentComponent
    temps = [_make_body(*c) for c in cutters]
    tools = adsk.core.ObjectCollection.create()
    base = None
    if design.designType == adsk.fusion.DesignTypes.ParametricDesignType:
        base = comp.features.baseFeatures.add()
        base.name = 'Slot Grid cutters'
        base.startEdit()
        try:
            for t in temps:
                comp.bRepBodies.add(t, base)
        finally:
            base.finishEdit()
        for i in range(base.bodies.count):
            tools.add(base.bodies.item(i))
    else:
        for t in temps:
            tools.add(comp.bRepBodies.add(t))

    ci = comp.features.combineFeatures.createInput(body, tools)
    ci.operation = adsk.fusion.FeatureOperations.CutFeatureOperation
    ci.isKeepToolBodies = False
    cut = comp.features.combineFeatures.add(ci)
    if base:
        if not cut:
            raise RuntimeError('Fusion could not cut the slots.')
        group = design.timeline.timelineGroups.add(
            base.timelineObject.index, cut.timelineObject.index)
        if group:
            group.name = CMD_NAME


def _apply(inputs):
    """Run the command. Returns (number of slots, messages)."""
    design = adsk.fusion.Design.cast(_app.activeProduct)
    if not design:
        return 0, ['Open a design first.']
    _last.update({k: inputs.itemById(k).value for k in _last})
    opts = dict(_last)
    if opts['full']:
        opts['radius'] = opts['width'] / 2

    # Work everything out before cutting: a cut invalidates the faces.
    jobs, messages, total = [], [], 0
    for patch in _collect(inputs.itemById('faces')):
        try:
            cutters = _patch_cutters(patch, opts)
        except slotcore.SlotError as e:
            text = 'Skipped a face of {}: {}'.format(patch.body.name, e)
            if text not in messages:
                messages.append(text)
            continue
        total += len(cutters)
        for job in jobs:
            if job[0] == patch.body:
                job[1].extend(cutters)
                break
        else:
            jobs.append((patch.body, cutters))
    if total > MAX_SLOTS:
        return 0, ['{} slots is too many (the limit is {}). Use wider '
                   'slots or fewer faces.'.format(total, MAX_SLOTS)]
    for body, cutters in jobs:
        _cut(design, body, cutters)
    return total, messages


# --------------------------------------------------------------------------
# Command handlers
# --------------------------------------------------------------------------

class CommandCreatedHandler(adsk.core.CommandCreatedEventHandler):
    def notify(self, args):
        try:
            cmd = args.command
            inputs = cmd.commandInputs

            ver = inputs.addTextBoxCommandInput(
                'version', 'Version', 'v' + _version(), 1, True)
            ver.isFullWidth = False

            faces = inputs.addSelectionInput(
                'faces', 'Walls', 'Flat or cylindrical faces to cut')
            faces.addSelectionFilter('PlanarFaces')
            faces.addSelectionFilter('CylindricalFaces')
            faces.setSelectionLimits(1, 0)

            width = inputs.addValueInput(
                'width', 'Slot width', 'mm',
                adsk.core.ValueInput.createByReal(_last['width']))
            width.tooltip = ('Width of each slot. The height follows from '
                             'the wall and the vertical margin.')
            rib = inputs.addValueInput(
                'rib', 'Rib width', 'mm',
                adsk.core.ValueInput.createByReal(_last['rib']))
            rib.tooltip = 'Material left between neighbouring slots.'
            for vid, name, where in (
                    ('margin_h', 'Horizontal margin', 'beside the slots'),
                    ('margin_v', 'Vertical margin',
                     'above and below the slots')):
                margin = inputs.addValueInput(
                    vid, name, 'mm',
                    adsk.core.ValueInput.createByReal(_last[vid]))
                margin.tooltip = (
                    'Material left {}, up to the edges of the selected face '
                    'and any existing holes. Make it larger than the wall '
                    'thickness, or the slots run into the neighbouring '
                    'wall.'.format(where))
            full = inputs.addBoolValueInput(
                'full', 'Fully rounded ends', True, '', _last['full'])
            full.tooltip = 'Turn off to set the corner radius yourself.'
            radius = inputs.addValueInput(
                'radius', 'Corner radius', 'mm',
                adsk.core.ValueInput.createByReal(_last['radius']))
            radius.tooltip = ('Radius of the slot corners. At most half the '
                              'slot width is used.')
            radius.isVisible = not _last['full']
            turn = inputs.addBoolValueInput(
                'turn', 'Turn 90\u00b0', True, '', _last['turn'])
            turn.tooltip = (
                'Slots on flat faces follow the Z axis. Turn this on if they '
                'come out sideways, for instance in a design where Y is up. '
                'Slots on cylinders always run along the axis.')
            prev = inputs.addBoolValueInput('preview', 'Preview', True, '',
                                            _last['preview'])
            prev.tooltip = ('Show the result while you change settings. Turn '
                            'it off if many slots make this slow.')
            inputs.addTextBoxCommandInput('info', 'Result', '-', 3, True)

            for cls, event in ((ExecuteHandler, cmd.execute),
                               (PreviewHandler, cmd.executePreview),
                               (ChangedHandler, cmd.inputChanged),
                               (ValidateHandler, cmd.validateInputs)):
                h = cls()
                event.add(h)
                _handlers.append(h)
        except Exception:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))


class ExecuteHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        try:
            count, messages = _apply(args.command.commandInputs)
            if not count:
                args.executeFailed = True
                args.executeFailedMessage = '\n'.join(
                    messages or ['No slots could be cut.'])
            elif messages:
                _ui.messageBox('\n'.join(messages), CMD_NAME)
        except Exception:
            args.executeFailed = True
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))


class PreviewHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        inputs = args.command.commandInputs
        info = inputs.itemById('info')
        args.isValidResult = False
        if not inputs.itemById('preview').value:
            info.text = 'Preview is off'
            return
        try:
            count, messages = _apply(inputs)
            info.text = '\n'.join(['{} slots'.format(count)] + messages)
            # A clean preview is kept as the result. Otherwise OK runs the
            # full command again, which reports what went wrong.
            args.isValidResult = count > 0 and not messages
        except Exception as e:
            info.text = 'Preview failed: {}'.format(e)


class ChangedHandler(adsk.core.InputChangedEventHandler):
    def notify(self, args):
        try:
            if args.input.id == 'full':
                args.inputs.itemById('radius').isVisible = \
                    not args.input.value
        except Exception:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))


class ValidateHandler(adsk.core.ValidateInputsEventHandler):
    def notify(self, args):
        try:
            inputs = args.inputs
            ok = inputs.itemById('faces').selectionCount > 0
            for vid, least in (('width', 0.05), ('rib', 0.01),
                               ('margin_h', 0.01), ('margin_v', 0.01),
                               ('radius', 0.0)):
                if vid == 'radius' and inputs.itemById('full').value:
                    continue
                v = inputs.itemById(vid)
                ok = ok and v.isValidExpression and v.value >= least - 1e-9
            args.areInputsValid = ok
        except Exception:
            args.areInputsValid = False


# --------------------------------------------------------------------------
# Add-in entry points
# --------------------------------------------------------------------------

def _remove_command():
    panel = _ui.allToolbarPanels.itemById(PANEL_ID)
    if panel:
        ctrl = panel.controls.itemById(CMD_ID)
        if ctrl:
            ctrl.deleteMe()
    cmd_def = _ui.commandDefinitions.itemById(CMD_ID)
    if cmd_def:
        cmd_def.deleteMe()


def run(context):
    global _app, _ui
    try:
        _app = adsk.core.Application.get()
        _ui = _app.userInterface
        _remove_command()

        res = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           'resources')
        cmd_def = _ui.commandDefinitions.addButtonDefinition(
            CMD_ID, CMD_NAME, '{} (v{})'.format(CMD_DESC, _version()), res)
        on_created = CommandCreatedHandler()
        cmd_def.commandCreated.add(on_created)
        _handlers.append(on_created)

        panel = _ui.allToolbarPanels.itemById(PANEL_ID)
        if panel:
            panel.controls.addCommand(cmd_def)
    except Exception:
        if _ui:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))


def stop(context):
    try:
        _remove_command()
        _handlers.clear()
    except Exception:
        if _ui:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))
