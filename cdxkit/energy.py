"""cdxkit.energy - reaction energy profiles as editable ChemDraw files.

The defaults follow the Liu group's reaction-energy-profile rules (styles/liu-group.md):
10 kcal/mol = 1 in (7.2 pt per kcal/mol); bold bars 0.6 in (0.5 in for 10 structures) spread over
4.5 in (one column, up to 5 structures) or 10 in (two columns, 6-10 structures); the value
(one decimal, true minus sign) above each bar and the bold compound number below it; thin solid
connectors; pathways in black, dark blue #011993 and dark red #941100; a "ΔG (kcal/mol)" arrow
at the top left; reagents that enter on a connector drawn with a curved line, products that
leave with a curved arrow; scale breaks with two wavy lines.

    from cdxkit.energy import EnergyProfile, load_energies
    E = load_energies('energies.csv', column='M06/def2-TZVP')       # {label: kcal/mol}
    ep = EnergyProfile(energies=E)
    ep.path(['1', 'TS1', '2', ('TS2', None, dict(add='H<sub>2</sub>O')), '3'])
    ep.path(['2', 'TS2b', '3b'])                                    # branches at 2 (shared label)
    ep.structure('TS1', draw_ts1)                                   # draw_ts1(scene) draws the TS
    ep.save('out/profile')

Every number on the figure comes from the energies you pass; save() reads the CDXML back and
checks every bar height and every value text against them.
"""
from __future__ import annotations

import csv
import math
import os
import re
import xml.etree.ElementTree as ET
from decimal import Decimal, ROUND_HALF_UP

from .core import Scene, register_color, _cidx
from . import layout as L

INCH = 72.0
PT_PER_KCAL = 7.2                      # 10 kcal/mol = 1 in
MINUS = '−'
register_color('darkblue', '#011993')
register_color('darkred', '#941100')
PATH_COLORS = ('black', 'darkblue', 'darkred')
GAP = 3.0           # ink gap between a bar and its texts (about 0.4 x cap height)
STACK_GAP = 3.0     # ink gap between value and compound number when both sit on one side
STRUCT_GAP = 12.0   # minimum gap between a structure and the profile
ARC_HEAD = (800, 700, 200)   # arrowhead of ChemDraw's small curved arrows (HeadSize, centre, width)
NUMBER_GAP = 3.5    # gap between a structure and its bold number


def fmt_energy(v, decimals=1):
    """'12.2', '0.0', '−13.3': rounded half away from zero, true minus sign, never '−0.0'."""
    q = Decimal(1).scaleb(-decimals)
    d = Decimal(repr(float(v))).quantize(q, rounding=ROUND_HALF_UP)
    if d == 0:
        return format(abs(d), 'f')
    return (MINUS if d < 0 else '') + format(abs(d), 'f')


def load_energies(path, column=None):
    """Read an energy table (CSV, UTF-8): first column = compound label as on the figure, one
    column per method, kcal/mol. Columns whose header starts with '#' are notes. Empty cells and
    'n.a.' mean "no value" (None). Returns {label: float or None} for one column."""
    with open(path, newline='', encoding='utf-8-sig') as fh:
        rows = [r for r in csv.reader(fh) if r and any(c.strip() for c in r)]
    head = [h.strip() for h in rows[0]]
    cols = [i for i, h in enumerate(head) if i and h and not h.startswith('#')]
    if column is None:
        if len(cols) != 1:
            raise ValueError('%s has the energy columns %s: pass column=' % (path, [head[i] for i in cols]))
        ci = cols[0]
    else:
        if head.count(column) != 1:
            raise ValueError('column %r found %d times in %s' % (column, head.count(column), path))
        ci = head.index(column)
    out = {}
    for r in rows[1:]:
        lab = r[0].strip()
        if not lab or lab.startswith('#'):
            continue
        if lab in out:
            raise ValueError('label %r appears twice in %s' % (lab, path))
        v = r[ci].strip() if ci < len(r) else ''
        out[lab] = None if v.lower() in ('', 'n.a.', 'na', 'n/a', '-', MINUS) else float(v.replace(MINUS, '-'))
    return out


def common_sides(*profiles):
    """Give a set of profiles of one mechanism (e.g. one per method in a benchmark) the same
    text layout: every point that any of them mirrors automatically (texts above/below because
    two bars are close) is placed the same way in all of them. Sets each profile's `sides`
    and returns the dict; then save() each profile as usual."""
    out = {}
    for ep in profiles:
        keep = dict(ep.sides)
        ep.build()
        for k, v in ep.auto_sides.items():
            out.setdefault(k, v)
        ep.sides = keep
    for ep in profiles:
        ep.sides.update({k: v for k, v in out.items() if k not in ep.sides})
    return out


# ------------------------------------------------------------------ geometry helpers
def _plain(label):
    return re.sub(r'<[^>]+>', '', label)


def _say(line):
    """print to any console (a Windows console in GBK cannot print the minus sign U+2212)."""
    try:
        print(line)
    except UnicodeEncodeError:
        print(line.replace(MINUS, '-').encode('ascii', 'replace').decode('ascii'))


def _hit(a, b, m=0.0):
    return a[0] - m < b[2] and b[0] - m < a[2] and a[1] - m < b[3] and b[1] - m < a[3]


def _seg_box(p, q, b, m=0.0):
    """does segment p-q cross box b (inflated by m)? (Liang-Barsky)"""
    b = (b[0] - m, b[1] - m, b[2] + m, b[3] + m)
    x0, y0 = p
    dx, dy = q[0] - p[0], q[1] - p[1]
    t0, t1 = 0.0, 1.0
    for pp, qq in ((-dx, x0 - b[0]), (dx, b[2] - x0), (-dy, y0 - b[1]), (dy, b[3] - y0)):
        if abs(pp) < 1e-12:
            if qq < 0:
                return False
        else:
            t = qq / pp
            if pp < 0:
                t0 = max(t0, t)
            else:
                t1 = min(t1, t)
            if t0 > t1:
                return False
    return True


def _seg_seg(p1, p2, q1, q2):
    """do segments p1-p2 and q1-q2 cross?"""
    def orient(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2 = orient(q1, q2, p1), orient(q1, q2, p2)
    d3, d4 = orient(p1, p2, q1), orient(p1, p2, q2)
    return (d1 * d2 < 0) and (d3 * d4 < 0)


def _arc_pts(c, r, a0, a1, n=24):
    return [L.pol(c, a0 + (a1 - a0) * k / (n - 1), r) for k in range(n)]


class _Obstacles:
    """everything already drawn, as named boxes and polylines, for placement and overlap checks."""

    def __init__(self):
        self.boxes, self.lines = [], []

    def box(self, b, name, owner=None):
        self.boxes.append((tuple(b), name, owner))

    def line(self, pts, name, owner=None):
        self.lines.append((list(pts), name, owner))

    def hits(self, b, m, skip=()):
        out = []
        for bb, name, owner in self.boxes:
            if owner in skip or name in skip:
                continue
            if _hit(b, bb, m):
                out.append(name)
        for pts, name, owner in self.lines:
            if owner in skip or name in skip:
                continue
            if any(_seg_box(p, q, b, m) for p, q in zip(pts, pts[1:])):
                out.append(name)
        return out


def _line_hits(obs, pts, skip=()):
    """names of obstacles that the polyline pts crosses (lines) or touches (boxes)."""
    out = []
    segs = list(zip(pts, pts[1:]))
    for qts, name, owner in obs.lines:
        if owner in skip:
            continue
        if any(_seg_seg(p, q, u, v) for p, q in segs for u, v in zip(qts, qts[1:])):
            out.append(name)
    for bb, name, owner in obs.boxes:
        if owner in skip:
            continue
        if any(_seg_box(p, q, bb, 0.3) for p, q in segs):
            out.append(name)
    return out


def _text_spec(anchor, deg, text, gap=2.5, size=None, style=None):
    """where a caption goes next to `anchor`, on the side given by direction `deg` (0 = right,
    90 = up): returns (ink box, (x, baseline, align))."""
    d = (math.cos(math.radians(deg)), math.sin(math.radians(deg)))
    b = L.text_bbox(text, size=size or 10)
    x, y = anchor
    if d[0] > 0.3:
        align, tx = 'left', x + gap * d[0] - b[0]
    elif d[0] < -0.3:
        align, tx = 'right', x + gap * d[0]
    else:
        align, tx = 'center', x
    if d[1] > 0.7:
        base = y - gap * d[1] - b[3]
    elif d[1] < -0.7:
        base = y - gap * d[1] - b[1]
    else:
        base = y - (b[1] + b[3]) / 2
    ink = Scene(**(style or {})).add_text(tx, base, text, align=align, size=size)
    return ink, (tx, base, align)


def _place_text(s, anchor, deg, text, color=None, gap=2.5, size=None):
    """put a caption next to `anchor`, on the side given by direction `deg` (0 = right, 90 = up).
    Returns its ink box."""
    d = (math.cos(math.radians(deg)), math.sin(math.radians(deg)))
    b = L.text_bbox(text, size=size or 10)
    w = b[2] - b[0]
    x, y = anchor
    if d[0] > 0.3:
        align, tx = 'left', x + gap * d[0] - b[0]
    elif d[0] < -0.3:
        align, tx = 'right', x + gap * d[0]
    else:
        align, tx = 'center', x
    if d[1] > 0.7:                       # above: ink bottom at y - gap
        base = y - gap * d[1] - b[3]
    elif d[1] < -0.7:                    # below: ink top at y + gap
        base = y - gap * d[1] - b[1]
    else:                                # level with the anchor
        base = y - (b[1] + b[3]) / 2
    return s.add_text(tx, base, text, align=align, color=color, size=size)


def _wavy(s, center, phi, length=12.0, n=4, color=None):
    """a short wavy line through `center` along direction phi (degrees), made of n half-circles."""
    h = length / n
    r = h / 2
    start = L.pol(center, phi + 180, length / 2)
    pts = []
    for k in range(n):
        c = L.pol(start, phi, (k + 0.5) * h)
        a0, a1 = (phi + 180, phi) if k % 2 == 0 else (phi + 180, phi + 360)
        s.add_arc_arrow(c[0], c[1], r, a0, a1, head='none', color=color)
        pts += _arc_pts(c, r, a0, a1, 8)
    return pts


# ------------------------------------------------------------------ the profile
class EnergyProfile:
    """A reaction energy profile (one to three pathways) drawn to scale.

    EnergyProfile(energies=None, enthalpies=None, columns=None, span=None, bar=None,
                  scale=7.2, axis='Δ<i>G</i>\\n(kcal/mol)', style=None, bars='lines', sides=None)

    energies    {label: ΔG} used for steps given by label only (see load_energies)
    enthalpies  {label: ΔH}; when given, each value reads "ΔG\\n(ΔH)" (SOP: ΔH only in the SI)
    columns     1 or 2; default from the number of structures in the longest pathway
                (up to 5 -> one column, 4.5 in; 6-10 -> two columns, 10 in)
    span        distance from the left end of the first bar to the right end of the last (pt)
    bar         bar length (pt); default 0.6 in (0.5 in with 10 structures)
    scale       pt per kcal/mol (7.2 = 10 kcal/mol per inch)
    axis        text next to the axis arrow at the top left (None = no axis)
    bars        'lines': bars and connectors are ChemDraw Line-tool objects (Bold line, plain
                line), as the SOP text says; 'bonds': a bold bond per bar and plain bonds as
                connectors sharing its end nodes, as in the group's reference figure, so that
                connectors follow when a bar is dragged in ChemDraw
    sides       {label: 'above'|'below'|'split'} text placement for points, e.g. the
                common_sides() of a set of benchmark figures so that they share one layout

    After build(), points[label] holds the geometry of each point: x0, x1, xc (bar ends and
    centre), y (bar height), top and bottom (extent of the bar with its texts), slot, color.
    """

    def __init__(self, energies=None, enthalpies=None, columns=None, span=None, bar=None,
                 scale=PT_PER_KCAL, axis='Δ<i>G</i>\n(kcal/mol)', style=None, bars='lines',
                 sides=None):
        if bars not in ('lines', 'bonds'):
            raise ValueError("bars must be 'lines' or 'bonds'")
        self.bars = bars
        self.sides = dict(sides or {})
        self.extras = []
        self.auto_sides = {}
        self.energies, self.enthalpies = energies, enthalpies
        self.columns, self.span, self.bar, self.scale = columns, span, bar, float(scale)
        self.axis = axis
        self.style = dict(style or {})
        self.paths, self.structs, self.notes = [], [], []
        self.warnings = []
        self.points = {}
        self._built = None

    # -------------------------------------------------------------- input
    def path(self, steps, color=None, name=None, start=0):
        """Add a pathway. steps: list of
             'label'                      energy looked up in `energies`
             ('label', dG)                or ('label', None) to look it up
             ('label', dG, {options})
        Options on a step:
             add='Ph<sub>2</sub>CHOH'   reagent entering on the connector to the NEXT step
                                         (curved line, no arrowhead)
             remove='Ph<sub>2</sub>CO'  product leaving on the connector to the next step
                                         (curved arrow); add + remove = one curved arrow
             at=0.5                      where on that connector the curve touches (0..1)
             shift=30                    scale break on the connector INTO this step: this and
                                         all later steps of the pathway are drawn 30 kcal/mol
                                         higher (values are still the true ones)
             x=4                         put this step in column slot 4 (default: next slot)
             side='above'|'below'        put value and number both on that side of the bar
             text='TS2-<i>cis</i>'       number as printed, if it differs from the label
             value='12.2'                printed value, if it must differ (avoid)
             dh=-0.6                     ΔH printed under ΔG as "(−0.6)"
        A label used in two pathways is one shared point (same energy, same slot): a pathway
        that starts with a known label branches from it.
        color: palette name; default black, darkblue, darkred in order."""
        k = len(self.paths)
        if color is None:
            color = PATH_COLORS[k] if k < len(PATH_COLORS) else 'black'
        seq = []
        for st in steps:
            if isinstance(st, str):
                label, dg, opts = st, None, {}
            else:
                st = tuple(st)
                label = st[0]
                dg = st[1] if len(st) > 1 else None
                opts = dict(st[2]) if len(st) > 2 else {}
            if dg is None:
                earlier = [q[1] for P in self.paths for q in P['seq'] if q[0] == label]
                if earlier:
                    dg = earlier[0]
            if dg is None:
                if not self.energies or label not in self.energies:
                    raise ValueError('no energy given for %r (pass it in the step or in energies=)' % label)
                dg = self.energies[label]
                if dg is None:
                    raise ValueError('the energy table has no value for %r' % label)
            dh = opts.pop('dh', None)
            if dh is None and self.enthalpies:
                dh = self.enthalpies.get(label)
            seq.append((label, float(dg), dh, opts))
        self.paths.append(dict(name=name or 'pathway %d' % (k + 1), color=color, seq=seq, start=start))
        return self

    def structure(self, label, draw, side=None, dx=0.0, dy=0.0, number=True, auto=True):
        """Draw a structure for the point `label`. draw(scene) draws it anywhere (or pass a
        SMILES string). It is placed centred on its bar, above the profile for labels starting
        with 'TS', below otherwise (side='above'|'below' to choose), with its bold number under
        it in the pathway colour (number=False: none; number='text': other text).
        auto=True moves it further away or sideways until it touches nothing; dx, dy shift it
        from the chosen place by hand."""
        self.structs.append(dict(label=label, draw=draw, side=side, dx=dx, dy=dy, number=number, auto=auto))
        return self

    def add(self, draw, name='extra drawing'):
        """draw something of your own on the profile: draw(scene, points) is called after the
        profile and structures are laid out (points = {label: geometry}, see the class doc).
        It is kept on every build() and save(), and checked for overlaps like the rest."""
        self.extras.append((draw, name))
        return self

    def note(self, text, where='top'):
        """one line of plain text centred above the profile (where='top') or left-aligned under
        it ('bottom'), e.g. the level of theory. Not part of the default figure: add it only
        when the user asks for it on that figure."""
        self.notes.append((text, where))
        return self

    # -------------------------------------------------------------- layout
    def _register(self):
        pts = {}
        conns = {}
        anns = []
        for pi, P in enumerate(self.paths):
            slot, offset, prev = None, 0.0, None
            for k, (label, dg, dh, opts) in enumerate(P['seq']):
                known = pts.get(label)
                if k > 0 and 'shift' in opts:
                    offset += float(opts['shift'])
                if known:
                    if abs(known['dg'] - dg) > 1e-9:
                        raise ValueError('%r has %s kcal/mol in %s and %s in %s: if these are different '
                                         'species (e.g. balanced differently), give them different labels'
                                         % (label, known['dg'], self.paths[known['paths'][0]]['name'], dg, P['name']))
                    if k == 0:
                        offset = known['offset']
                    elif abs(known['offset'] - offset) > 1e-9:
                        raise ValueError('%r is reached with different scale breaks in two pathways' % label)
                    if 'x' in opts and opts['x'] != known['slot']:
                        raise ValueError('%r is already in slot %d' % (label, known['slot']))
                    slot = known['slot']
                    known['paths'].append(pi)
                else:
                    if k == 0:
                        slot = int(opts.get('x', P['start']))
                    else:
                        slot = int(opts['x']) if 'x' in opts else slot + 1
                    pts[label] = dict(label=label, dg=dg, dh=dh, slot=slot, offset=offset, color=P['color'],
                                      paths=[pi], opts=opts)
                if prev is not None:
                    key = (prev, label)
                    if key not in conns:
                        conns[key] = dict(a=prev, b=label, color=P['color'], brk='shift' in opts,
                                          brk_at=opts.get('break_at'))
                    po = P['seq'][k - 1][3]
                    if po.get('add') or po.get('remove'):
                        if po.get('curve') not in (None, 'above', 'below'):
                            raise ValueError("curve= must be 'above' or 'below'")
                        anns.append(dict(a=prev, b=label, add=po.get('add'), remove=po.get('remove'),
                                         at=po.get('at'), at_given='at' in po, curve=po.get('curve'),
                                         color=P['color']))
                prev = label
        # a connector with both a scale break and a reagent curve: keep them apart
        for a in anns:
            c = conns[(a['a'], a['b'])]
            if a['at'] is None:
                a['at'] = 0.3 if c['brk'] else 0.5
            if c['brk'] and c['brk_at'] is None:
                c['brk_at'] = 0.75
        for c in conns.values():
            if c['brk_at'] is None:
                c['brk_at'] = 0.5
        return pts, conns, anns

    def build(self):
        """lay out the profile; returns the Scene (save() calls this for you)."""
        self.warnings = []
        warn = self.warnings.append
        if not self.paths:
            raise ValueError('no pathway given')
        if len(self.paths) > 3:
            warn('SOP: at most 3 competing pathways in a main-text figure (move the others to the SI)')
        pts, conns, anns = self._register()
        self.points = pts
        slots = sorted({p['slot'] for p in pts.values()})
        if slots[0] < 0:
            raise ValueError('slot numbers must be >= 0')
        n = slots[-1] + 1
        longest = max(len(P['seq']) for P in self.paths)
        if longest <= 2:
            warn('SOP: with 2 structures use a table, a bar graph or a scheme instead of an energy profile')
        elif longest == 3:
            warn('SOP: with 3 structures consider whether a scheme or table is clearer')
        if n > 10:
            warn('SOP: more than 10 structures in a row: split the profile into two figures')
        cols = self.columns or (1 if n <= 5 else 2)
        if cols == 1 and n > 5:
            warn('one-column layout with %d slots: the SOP uses two columns for 6-10 structures' % n)
        span = self.span or (4.5 if cols == 1 else 10.0) * INCH
        bar = self.bar or (0.5 if n >= 10 else 0.6) * INCH
        pitch = (span - bar) / (n - 1) if n > 1 else 0.0
        if n > 1 and pitch < bar + 12:
            warn('bars are only %.0f pt apart: widen span= or use fewer slots' % (pitch - bar))
        self.layout = dict(columns=cols, span=span, bar=bar, pitch=pitch, slots=n)
        bw = Scene(**self.style).st['BoldWidth']
        s = Scene(**self.style)
        obs = _Obstacles()

        for p in pts.values():
            p['x0'] = p['slot'] * pitch
            p['x1'] = p['x0'] + bar
            p['xc'] = p['x0'] + bar / 2
            p['y'] = -(p['dg'] + p['offset']) * self.scale
        if not any(abs(p['dg']) < 1e-9 for p in pts.values()):
            warn('no point is at 0.0: say in the caption what the energies are relative to')

        def seg(p, q, color, bold=False):
            if self.bars == 'bonds':
                s.add_bond(p, q, style='bold' if bold else 'solid', color=color)
            else:
                s.add_arrow(p[0], p[1], q[0], q[1], head='none', bold=bold, color=color)

        # bars first when they are bonds (connectors then attach to their end nodes)
        if self.bars == 'bonds':
            for p in pts.values():
                for q in pts.values():
                    if q is not p and q['slot'] == p['slot'] and abs(q['y'] - p['y']) < 0.7:
                        raise ValueError('bars of %r and %r coincide: with bars="bonds" they would share '
                                         'nodes; use bars="lines" or separate them' % (p['label'], q['label']))
                seg((p['x0'], p['y']), (p['x1'], p['y']), p['color'], bold=True)

        # connectors (thin solid lines), with scale-break marks
        for c in conns.values():
            A, B = pts[c['a']], pts[c['b']]
            pa, pb = (A['x1'], A['y']), (B['x0'], B['y'])
            if pb[0] <= pa[0]:
                warn('connector %s -> %s runs backwards (slot %d -> %d)' % (c['a'], c['b'], A['slot'], B['slot']))
            c['pa'], c['pb'] = pa, pb
            name = 'connector %s-%s' % (_plain(c['a']), _plain(c['b']))
            if c['brk']:
                f = float(c['brk_at'])
                m = (pa[0] + f * (pb[0] - pa[0]), pa[1] + f * (pb[1] - pa[1]))
                ta = math.degrees(math.atan2(-(pb[1] - pa[1]), pb[0] - pa[0]))
                g1, g2 = L.pol(m, ta + 180, 1.6), L.pol(m, ta, 1.6)
                seg(pa, g1, c['color'])
                seg(g2, pb, c['color'])
                w1 = _wavy(s, g1, ta + 90, color=c['color'])
                w2 = _wavy(s, g2, ta + 90, color=c['color'])
                obs.line([pa, g1], name, owner=('conn', c['a'], c['b']))
                obs.line([g2, pb], name, owner=('conn', c['a'], c['b']))
                obs.line(w1, 'scale break %s-%s' % (_plain(c['a']), _plain(c['b'])), owner=('conn', c['a'], c['b']))
                obs.line(w2, 'scale break %s-%s' % (_plain(c['a']), _plain(c['b'])), owner=('conn', c['a'], c['b']))
            else:
                seg(pa, pb, c['color'])
                obs.line([pa, pb], name, owner=('conn', c['a'], c['b']))

        # bars
        for p in pts.values():
            if self.bars == 'lines':
                seg((p['x0'], p['y']), (p['x1'], p['y']), p['color'], bold=True)
            obs.box((p['x0'], p['y'] - bw / 2, p['x1'], p['y'] + bw / 2), 'bar %s' % _plain(p['label']),
                    owner=('bar', p['label']))

        # which side the texts go: split (value above, number below) unless two bars of one
        # slot are too close for that; then the upper bar takes both texts above, the lower below
        h_val = lambda p: self._block_h(self._value_text(p))
        h_lab = lambda p: self._block_h(self._label_text(p))
        self.auto_sides = {}
        for p in pts.values():
            p['fixed'] = 'side' in p['opts'] or p['label'] in self.sides
            p['side'] = p['opts'].get('side', self.sides.get(p['label'], 'split'))
        by_slot = {}
        for p in pts.values():
            by_slot.setdefault(p['slot'], []).append(p)
        for sl, group in by_slot.items():
            group.sort(key=lambda p: p['y'])
            for u, lo in zip(group, group[1:]):
                need = bw + 2 * GAP + h_lab(u) + 2.0 + h_val(lo) + 2 * GAP
                if lo['y'] - u['y'] < need:
                    if not u['fixed']:
                        u['side'] = self.auto_sides[u['label']] = 'above'
                    if not lo['fixed']:
                        lo['side'] = self.auto_sides[lo['label']] = 'below'
            if len(group) >= 3:
                for a, b in zip(group, group[1:]):
                    if a['side'] in ('below', 'split') and b['side'] in ('above', 'split') and \
                            b['y'] - a['y'] < bw + 4 * GAP + h_lab(a) + h_val(b):
                        warn('three close bars in slot %d (%s): set side= on them'
                             % (sl, ', '.join(_plain(g['label']) for g in group)))
                        break

        # value and number texts
        for p in pts.values():
            val, lab = self._value_text(p), self._label_text(p)
            if p['side'] == 'above':
                stacks = [('above', [(val, 'value'), (lab, 'number')])]
            elif p['side'] == 'below':
                stacks = [('below', [(val, 'value'), (lab, 'number')])]
            else:
                stacks = [('above', [(val, 'value')]), ('below', [(lab, 'number')])]
            p['top'], p['bottom'] = p['y'] - bw / 2, p['y'] + bw / 2
            p['ink'] = {}
            for side, items in stacks:
                edge = p['y'] - bw / 2 - GAP if side == 'above' else p['y'] + bw / 2 + GAP
                for text, kind in items:
                    b = L.text_bbox(text, size=10, **self.style)
                    base = edge - b[3] if side == 'above' else edge - b[1]
                    ink = s.add_text(p['xc'], base, text, align='center', color=p['color'])
                    p['ink'][kind] = (ink, text)
                    obs.box(ink, '%s of %s' % (kind, _plain(p['label'])), owner=('text', p['label'], kind))
                    if side == 'above':
                        edge = ink[1] - STACK_GAP
                        p['top'] = min(p['top'], ink[1])
                    else:
                        edge = ink[3] + STACK_GAP
                        p['bottom'] = max(p['bottom'], ink[3])

        # reagents entering / products leaving on connectors. Unless at= and curve= are both
        # given, positions along the connector and both sides of it are tried until the curve
        # and its texts touch nothing.
        for a in anns:
            c = conns[(a['a'], a['b'])]
            tag = '%s-%s' % (_plain(a['a']), _plain(a['b']))
            own = ('conn', a['a'], a['b'])
            ats = [a['at']] if a['at_given'] else [a['at'], 0.35, 0.65, 0.25, 0.75, 0.2, 0.8]
            if c['brk']:
                ats = [t for t in ats if abs(t - c['brk_at']) > 0.15] or ats
            sides = [a['curve']] if a['curve'] else ['above', 'below']
            cands = [(t, sd) for t in ats for sd in sides]
            chosen = None
            for t, sd in cands:
                g = self._curve_geom(c, a, t, sd)
                clash = _line_hits(obs, g['free'], skip=(own,))
                for ink, *_ in g['texts']:
                    clash += obs.hits(ink, 1.0)
                if chosen is None:
                    chosen = g
                if not clash:
                    chosen = g
                    break
            g = chosen
            s.add_arc_arrow(g['C'][0], g['C'][1], g['r'], g['a0'], g['a1'], head=g['head'], color=a['color'],
                            head_size=ARC_HEAD)
            obs.line(g['free'], 'curve on %s' % tag, owner=('arc', a['a'], a['b']))
            for ink, (tx, base, align), text, kind in g['texts']:
                ink = s.add_text(tx, base, text, align=align)
                obs.box(ink, '%s %s on %s' % ('reagent' if kind == 'add' else 'product', _plain(text), tag),
                        owner=('ann', tag, kind))
            a['placed'] = (g['at'], g['side'])

        # axis arrow and label at the top left
        top = min(p['top'] for p in pts.values())
        x_first = min(p['x0'] for p in pts.values())
        if self.axis:
            tb = L.text_bbox(self.axis, size=10, **self.style)
            th = tb[3] - tb[1]
            for k in range(13):
                ax = x_first - 12 - 10 * k
                box = (ax - 3, top, ax + 4 + (tb[2] - tb[0]), top + th)
                if not obs.hits(box, 2.0):
                    break
            else:
                warn('the axis label touches the profile: move it by hand')
            ink = s.add_text(ax + 4, top - tb[1], self.axis)
            s.add_arrow(ax, ink[3] + 1.0, ax, ink[1] - 2.0, head='full')
            obs.box((ax - 3, ink[1] - 2, ink[2], ink[3] + 1), 'axis label', owner=('axis',))

        # structures
        for st in self.structs:
            lab = st['label']
            if lab not in pts:
                raise ValueError('structure for %r: no such point' % lab)
            p = pts[lab]
            part = Scene(**self.style)
            if isinstance(st['draw'], str):
                L.place_center(part, st['draw'], 0, 0)
            else:
                st['draw'](part)
            b = part.bbox()
            if st['number']:
                num = '<b>%s</b>' % (st['number'] if isinstance(st['number'], str) else p['opts'].get('text', lab))
                nb = L.text_bbox(num, size=10, **self.style)
                part.add_text((b[0] + b[2]) / 2, b[3] + NUMBER_GAP - nb[1], num, align='center', color=p['color'])
                b = part.bbox()
            w, h = b[2] - b[0], b[3] - b[1]
            side = st['side'] or ('above' if _plain(lab).upper().startswith('TS') else 'below')
            cands = []
            for d in range(0, 161, 4):
                for f in ((0.0,) if not st['auto'] else (0.0, -0.25, 0.25, -0.5, 0.5, -0.75, 0.75)):
                    cands.append((d + abs(f) * pitch * 0.6, d, f))
            cands.sort()
            if not st['auto']:
                cands = cands[:1]
            chosen = None
            for _, d, f in cands:
                cx = p['xc'] + f * pitch + st['dx']
                if side == 'above':
                    y1 = p['top'] - STRUCT_GAP - d + st['dy']
                    box = (cx - w / 2, y1 - h, cx + w / 2, y1)
                else:
                    y0 = p['bottom'] + STRUCT_GAP + d + st['dy']
                    box = (cx - w / 2, y0, cx + w / 2, y0 + h)
                if chosen is None:
                    chosen = box
                if not obs.hits(box, 2.0):
                    chosen = box
                    break
            else:
                if st['auto']:
                    warn('no free place found for the structure of %s: move it by hand' % _plain(lab))
            L.merge(s, part, chosen[0] - b[0], chosen[1] - b[1])
            obs.box(chosen, 'structure %s' % _plain(lab), owner=('struct', lab))

        # the user's own drawings
        for draw, name in self.extras:
            mk = L.Mark(s)
            draw(s, pts)
            a_ids, i_ids = mk.ids()
            if a_ids or i_ids:
                obs.box(mk.bbox(), name, owner=('extra', name))

        if self.auto_sides:
            warn('NOTE: texts put %s because the bars are close; for a set of figures that should '
                 'look alike, call common_sides(...) on all of them before saving'
                 % ', '.join('%s %s' % (_plain(k), v) for k, v in sorted(self.auto_sides.items())))

        # notes (level of theory): centred above everything, or under it
        if self.notes:
            fb = s.bbox()
            tops = [t for t, w in self.notes if w == 'top']
            y = fb[1] - 8
            for t in reversed(tops):
                tb = L.text_bbox(t, size=10, **self.style)
                ink = s.add_text((fb[0] + fb[2]) / 2, y - tb[3], t, align='center')
                y = ink[1] - 4
            y = fb[3] + 14
            for t, w in self.notes:
                if w == 'bottom':
                    ink = s.add_text(fb[0], y, t)
                    y = ink[3] + 12

        self._obs = obs
        self._overlaps(obs)
        self._built = s
        return s

    def _value_text(self, p):
        if 'value' in p['opts']:
            v = str(p['opts']['value'])
        else:
            v = fmt_energy(p['dg'])
        if p['dh'] is not None:
            v += '\n(%s)' % fmt_energy(p['dh'])
        return v

    def _label_text(self, p):
        return '<b>%s</b>' % p['opts'].get('text', p['label'])

    def _curve_geom(self, c, a, t, side):
        """curve for a reagent/product on connector c, touching it at fraction t, on the upper
        ('above') or lower ('below') side. Angles are relative to the connector direction ta;
        'below' mirrors them."""
        pa, pb = c['pa'], c['pb']
        P = (pa[0] + t * (pb[0] - pa[0]), pa[1] + t * (pb[1] - pa[1]))
        ta = math.degrees(math.atan2(-(pb[1] - pa[1]), pb[0] - pa[0]))
        sg = 1 if side == 'above' else -1
        if a['add'] and a['remove']:
            r, rel, head = 15.0, (180, 330), 'full'
        elif a['add']:
            r, rel, head = 14.0, (180, 270), 'none'
        else:
            r, rel, head = 14.0, (270, 340), 'full'
        a0, a1 = ta + sg * rel[0], ta + sg * rel[1]
        C = L.pol(P, ta + sg * 90, r)
        arc = _arc_pts(C, r, a0, a1)
        free = [q for q in arc if math.hypot(q[0] - P[0], q[1] - P[1]) > 2.5]
        texts = []
        if a['add']:          # beyond the start, opposite to the direction of travel
            ink, spec = _text_spec(L.pol(C, a0, r), a0 - sg * 90, a['add'], style=self.style)
            texts.append((ink, spec, a['add'], 'add'))
        if a['remove']:       # beyond the arrowhead
            ink, spec = _text_spec(L.pol(C, a1, r), a1 + sg * 90, a['remove'], style=self.style)
            texts.append((ink, spec, a['remove'], 'remove'))
        return dict(C=C, r=r, a0=a0, a1=a1, head=head, free=free, texts=texts, at=t, side=side)

    def _block_h(self, text):
        b = L.text_bbox(text, size=10, **self.style)
        return b[3] - b[1]

    def _overlaps(self, obs):
        """warn about every text, structure or curve that touches something it should not."""
        seen = set()
        items = [(b, n, o) for b, n, o in obs.boxes if o and o[0] in ('text', 'ann', 'struct', 'axis', 'extra')]
        for b, name, owner in items:
            skip = {owner}
            if owner[0] == 'text':
                skip.add(('bar', owner[1]))
            for other in obs.hits(b, 0.5 if owner[0] != 'struct' else 1.5, skip=skip):
                key = tuple(sorted((name, other)))
                if key in seen or other == name:
                    continue
                seen.add(key)
                self.warnings.append('OVERLAP: %s touches %s' % (name, other))
        # reagent curves against other lines (crossing) and against bars
        for pts_, name, owner in obs.lines:
            if not owner or owner[0] != 'arc':
                continue
            own = ('conn', owner[1], owner[2])
            for qts, other, o2 in obs.lines:
                if o2 in (owner, own):
                    continue
                if any(_seg_seg(p, q, u, v) for p, q in zip(pts_, pts_[1:]) for u, v in zip(qts, qts[1:])):
                    key = tuple(sorted((name, other)))
                    if key not in seen:
                        seen.add(key)
                        self.warnings.append('OVERLAP: %s crosses %s' % (name, other))
            for bb, other, o2 in obs.boxes:
                if o2 and o2[0] == 'ann':
                    continue
                if any(_seg_box(p, q, bb, 0.3) for p, q in zip(pts_, pts_[1:])):
                    key = tuple(sorted((name, other)))
                    if key not in seen:
                        seen.add(key)
                        self.warnings.append('OVERLAP: %s touches %s' % (name, other))

    # -------------------------------------------------------------- output
    def save(self, base, png=True, dpi=600, quiet=False):
        """build, write base.cdxml (+ base.png), read the CDXML back and check every bar and value.
        Prints the self-check lines, warnings and the table of values. Returns True if all checks pass."""
        s = self.build()
        ok = L.save(s, base, png=png, dpi=dpi, quiet=quiet)
        vok, rep = self.verify(base + '.cdxml')
        if not quiet:
            _say('%s: energy check %s' % (os.path.basename(base), 'PASS' if vok else 'FAIL'))
            for r in rep:
                _say('  ' + r)
            for w in self.warnings:
                _say('  ' + w if w.startswith('NOTE:') else '  WARNING: ' + w)
            _say(self.table())
        return bool(vok) and ok is not False

    def table(self):
        """the values as drawn, per pathway, for checking against the energy table."""
        lines = ['  %-12s %-10s %8s %8s  slot' % ('label', 'pathway', 'dG', 'dH')]
        for pi, P in enumerate(self.paths):
            for label, dg, dh, opts in P['seq']:
                p = self.points[label]
                lines.append('  %-12s %-10s %8s %8s  %d%s' % (
                    _plain(label), P['name'][:10], fmt_energy(dg), '' if dh is None else fmt_energy(dh),
                    p['slot'], ('  (drawn %+g kcal/mol, scale break)' % p['offset']) if p['offset'] else ''))
        return '\n'.join(lines)

    def verify(self, path):
        """read the CDXML back: every point must have a bold bar of the right colour and length
        at the right height, and its value text centred above or below it. Heights are checked
        against the scale pair by pair (within one scale segment)."""
        root = ET.parse(path).getroot()
        bars, texts = [], []
        for a in root.iter('arrow'):                       # Bold lines
            if 'Bold' not in (a.get('LineType') or '') or a.get('ArrowheadHead'):
                continue
            h, t = [float(v) for v in a.get('Head3D').split()[:2]], [float(v) for v in a.get('Tail3D').split()[:2]]
            if abs(h[1] - t[1]) < 0.01:
                bars.append((min(h[0], t[0]), max(h[0], t[0]), h[1], int(a.get('color', 0))))
        nodes = {n.get('id'): [float(v) for v in n.get('p').split()[:2]] for n in root.iter('n') if n.get('p')}
        for b in root.iter('b'):                           # bold bonds
            if b.get('Display') != 'Bold' or b.get('B') not in nodes or b.get('E') not in nodes:
                continue
            p, q = nodes[b.get('B')], nodes[b.get('E')]
            if abs(p[1] - q[1]) < 0.01 and abs(p[0] - q[0]) > 15:
                bars.append((min(p[0], q[0]), max(p[0], q[0]), p[1], int(b.get('color', 0))))
        page = root.find('page')
        for t in (page.iter('t') if page is not None else []):
            if t.get('p') is None:
                continue
            txt = ''.join(x.text or '' for x in t.iter('s'))
            x, y = [float(v) for v in t.get('p').split()[:2]]
            texts.append((x, y, txt))
        # where the built scene ended up in the file: match the leftmost bar
        if not bars:
            return False, ['no bold bars found in %s' % path]
        pts = list(self.points.values())
        ref = min(pts, key=lambda p: (p['x0'], p['y']))
        cand = [b for b in bars if abs((b[1] - b[0]) - (ref['x1'] - ref['x0'])) < 0.05]
        b0 = min(cand, key=lambda b: (b[0], b[2])) if cand else None
        if b0 is None:
            return False, ['no bar of length %.2f pt found' % (ref['x1'] - ref['x0'])]
        ox, oy = b0[0] - ref['x0'], b0[2] - ref['y']
        rep, ok = [], True
        found, used = {}, set()
        for p in pts:
            ex0, ey = p['x0'] + ox, p['y'] + oy
            hit = [b for b in bars if abs(b[0] - ex0) < 0.03 and abs(b[2] - ey) < 0.03
                   and abs((b[1] - b[0]) - (p['x1'] - p['x0'])) < 0.05]
            if not hit:
                ok = False
                rep.append('FAIL: no bar for %s at the expected height' % _plain(p['label']))
                continue
            found[p['label']] = hit[0][2]
            if hit[0][3] != _cidx(p['color']):
                ok = False
                rep.append('FAIL: bar of %s has colour %d, expected %d' % (_plain(p['label']), hit[0][3], _cidx(p['color'])))
            want = self._value_text(p).split('\n')[0]
            xc = p['xc'] + ox
            vt = [t for t in texts if abs(t[0] - xc) < 0.03 and t[2].split('\n')[0] == want
                  and abs(t[1] - ey) < 40]
            if not vt:
                ok = False
                rep.append('FAIL: value %s of %s not found next to its bar' % (want, _plain(p['label'])))
            else:
                used.add(id(vt[0]))
        # scale, from the bars as read from the file: every pair within one scale segment
        worst = 0.0
        for i, p in enumerate(pts):
            for q in pts[i + 1:]:
                if p['label'] not in found or q['label'] not in found or abs(p['offset'] - q['offset']) > 1e-9:
                    continue
                dy = found[q['label']] - found[p['label']]
                want = -(q['dg'] - p['dg']) * self.scale
                worst = max(worst, abs(dy - want))
        if worst > 0.02:
            ok = False
            rep.append('FAIL: bar heights deviate from %.2f pt per kcal/mol by up to %.2f pt' % (self.scale, worst))
        num = re.compile(r'^[−\-]?\d+\.\d+$')
        stray = [t[2].split('\n')[0] for t in texts if id(t) not in used and num.match(t[2].split('\n')[0].strip())]
        if stray:
            rep.append('NOTE: numbers on the figure that belong to no bar (check them by hand): %s'
                       % ', '.join(stray))
        if ok:
            rep.append('%d bars and values read back; heights at %.2f pt per kcal/mol (%.1f kcal/mol per inch)'
                       % (len(pts), self.scale, INCH / self.scale))
        return ok, rep
