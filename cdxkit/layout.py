"""cdxkit.layout - placement helpers on top of cdxkit.core.Scene.

Everything here is style-neutral: no colours are chosen for you (pass color=... yourself, or
use a style from styles/). Units are points (pt), y grows downwards, angles are degrees
counter-clockwise on paper (0 = right, 90 = up).
"""
from __future__ import annotations

import copy
import math
import os

from .core import Scene, mid, DOT, _symbol

BL = 14.4      # ACS 1996 bond length (pt)
ML = 21.0      # a slightly longer metal-ligand bond reads better next to a bracketed label


# ------------------------------------------------------------------ geometry
def pol(p, deg, d=BL):
    """point at distance d from p, at angle deg (counter-clockwise on paper, 0 = right)."""
    a = math.radians(deg)
    return (p[0] + d * math.cos(a), p[1] - d * math.sin(a))


def polygon(center, n, side=BL, start=90.0):
    """vertices of a regular n-gon with edge length `side`, the first vertex at angle `start`
    from the centre, then counter-clockwise. For planar rings only: draw six-membered cyclic
    transition states as a chair or boat (chair(), boat())."""
    R = side / (2 * math.sin(math.pi / n))
    return [pol(center, start + 360.0 * k / n, R) for k in range(n)]


def _ring_at(pts, center, mirror, flip):
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)
    sx, sy = (-1 if mirror else 1), (-1 if flip else 1)
    return [(center[0] + sx * (p[0] - cx), center[1] + sy * (p[1] - cy)) for p in pts]


_CHAIR_EDGES = (-15.0, 15.0, 240.0, 165.0, 195.0, 60.0)
# ChemDraw's boat template (Conformers), page coordinates, y down; back edge 37.2 units long
_BOAT_TEMPLATE = ((179.30, 23.90), (210.60, 43.55), (247.80, 43.55), (247.80, 24.05),
                  (225.35, 59.90), (188.10, 59.80))


def chair(center, side=BL, mirror=False, flip=False):
    """The six ring positions of a chair, drawn the usual textbook way: plain lines, three pairs
    of parallel edges, every edge `side` long (L.ML when a metal is in the ring). Returned in
    ring order, centred on `center`:
        0 upper left, 1 middle top, 2 right tip (pointing up), 3 lower right,
        4 middle bottom, 5 left tip (pointing down).
    mirror=True swaps left and right; flip=True turns it upside down (the other chair).
    Put atoms on the positions and dash the bonds that form or break."""
    pts = [(0.0, 0.0)]
    for a in _CHAIR_EDGES[:-1]:
        pts.append(pol(pts[-1], a, side))
    return _ring_at(pts, center, mirror, flip)


def boat(center, side=BL, mirror=False, flip=False):
    """The six ring positions of a boat, as in ChemDraw's boat template (Conformers). `side` is
    the length of the back edge. Ring order, centred on `center`:
        0 left tip, 1 back left, 2 back right, 3 right tip, 4 front right, 5 front left.
    The front edge passes in front of the back edge, so draw the depth cues the template uses:
    front edge 4-5 bold, the edges from the tips to the front as wedges narrow at the tip:
        s.add_bond(p[4], p[5], style='bold')
        s.add_bond(p[3], p[4], style='wedge'); s.add_bond(p[0], p[5], style='wedge')
    and the other three edges plain (or dashed where a bond forms or breaks)."""
    k = side / 37.2
    pts = [(x * k, y * k) for x, y in _BOAT_TEMPLATE]
    return _ring_at(pts, center, mirror, flip)


def metal_above(a1, a2, dist=ML, side=1):
    """point at distance dist from the a1-a2 bond midpoint, perpendicular to the bond.
    side=+1 puts it on the upper side when the bond is horizontal, side=-1 below."""
    mx, my = (a1[0] + a2[0]) / 2, (a1[1] + a2[1]) / 2
    ux, uy = a2[0] - a1[0], a2[1] - a1[1]
    L = math.hypot(ux, uy)
    nx, ny = uy / L, -ux / L
    if ny > 0:
        nx, ny = -nx, -ny
    return (mx + side * nx * dist, my + side * ny * dist)


# ------------------------------------------------------------------ text
def text_bbox(text, size=10, **style):
    """ink box (x0, y0, x1, y1) of a caption placed left-aligned with its baseline at (0, 0)."""
    return Scene(**style).add_text(0, 0, text, size=size)


def text_width(text, size=10, **style):
    b = text_bbox(text, size, **style)
    return b[2] - b[0]


def text_lines(s, x, y, lines, align='center', color=None, step=11.5, size=None):
    """several caption lines, first baseline at y, `step` pt apart."""
    for k, t in enumerate(lines):
        s.add_text(x, y + k * step, t, align=align, color=color, size=size)


def wrap(text, width, size=10):
    """split text (markup allowed) on spaces into lines no wider than `width` pt."""
    lines, cur = [], ''
    for w in text.split(' '):
        trial = (cur + ' ' + w).strip()
        if cur and text_width(trial, size) > width:
            lines.append(cur)
            cur = w
        else:
            cur = trial
    if cur:
        lines.append(cur)
    return lines


# ------------------------------------------------------------------ molecules
def _probe(smiles, style=None, **kw):
    probe = Scene(**(style or {}))
    m = probe.add_smiles(smiles, 0, 0, **kw)
    return probe.bbox(m)


def place(s, smiles, left, cy, align_atom=None, **kw):
    """add a SMILES so that its ink box starts at x=left and is vertically centred on cy, or,
    with align_atom=i, so that atom i sits exactly at height cy (e.g. to put a chain on the
    arrow's axis). kw: rotate, flip, labels, coordgen (see Scene.add_smiles).
    Returns (AtomMap, bbox). The AtomMap is a snapshot of positions: if the atoms are moved
    later (Mark.shift, RowFigure), look them up again."""
    probe = Scene(**s.st)
    pm = probe.add_smiles(smiles, 0, 0, **kw)
    b = probe.bbox(pm)
    dy = (cy - pm[align_atom][1]) if align_atom is not None else (cy - (b[1] + b[3]) / 2)
    m = s.add_smiles(smiles, left - b[0], dy, **kw)
    return m, s.bbox(m)


def place_center(s, smiles, cx, cy, **kw):
    """add a SMILES with its ink box centred on (cx, cy). Returns (AtomMap, bbox)."""
    b = _probe(smiles, s.st, **kw)
    return place(s, smiles, cx - (b[2] - b[0]) / 2, cy, **kw)


def ink_size(smiles, **kw):
    """(width, height) of a SMILES drawing, for planning a layout before placing it."""
    b = _probe(smiles, None, **kw)
    return b[2] - b[0], b[3] - b[1]


def orient(smiles, i, j, target_deg, **kw):
    """`rotate` value that makes the bond vector atom i -> atom j point at target_deg.
    Pass the same flip= (and labels=/coordgen=) you will pass to place()."""
    probe = Scene()
    m = probe.add_smiles(smiles, 0, 0, rotate=0, **kw)
    dx, dy = m[j][0] - m[i][0], m[j][1] - m[i][1]
    return target_deg - math.degrees(math.atan2(-dy, dx))


def eta2(s, metal_xy, a1, a2, color=None, style='dashed'):
    """metal-pi coordination line from a metal label to the midpoint of the a1=a2 bond
    (written as a ChemDraw multi-centre attachment in the CDXML). Dashed by default; the
    comp-chem style draws it as a plain grey line: eta2(..., style='solid', color='grey')."""
    return s.add_bond(metal_xy, mid(a1, a2), style=style, color=color)


def add_h(s, p, deg=None, color=None, label='H', length=BL):
    """explicit H on the atom at p. deg=None picks the open direction (bisector of the largest
    gap between existing bonds, or 60 deg off the only bond); otherwise the given angle.
    color colours both the C-H bond and the H label. Returns the H position."""
    i = s._find_atom(p)
    if i is None:
        raise KeyError('no atom at %r' % (p,))
    ax, ay = s.atoms[i].x, s.atoms[i].y
    if deg is None:
        vs = []
        for b in s.bonds:
            if i in (b.a, b.b):
                j = b.b if b.a == i else b.a
                if s.atoms[j].kind == 'multi':
                    continue
                vx, vy = s.atoms[j].x - ax, s.atoms[j].y - ay
                n = math.hypot(vx, vy)
                vs.append(math.atan2(-vy / n, vx / n))
        if not vs:
            deg = 90.0
        elif len(vs) == 1:
            deg = math.degrees(vs[0]) + 180 + 60
        else:
            angs = sorted(vs)
            gaps = [(((angs[(k + 1) % len(angs)] - angs[k]) % (2 * math.pi)) or 2 * math.pi, k)
                    for k in range(len(angs))]
            g, k = max(gaps)
            deg = math.degrees(angs[k] + g / 2)
    hp = pol((ax, ay), deg, length)
    h = s.add_atom_label(hp[0], hp[1], label)
    s.add_bond((ax, ay), h, color=color)
    if color:
        s.paint(h, color)
    return h


def allene_dot(s, p):
    """draw the central allene carbon at p as a dot (•) instead of a bare vertex; its two
    double bonds are centred, as ChemDraw draws allenes."""
    i = s._find_atom(p)
    s.atoms[i].label = DOT
    for b in s.bonds:
        if i in (b.a, b.b) and b.order == 2:
            b.pos = 'center'


def stretch(s, p_fixed, p_move, length):
    """move the atom at p_move along p_fixed -> p_move so the bond is `length` pt long.
    Use it to give a metal label from a SMILES '*' the metal bond length:
    stretch(s, m[c], m[star], ML)."""
    i = s._find_atom(p_move)
    dx, dy = p_move[0] - p_fixed[0], p_move[1] - p_fixed[1]
    L = math.hypot(dx, dy)
    s.atoms[i].x = p_fixed[0] + dx / L * length
    s.atoms[i].y = p_fixed[1] + dy / L * length
    return (s.atoms[i].x, s.atoms[i].y)


def phenyl(s, p_attach, deg):
    """benzene ring bonded to the atom at p_attach; first ring atom at angle deg.
    Returns the six ring atom positions."""
    r0 = pol(p_attach, deg)
    c = pol(r0, deg)
    pts = [pol(c, deg + 180 + 60 * k) for k in range(6)]
    ids = [s.add_atom_label(q[0], q[1], 'C') for q in pts]
    s.add_bond(p_attach, ids[0])
    for k in range(6):
        s.add_bond(ids[k], ids[(k + 1) % 6], order=2 if k % 2 == 0 else 1)
    return ids


# ------------------------------------------------------------------ arrows and boxes
def arrow_with_conditions(s, x1, y, above=(), below=(), min_len=60, pad=8, color=None,
                          dashed=False, head='full', step=11.5, eq=False):
    """reaction arrow starting at x1 on height y, long enough for its condition lines
    (centred above and below). eq=True draws an equilibrium arrow instead.
    Returns the x of the arrow head."""
    widths = [text_width(t) for t in list(above) + list(below)] or [0]
    L = max(min_len, max(widths) + 2 * pad)
    x2 = x1 + L
    if eq:
        s.add_eq_arrows(x1, y, x2, y, color=color)
    else:
        s.add_arrow(x1, y, x2, y, color=color, dashed=dashed, head=head)
    cx = (x1 + x2) / 2
    yy = y - 4.0
    for t in reversed(list(above)):
        s.add_text(cx, yy, t, align='center', color=color)
        yy -= step
    yy = y + step
    for t in below:
        s.add_text(cx, yy, t, align='center', color=color)
        yy += step
    return x2


def plus(s, x, y, color=None):
    s.add_text(x, y, '+', align='center', valign='center', color=color)


def caption_under(s, box, text, dy=12, color=None):
    """caption centred under an ink box (x0, y0, x1, y1), e.g. a yield or a compound label."""
    return s.add_text((box[0] + box[2]) / 2, box[3] + dy, text, align='center', color=color)


def via_bracket(s, box, pad=4, label='via'):
    """square brackets around a box with an italic label (e.g. 'via') at the upper left."""
    x0, y0, x1, y1 = box
    s.add_bracket(x0 - pad, y0 - pad, (x1 - x0) + 2 * pad, (y1 - y0) + 2 * pad, kind='square')
    if label:
        s.add_text(x0 - pad, y0 - pad - 3, '<i>%s</i>' % label)


def line(s, p, q, dashed=True, color=None):
    """plain graphic line (not a bond), e.g. a metal to an arene centroid."""
    s.add_arrow(p[0], p[1], q[0], q[1], head='none', dashed=dashed, color=color)


def fill_box(s, box, pad=4.0, fill='fill', rounded=True):
    """filled box behind a structure or a group of objects; box = (x0, y0, x1, y1) or a Mark.
    Filled boxes are always drawn behind everything else."""
    if isinstance(box, Mark):
        box = box.bbox()
    x0, y0, x1, y1 = box
    s.add_rect(x0 - pad, y0 - pad, (x1 - x0) + 2 * pad, (y1 - y0) + 2 * pad, fill=fill, rounded=rounded)
    return (x0 - pad, y0 - pad, x1 + pad, y1 + pad)


def label_box(s, x_right, y_base, text, fill, color=None, pad=5):
    """filled box with a caption inside; right edge at x_right, text baseline at y_base."""
    w = text_width(text) + 2 * pad
    s.add_rect(x_right - w, y_base - 10.5, w, 14.5, fill=fill)
    s.add_text(x_right - w / 2, y_base, text, align='center', color=color)
    return x_right - w


# ------------------------------------------------------------------ moving parts of a scene
def _shift_item(it, dx, dy):
    k = it['kind']
    if k in ('text', 'rect', 'bracket'):
        it['x'] += dx
        it['y'] += dy
    elif k in ('arrow', 'eq'):
        it['tail'] = (it['tail'][0] + dx, it['tail'][1] + dy)
        it['head'] = (it['head'][0] + dx, it['head'][1] + dy)
    elif k == 'arc':
        it['c'] = (it['c'][0] + dx, it['c'][1] + dy)
    elif k == 'oval':
        it['cx'] += dx
        it['cy'] += dy
    else:
        raise KeyError(k)


def shift(s, atom_ids, item_ids, dx, dy):
    """translate a subset of a scene (atoms by index, items by index)."""
    for i in atom_ids:
        s.atoms[i].x += dx
        s.atoms[i].y += dy
    for i in item_ids:
        _shift_item(s.items[i], dx, dy)


def sub_bbox(s, atom_ids, item_ids):
    """ink box of a subset of a scene (atoms with the bonds among them, plus items)."""
    t = Scene()
    t.st = dict(s.st)
    amap = {}
    for k, i in enumerate(sorted(atom_ids)):
        t.atoms.append(copy.copy(s.atoms[i]))
        amap[i] = k
    for a in t.atoms:
        if getattr(a, 'attach', None):
            a.attach = [amap[j] for j in a.attach if j in amap]
    for b in s.bonds:
        if b.a in amap and b.b in amap:
            nb = copy.copy(b)
            nb.a, nb.b = amap[b.a], amap[b.b]
            t.bonds.append(nb)
    t.items = [s.items[i] for i in sorted(item_ids)]
    return t.bbox()


class Mark:
    """remember where a scene stood, to move or measure everything added after it.

        m = Mark(s); ...draw...; m.shift(dx, dy); box = m.bbox()
    """

    def __init__(self, s):
        self.s = s
        self.na, self.ni = len(s.atoms), len(s.items)

    def ids(self):
        return list(range(self.na, len(self.s.atoms))), list(range(self.ni, len(self.s.items)))

    def bbox(self):
        a, i = self.ids()
        return sub_bbox(self.s, a, i)

    def shift(self, dx, dy):
        a, i = self.ids()
        shift(self.s, a, i, dx, dy)


def merge(dst, src, dx=0.0, dy=0.0):
    """copy everything drawn in scene `src` into scene `dst`, shifted by (dx, dy).
    Drawing a part in its own Scene and merging it is the safe way to build a figure from
    pieces: atoms are found by position, so two pieces drawn at the same coordinates in one
    scene would get bonded to each other's atoms."""
    base_a, base_g = len(dst.atoms), len(dst.groups)
    for a in src.atoms:
        na = copy.copy(a)
        na.x, na.y = a.x + dx, a.y + dy
        na.attach = [j + base_a for j in a.attach]
        if a.group is not None:
            na.group = a.group + base_g
        dst.atoms.append(na)
    for b in src.bonds:
        nb = copy.copy(b)
        nb.a, nb.b = b.a + base_a, b.b + base_a
        dst.bonds.append(nb)
    for it in src.items:
        ni = copy.deepcopy(it)
        _shift_item(ni, dx, dy)
        dst.items.append(ni)
    for g in src.groups:
        ng = dict(g)
        ng['atoms'] = [i + base_a for i in g['atoms']]
        dst.groups.append(ng)
    dst._frag_record = None
    return dst


# ------------------------------------------------------------------ figures made of rows
class RowFigure:
    """A figure made of stacked rows, e.g. one literature reaction per row.

        fig = RowFigure(width=468)
        fig.row('Author, 2024', draw_fn, tag='optional tag')   # draw_fn(scene) draws anywhere
        s = fig.build()                                        # rows stacked and centred
        save(s, 'out/figure')

    Each row is drawn by its own function, in its own scene, at any coordinates; build()
    measures it, stacks the rows top to bottom, centres each body between the margins and adds
    separators. Titles are bold 10 pt; the tag follows in italics (tag_color).

    width          canvas width in pt (468 = 6.5 in)
    title_position 'top' (title line above the body) or 'left' (title in a left column of
                   width left_column)
    row_gap        space between rows (pt); a separator line sits in the middle of it
    rule_color     colour of the separator ('rule' = light grey; None = no line, e.g. acs-plain)
    row(..., align='center'|'left')  horizontal placement of that row's body
    """

    def __init__(self, width=468.0, margin=6.0, title_position='top', left_column=100.0,
                 row_gap=10.0, title_gap=8.0, rule_color='rule', tag_color=None, style=None):
        self.width, self.margin = float(width), float(margin)
        self.title_position = title_position
        self.left_column = left_column
        self.row_gap, self.title_gap = row_gap, title_gap
        self.rule_color, self.tag_color = rule_color, tag_color
        self.style = dict(style or {})
        self.rows = []

    def row(self, title, draw, tag=None, align='center'):
        """add a row; draw(scene) adds the row's body; align 'center'|'left'."""
        self.rows.append(dict(title=title, draw=draw, tag=tag, align=align))
        return self

    def build(self):
        s = Scene(**self.style)
        x0, x1 = self.margin, self.width - self.margin
        y = 0.0
        for k, r in enumerate(self.rows):
            if k:
                if self.rule_color:
                    s.add_rule(x0, x1, y + self.row_gap / 2, color=self.rule_color)
                y += self.row_gap
            top = y
            if self.title_position == 'top':
                tb = s.add_text(x0, top + 10.0, '<b>%s</b>' % r['title'])
                if r['tag']:
                    s.add_text(tb[2] + 8, top + 10.0, '<i>%s</i>' % r['tag'], color=self.tag_color)
                body_top = top + 10.0 + self.title_gap
                bx0, bx1 = x0, x1
                title_bottom = top + 12.0
            else:
                lines = wrap('<b>%s</b>' % r['title'], self.left_column - 6)
                if r['tag']:
                    lines += ['<i>%s</i>' % t for t in wrap(r['tag'], self.left_column - 6)]
                body_top = top
                bx0, bx1 = x0 + self.left_column, x1
                title_bottom = None
            part = Scene(**self.style)
            r['draw'](part)
            b = part.bbox()
            dx = ((bx0 + bx1) / 2 - (b[0] + b[2]) / 2) if r['align'] == 'center' else (bx0 - b[0])
            merge(s, part, dx, body_top - b[1])
            bottom = body_top + (b[3] - b[1])
            if self.title_position == 'left':
                h = 11.5 * len(lines)
                ty = top + max(0.0, ((bottom - top) - h) / 2) + 9.0
                for t in lines:
                    s.add_text(x0, ty, t, color=self.tag_color if t.startswith('<i>') else None)
                    ty += 11.5
                bottom = max(bottom, top + h)
            y = max(bottom, title_bottom or 0.0)
        return s


# ------------------------------------------------------------------ output
def save(s, base, png=True, cdxml=True, check=True, dpi=600, quiet=False):
    """write base.cdxml (+ base.png) and run the RDKit read-back check.

    Prints one line, e.g. "figure: self-check PASS", followed by any drawing warnings (such as a
    bond hidden behind its labels). Returns the check result (True/False, None if not run).
    What PASS means: every fragment was read back with the same number of nodes and bonds, the
    organic skeleton (elements, charges, bond orders) matches, and untouched SMILES molecules
    give back the same SMILES. Fragments made only of labels ([Fe], L, Ar ...) are checked for
    node and bond counts only. PASS says nothing about how the PNG looks: always look at it."""
    import warnings
    d = os.path.dirname(base)
    if d:
        os.makedirs(d, exist_ok=True)
    ok = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        if cdxml:
            s.to_cdxml(base + '.cdxml', name=os.path.basename(base))
        if png:
            s.to_png(base + '.png', dpi=dpi)
    msgs = sorted({str(w.message) for w in caught})
    bonded = {b.a for b in s.bonds} | {b.b for b in s.bonds}
    for i, a in enumerate(s.atoms):
        if a.group is None and a.kind != 'multi' and i not in bonded:
            msgs.append('label %r at (%.1f, %.1f) has no bonds: use add_text for free text; if it '
                        'should be bonded, another atom probably sits at the same point'
                        % (a.label if a.label is not None else _symbol(a.elem), a.x, a.y))
    if cdxml and check:
        ok, rep = s.check_cdxml(base + '.cdxml', verbose=False)
        msgs = [r for r in rep if 'MISMATCH' in r or 'NOT READ' in r] + msgs
    if not quiet:
        print('%s: self-check %s' % (os.path.basename(base), 'not run' if ok is None else ('PASS' if ok else 'FAIL')))
        for m in msgs:
            print('  WARNING:', m)
    return ok
