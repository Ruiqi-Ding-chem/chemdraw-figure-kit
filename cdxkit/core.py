#!/usr/bin/env python3
"""cdxkit.core - one scene description -> editable ChemDraw CDXML + matching PNG.

Coordinates are in points (pt), y grows downwards (same as CDXML).
Style defaults follow the ChemDraw "ACS Document 1996" style sheet.

    from cdxkit import Scene
    s = Scene()
    m = s.add_smiles('C=CCC', 80, 60)            # {atom index: (x, y)}
    fe = s.add_atom_label(80, 40, '[Fe]<sup>+</sup>')
    s.add_bond(fe, m.mid(0, 1), style='dashed')  # eta-2: bond to a C=C midpoint
    s.add_arrow(110, 60, 150, 60); s.add_text(130, 56, 'base', align='center')
    s.to_cdxml('fig.cdxml'); s.to_png('fig.png', dpi=600)
    s.check_cdxml('fig.cdxml')                   # RDKit read-back self-check

See SKILL.md for the API table and README.md for an overview and known limitations.
"""
from __future__ import annotations

import html as _html
import math
import re
import warnings
from xml.sax.saxutils import escape as _xesc, quoteattr as _qattr

import numpy as np

__version__ = '0.9.2'

# colour name -> (rgb, CDXML colour index). Index 0/1 are ChemDraw's black/white, the
# colortable entries start at 2 (8 standard entries -> 2..9), our extra entries 10..14.
PALETTE = {
    'black': ((0.0, 0.0, 0.0), 0),
    'grey': ((0x79 / 255.0,) * 3, 10),
    'red': ((0xB0 / 255.0, 0x00 / 255.0, 0x2A / 255.0), 11),
    'navy': ((0x1C / 255.0, 0x28 / 255.0, 0x99 / 255.0), 12),
    'fill': ((0xD9 / 255.0, 0xE6 / 255.0, 0xF2 / 255.0), 13),
    'rule': ((0xB4 / 255.0,) * 3, 14),
    'redfill': ((0xF4 / 255.0, 0xDA / 255.0, 0xDF / 255.0), 15),
    'navyfill': ((0xD8 / 255.0, 0xDC / 255.0, 0xF2 / 255.0), 16),
    'greyfill': ((0xE8 / 255.0,) * 3, 17),
}


_EXTRA_COLORS = []   # (name, rgb) registered at run time; CDXML colour index = 18 + k


def _hex_rgb(h):
    h = h.lstrip('#')
    return tuple(int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4))


def register_color(name, rgb):
    """Add a named colour ('#RRGGBB' or an (r, g, b) tuple in 0..1) to the palette and to the
    CDXML colour table. Idempotent: an existing name is returned unchanged."""
    if name in PALETTE:
        return name
    val = _hex_rgb(rgb) if isinstance(rgb, str) else tuple(float(c) for c in rgb)
    PALETTE[name] = (val, 18 + len(_EXTRA_COLORS))
    _EXTRA_COLORS.append((name, val))
    return name


def _colortable_extra():
    return ''.join(('<color r="%.4f" g="%.4f" b="%.4f"/>' % c) + chr(10) for _, c in _EXTRA_COLORS)


def _cidx(c):
    return PALETTE[c or 'black'][1]


def _crgb(c):
    return PALETTE[c or 'black'][0]


def _norm_op(op):
    if op[0] == 'line' and len(op) == 4:
        return op + ('black',)
    if op[0] in ('poly', 'glyphs') and len(op) == 2:
        return op + ('black',)
    return op

# ----------------------------------------------------------------------------
# style
# ----------------------------------------------------------------------------
ACS1996 = dict(
    BondLength=14.4, LineWidth=0.6, BoldWidth=2.0, HashSpacing=2.5,
    MarginWidth=1.6, BondSpacing=18.0, ChainAngle=120,
    LabelSize=10.0, CaptionSize=10.0, Font='Arial',
    # ChemDraw arrow defaults; units = 1/100 of LineWidth
    HeadSize=1000, ArrowheadCenterSize=875, ArrowheadWidth=250, ArrowShaftSpacing=300,
)
SUB_SCALE = 0.75          # size of sub/superscript glyphs
SUB_DROP = 0.25           # subscript baseline drop  (x font size)
SUP_RISE = 0.42           # superscript baseline rise (x font size)
LABEL_BASELINE = 0.39     # ChemDraw puts a label's baseline 0.39*size below the atom
LINE_HEIGHT = 1.18        # multi-line captions
WEDGE_WIDTH = 2.6         # wide end of wedge / hashed wedge bonds (pt)
DASH_BOND = (1.25, 1.25)  # dashed bond: on, off (pt)
DASH_LINE = (2.2, 1.6)    # dashed arrows / boxes
GENERIC_NICKNAMES = {'R', "R'", 'R"', 'Ar', 'X', 'Y', 'Z', 'Nu', 'E', 'L', 'M', 'G',
                     'Alk', 'Het', 'Hal', 'Q', 'A', 'D', 'R1', 'R2', 'R3', 'R4', 'R5'}

_EL_SYMBOLS = None


def _ptable():
    global _EL_SYMBOLS
    if _EL_SYMBOLS is None:
        try:
            from rdkit import Chem
            pt = Chem.GetPeriodicTable()
            _EL_SYMBOLS = {pt.GetElementSymbol(z): z for z in range(1, 119)}
        except Exception:  # rdkit missing: minimal table
            _EL_SYMBOLS = {s: z for z, s in enumerate(
                'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn '
                'Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce '
                'Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi'.split(), 1)}
    return _EL_SYMBOLS


def _symbol(z):
    for s, n in _ptable().items():
        if n == z:
            return s
    return '*'


# ----------------------------------------------------------------------------
# small geometry helpers
# ----------------------------------------------------------------------------
def _v(p):
    return np.asarray(p, dtype=float)


def _unit(v):
    n = float(np.hypot(v[0], v[1]))
    return v / n if n > 1e-9 else np.zeros(2)


def _left(u):
    """visual-left normal of direction u (y axis points down)."""
    return np.array([u[1], -u[0]])


def mid(p1, p2):
    """midpoint of two (x, y) points."""
    return ((p1[0] + p2[0]) / 2.0, (p1[1] + p2[1]) / 2.0)


def _arcpt(cx, cy, r, deg):
    a = math.radians(deg)
    return np.array([cx + r * math.cos(a), cy - r * math.sin(a)])


def _dash(pts, on, off):
    """split a polyline into dash polylines (dash lengths adjusted to start and end with a dash)."""
    pts = np.asarray(pts, float)
    seg = np.hypot(*np.diff(pts, axis=0).T)
    total = float(seg.sum())
    if total < 1e-6:
        return []
    n = max(1, int(round((total + off) / (on + off))))
    on2 = (total - (n - 1) * off) / n if n > 1 else total
    if on2 <= 0.2:
        n = max(1, int(total / (on + off)))
        on2 = (total - (n - 1) * off) / n
    cum = np.concatenate([[0], np.cumsum(seg)])

    def at(s):
        i = min(np.searchsorted(cum, s, side='right') - 1, len(seg) - 1)
        t = (s - cum[i]) / seg[i] if seg[i] > 0 else 0
        return pts[i] + t * (pts[i + 1] - pts[i])

    out = []
    for k in range(n):
        s0 = k * (on2 + off)
        s1 = s0 + on2
        inner = [pts[i] for i in range(1, len(pts) - 1) if s0 < cum[i] < s1]
        out.append([at(s0)] + inner + [at(s1)])
    return out


# ----------------------------------------------------------------------------
# markup: <sub> <sup> <i> <b>
# ----------------------------------------------------------------------------
_TAG = re.compile(r'(</?(?:sub|sup|i|b)>)', re.I)
_SUBSUP = frozenset(('sub', 'sup'))


def parse_markup(s):
    """'CO<sub>2</sub>Me' -> [('CO', {}), ('2', {'sub'}), ('Me', {})]  (flags are frozensets)."""
    runs, st = [], {'sub': 0, 'sup': 0, 'i': 0, 'b': 0}
    for tok in _TAG.split(s):
        if not tok:
            continue
        m = re.fullmatch(r'<(/?)(sub|sup|i|b)>', tok, re.I)
        if m:
            k = m.group(2).lower()
            st[k] = max(0, st[k] + (-1 if m.group(1) else 1))
            continue
        runs.append((_html.unescape(tok), frozenset(k for k, v in st.items() if v)))
    return runs


def _merge(runs):
    out = []
    for t, f in runs:
        if out and out[-1][1] == f:
            out[-1] = (out[-1][0] + t, f)
        else:
            out.append((t, f))
    return out


def formula_runs(runs):
    """ChemDraw 'formula' face for atom labels: digits after a letter/bracket become
    subscripts, a trailing charge (+, -, 2+ ...) becomes a superscript."""
    out, prev, prev_sub = [], '', False
    for ri, (txt, fl) in enumerate(runs):
        if fl & _SUBSUP or not txt:
            out.append((txt, fl))
            prev, prev_sub = (txt[-1:] or prev), ('sub' in fl)
            continue
        cstart = len(txt)
        if ri == len(runs) - 1:
            m = re.search(r'\d*[+\-−]+$', txt)
            if m and (m.start() > 0 or ri > 0):
                cstart = m.start()
        for ci, ch in enumerate(txt):
            if ci >= cstart:
                f = fl | {'sup'}
                prev_sub = False
            elif ch.isdigit() and (prev.isalpha() or prev in ')]' or (prev.isdigit() and prev_sub)):
                f = fl | {'sub'}
                prev_sub = True
            else:
                f = fl
                prev_sub = False
            out.append((ch, frozenset(f)))
            prev = ch
    return _merge(out)


# ----------------------------------------------------------------------------
# label text order in the CDXML
#
# ChemDraw stores an atom label in typed order, attached atom first ("OTBDPS"), and draws a
# label that lies left of its bond with the units reversed ("TBDPSO"). It parses every label
# again when it opens a file, so a label stored as shown ("TBDPSO") comes out reversed
# ("OTBDPS"). cdxkit lays labels out as shown; typed_order() turns a right-justified label
# back into typed order, splitting it into units the way ChemDraw does. When the split is not
# certain (unknown abbreviations, primes, brackets, formulas such as C5H11), the label is stored
# as shown with LabelDisplay="Right", which tells ChemDraw to draw it exactly as stored.
# ----------------------------------------------------------------------------
# multi-capital abbreviations that ChemDraw 23 reads as one unit (checked by opening and saving
# test files in ChemDraw; a name not listed here falls back to LabelDisplay="Right")
_UNIT_CAPS = ('TBDPS', 'TBDMS', 'TIPS', 'TBS', 'TMS', 'TES', 'PMB', 'MOM', 'SEM', 'THP')
# Capital + lowercase abbreviations read as one unit (elements are units too)
_UNIT_WORDS = {'Me', 'Et', 'Pr', 'Bu', 'Ph', 'Bn', 'Bz', 'Ac', 'Ts', 'Ms', 'Tf', 'Piv', 'Boc', 'Cbz',
               'Cy', 'Mes', 'Ar', 'R', 'X', 'L'}
_UNIT_PREFIX = re.compile(r'(?:sec|tert|[nitsc])-')


def _label_units(chars):
    """[(ch, face)] as shown -> list of units (each a list of (ch, face)), or None if unsure."""
    text = ''.join(c for c, _ in chars)
    n = len(text)
    units, prefix, i = [], [], 0
    while i < n:
        ch, f = chars[i]
        script = f & 96 in (32, 64)                    # explicit sub/superscript
        count = ch.isdigit() and f & 96 == 96          # digit in formula face -> subscript
        charge = ch in '+-−' and i == n - 1            # trailing charge
        if script or count or charge or ch in '′″':
            if not units or prefix or ch in '′″':
                return None                           # ChemDraw splits primes off: not safe
            units[-1].append(chars[i])
            i += 1
            continue
        m = _UNIT_PREFIX.match(text, i)
        if m and m.end() < n and text[m.end()].isupper():
            prefix = list(chars[i:m.end()])
            i = m.end()
            continue
        if ch == '(':
            j = text.find(')', i)
            if j < 0:
                return None
            unit = list(chars[i:j + 1])
            i = j + 1
        elif ch.isupper():
            cap = next((u for u in _UNIT_CAPS if text.startswith(u, i)
                        and not text[i + len(u):i + len(u) + 1].islower()), None)
            if cap:
                j = i + len(cap)
            else:
                j = i + 1
                while j < n and text[j].islower() and chars[j][1] & 96 == chars[i][1] & 96:
                    j += 1
                word = text[i:j]
                if word not in _UNIT_WORDS and word not in _ptable():
                    return None
            unit = list(chars[i:j])
            i = j
        else:
            return None
        units.append(prefix + unit)
        prefix = []
    if prefix or not units:
        return None
    # a molecular formula (C5H11, C6F5 ...) is one unit for ChemDraw, so it is never reversed
    u0 = ''.join(c for c, _ in units[0])
    if len(units) > 1 and u0[-1].isdigit() and _UNIT_PREFIX.sub('', u0).rstrip('0123456789') == 'C':
        return None
    return units


def typed_order(cdx):
    """runs [(text, face)] of a right-justified label as shown -> the same runs in ChemDraw's
    typed order ('TBDPSO' -> 'OTBDPS', 't-BuO2S' -> 'SO2t-Bu'), or None when the label cannot
    be split into units with certainty."""
    chars = [(c, f) for t, f in cdx for c in t]
    units = _label_units(chars)
    if units is None:
        return None
    out = []
    for c, f in (x for u in reversed(units) for x in u):
        if out and out[-1][1] == f:
            out[-1] = (out[-1][0] + c, f)
        else:
            out.append((c, f))
    return out


def _face(fl, label=False):
    f = 96 if label else 0
    if 'sub' in fl:
        f = 32
    if 'sup' in fl:
        f = 64
    if 'b' in fl:
        f |= 1
    if 'i' in fl:
        f |= 2
    return f


# ----------------------------------------------------------------------------
# fonts / glyph layout (all text is drawn as glyph outlines)
# ----------------------------------------------------------------------------
class _Fonts:
    def __init__(self, family='Arial'):
        from matplotlib import font_manager as fm
        self.files = {}
        for b in (0, 1):
            for i in (0, 1):
                fp = fm.FontProperties(family=family, weight='bold' if b else 'normal',
                                       style='italic' if i else 'normal')
                self.files[(b, i)] = fm.findfont(fp)
        self._ft, self._adv, self._glyph = {}, {}, {}

    def advance(self, ch, b, i, size):
        key = (ch, b, i)
        if key not in self._adv:
            from matplotlib.ft2font import FT2Font, LOAD_NO_HINTING
            if (b, i) not in self._ft:
                f = FT2Font(self.files[(b, i)])
                f.set_size(100, 72)
                self._ft[(b, i)] = f
            g = self._ft[(b, i)].load_char(ord(ch), flags=LOAD_NO_HINTING)
            self._adv[key] = g.linearHoriAdvance / 65536.0 / 100.0
        return self._adv[key] * size

    def glyph(self, ch, b, i, size):
        """matplotlib Path of one glyph at the origin, font units = pt, y up."""
        key = (ch, b, i, round(size, 3))
        if key not in self._glyph:
            from matplotlib.textpath import TextPath
            from matplotlib.font_manager import FontProperties
            if ch.isspace():
                self._glyph[key] = None
            else:
                t = ch.replace('$', r'\$')
                self._glyph[key] = TextPath((0, 0), t, size=size,
                                            prop=FontProperties(fname=self.files[(b, i)]))
        return self._glyph[key]


_FONTS = None


def _fonts():
    global _FONTS
    if _FONTS is None:
        _FONTS = _Fonts(ACS1996['Font'])
    return _FONTS


def _layout(runs, size, pretty_minus=True):
    """runs -> lines of glyphs. glyph = dict(ch, b, i, fs, x, dy, adv) relative to line origin."""
    F = _fonts()
    lines, cur, x = [], [], 0.0
    for txt, fl in runs:
        b, it = int('b' in fl), int('i' in fl)
        fs = size * (SUB_SCALE if fl & _SUBSUP else 1.0)
        dy = size * SUB_DROP if 'sub' in fl else (-size * SUP_RISE if 'sup' in fl else 0.0)
        for ch in txt:
            if ch == '\n':
                lines.append((cur, x))
                cur, x = [], 0.0
                continue
            dch = '−' if (pretty_minus and ch == '-' and 'sup' in fl) else ch
            adv = F.advance(dch, b, it, fs)
            cur.append(dict(ch=dch, b=b, i=it, fs=fs, x=x, dy=dy, adv=adv))
            x += adv
    lines.append((cur, x))
    return lines


def _glyph_geom(g, ox, base):
    """polygons (scene coords, flattened curves) of a placed glyph."""
    path = _fonts().glyph(g['ch'], g['b'], g['i'], g['fs'])
    if path is None:
        return []
    polys, cur = [], []
    x0, y0 = ox + g['x'], base + g['dy']
    for seg, code in path.iter_bezier():
        ctrl = seg.control_points
        if code == 1:  # MOVETO
            if len(cur) > 2:
                polys.append(np.array(cur))
            cur = [ctrl[0]]
        elif code == 79 or len(ctrl) == 1:  # CLOSEPOLY
            continue
        elif len(ctrl) == 2:
            cur.append(ctrl[1])
        else:
            ts = np.linspace(0, 1, 7)[1:]
            cur.extend(seg(ts))
    if len(cur) > 2:
        polys.append(np.array(cur))
    return [np.column_stack([p[:, 0] + x0, y0 - p[:, 1]]) for p in polys]


class _Placed:
    """a laid-out piece of text (atom label or caption) in scene coordinates."""

    def __init__(self, lines, size, ox_list, baselines):
        self.lines, self.size = lines, size
        self.ox, self.base = ox_list, baselines
        self.polys = []
        for (glyphs, _w), ox, bl in zip(lines, ox_list, baselines):
            for g in glyphs:
                self.polys.extend(_glyph_geom(g, ox, bl))
        if self.polys:
            allp = np.vstack(self.polys)
            self.ink = (allp[:, 0].min(), allp[:, 1].min(), allp[:, 0].max(), allp[:, 1].max())
        else:
            x = ox_list[0]
            self.ink = (x, baselines[0] - 0.7 * size, x, baselines[0])
        e0 = [p for p in self.polys]
        if e0:
            self._P = np.vstack([p for p in e0])
            self._Q = np.vstack([np.roll(p, -1, axis=0) for p in e0])
        else:
            self._P = self._Q = np.zeros((0, 2))

    def dist(self, pts):
        """min distance of points to the glyph outlines."""
        if len(self._P) == 0:
            return np.full(len(pts), 1e9)
        P, Q = self._P[None, :, :], self._Q[None, :, :]
        X = pts[:, None, :]
        d = Q - P
        L2 = np.maximum((d ** 2).sum(-1), 1e-12)
        t = np.clip(((X - P) * d).sum(-1) / L2, 0, 1)
        proj = P + t[..., None] * d
        return np.sqrt(((X - proj) ** 2).sum(-1)).min(axis=1)

    def bbox(self):
        """text box (advance width x line box) for CDXML BoundingBox."""
        x0 = min(self.ox)
        x1 = max(ox + w for (g, w), ox in zip(self.lines, self.ox))
        return (min(x0, self.ink[0]), min(self.base[0] - 0.72 * self.size, self.ink[1]),
                max(x1, self.ink[2]), max(self.base[-1], self.ink[3]))


def _clip_toward(p_from, p_to, placed, margin):
    """walk from p_from to p_to; return the point where the segment first comes within
    `margin` of the label outline (or p_to if it never does). None if p_from is already too close."""
    p_from, p_to = _v(p_from), _v(p_to)
    L = float(np.hypot(*(p_to - p_from)))
    if L < 1e-6:
        return None
    n = max(8, int(L / 0.08))
    ts = np.linspace(0, 1, n + 1)
    pts = p_from + ts[:, None] * (p_to - p_from)
    hit = np.nonzero(placed.dist(pts) < margin)[0]
    if len(hit) == 0:
        return p_to
    k = hit[0]
    if k == 0:
        return None
    lo, hi = ts[k - 1], ts[k]
    for _ in range(12):
        m = (lo + hi) / 2
        if placed.dist((p_from + m * (p_to - p_from))[None])[0] < margin:
            hi = m
        else:
            lo = m
    return p_from + lo * (p_to - p_from)


# ----------------------------------------------------------------------------
# scene objects
# ----------------------------------------------------------------------------
DOT = '•'          # central allene carbon shown as a dot (a common ChemDraw convention)


def _is_dot(a):
    return a.kind == 'elem' and a.elem == 6 and a.label == DOT


class _Atom:
    def __init__(self, x, y, elem=6, label=None, hcount=0, charge=0, kind='elem', align=None):
        self.x, self.y = float(x), float(y)
        self.elem, self.label, self.hcount, self.charge = elem, label, hcount, charge
        self.kind = kind          # 'elem' | 'nick' | 'multi'
        self.align = align        # None (auto) | 'left' | 'right' | 'center'
        self.attach = []          # for kind == 'multi'
        self.group = None         # add_smiles call index
        self.color = None
        self.rd_idx = None

    @property
    def p(self):
        return np.array([self.x, self.y])


class _Bond:
    def __init__(self, a, b, order=1, style='solid', pos=None, color=None):
        self.a, self.b, self.order, self.style, self.pos = a, b, order, style, pos
        self.color = color


class AtomMap(dict):
    """{atom index: (x, y)} returned by add_smiles; .mid(i, j) gives a bond midpoint."""

    def mid(self, i, j):
        return mid(self[i], self[j])


class Scene:
    def __init__(self, **style):
        self.st = dict(ACS1996)
        self.st.update(style)
        self.atoms, self.bonds, self.items, self.groups = [], [], [], []
        self._frag_record = None

    # ------------------------------------------------------------ molecules
    def add_smiles(self, smiles, x, y, rotate=0, flip=False, labels=None, coordgen=False):
        """Lay out a SMILES with RDKit, scale to BondLength, centre its atom box on (x, y).
        rotate: degrees, counter-clockwise on paper. flip: mirror left-right (before rotating).
        labels: {atom index: text} or {atom index: (text, 'left'|'right'|'center')} to replace
        an atom's label with an abbreviation ('Ar', 'R', '[Fe]', 'TIPSO'; markup allowed).
        Returns AtomMap {atom index: (x, y)}."""
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError('bad SMILES: %r' % smiles)
        rdDepictor.SetPreferCoordGen(bool(coordgen))
        rdDepictor.Compute2DCoords(mol)
        conf = mol.GetConformer()
        try:
            Chem.WedgeMolBonds(mol, conf)
        except Exception:
            pass
        kek = Chem.Mol(mol)
        try:
            Chem.Kekulize(kek, clearAromaticFlags=True)
        except Exception:
            pass
        xy = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y]
                       for i in range(mol.GetNumAtoms())])
        if mol.GetNumBonds():
            bl = np.mean([np.hypot(*(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()]))
                          for b in mol.GetBonds()])
        else:
            bl = 1.5
        P = xy * (self.st['BondLength'] / bl)
        P[:, 1] *= -1                       # y down
        if flip:
            P[:, 0] *= -1
        a = math.radians(rotate)
        c, s = math.cos(a), math.sin(a)
        P = np.column_stack([c * P[:, 0] + s * P[:, 1], -s * P[:, 0] + c * P[:, 1]])
        P += np.array([x, y]) - (P.min(axis=0) + P.max(axis=0)) / 2
        labels = labels or {}
        if self.atoms:
            old = np.array([[a.x, a.y] for a in self.atoms])
            dmin = np.min(np.hypot(old[:, None, 0] - P[None, :, 0], old[:, None, 1] - P[None, :, 1]))
            if dmin < 0.6:
                warnings.warn('SMILES %r placed on top of existing atoms; later bonds drawn to those '
                              'points may attach to the wrong atom. Draw it at its final position.'
                              % smiles, stacklevel=2)
        gi = len(self.groups)
        base = len(self.atoms)
        amap = AtomMap()
        for at in kek.GetAtoms():
            i = at.GetIdx()
            lab = labels.get(i)
            align = None
            if isinstance(lab, (tuple, list)):
                lab, align = lab
            z = at.GetAtomicNum()
            if z == 0 and lab is None:
                lab = '*'
            A = _Atom(P[i, 0], P[i, 1], elem=z, label=lab, hcount=at.GetTotalNumHs(),
                      charge=at.GetFormalCharge(), align=align)
            if lab is not None:
                A.kind = 'nick'
            A.group, A.rd_idx = gi, i
            self.atoms.append(A)
            amap[i] = (float(P[i, 0]), float(P[i, 1]))
        for b in kek.GetBonds():
            o = {1.0: 1, 2.0: 2, 3.0: 3}.get(b.GetBondTypeAsDouble(), 1)
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            d = mol.GetBondWithIdx(b.GetIdx()).GetBondDir()
            style = 'solid'
            if o == 1 and d == Chem.BondDir.BEGINWEDGE:
                style = 'wedge'
            elif o == 1 and d == Chem.BondDir.BEGINDASH:
                style = 'hash'
            self.bonds.append(_Bond(base + i, base + j, o, style))
        self.groups.append(dict(smiles=smiles, atoms=list(range(base, len(self.atoms))),
                                labels=dict(labels), nbonds=mol.GetNumBonds()))
        return amap

    def add_atom_label(self, x, y, text, align=None):
        """A free atom label (metal, ligand ...). Plain element symbols ('Fe', 'Pd') become real
        atoms; anything else ('[Fe]<sup>+</sup>', 'L<sub>n</sub>Pd') an uninterpreted label.
        Returns (x, y) for add_bond."""
        if self._find_atom((x, y)) is not None:
            warnings.warn('atom %r placed on top of an existing atom at (%.1f, %.1f); bonds to this '
                          'point will attach to the existing atom. Draw each fragment at its final '
                          'position, or move the earlier one away first.' % (text, x, y), stacklevel=2)
        plain = ''.join(t for t, _ in parse_markup(text))
        if plain in _ptable() and plain == text and plain not in GENERIC_NICKNAMES:
            A = _Atom(x, y, elem=_ptable()[plain], label=None, hcount=0, align=align)
        else:
            A = _Atom(x, y, elem=0, label=text, kind='nick', align=align)
        self.atoms.append(A)
        return (float(x), float(y))

    def _find_atom(self, p, tol=0.6):
        for i, a in enumerate(self.atoms):
            if a.kind != 'multi' and abs(a.x - p[0]) < tol and abs(a.y - p[1]) < tol:
                return i
        return None

    def _find_bond_mid(self, p, tol=0.6):
        for b in self.bonds:
            A, B = self.atoms[b.a], self.atoms[b.b]
            if A.kind == 'multi' or B.kind == 'multi':
                continue
            m = (A.p + B.p) / 2
            if abs(m[0] - p[0]) < tol and abs(m[1] - p[1]) < tol:
                return (b.a, b.b)
        return None

    def _resolve(self, p, allow_eta=True):
        if isinstance(p, (int, np.integer)):
            return int(p)
        i = self._find_atom(p)
        if i is not None:
            return i
        if allow_eta:
            ab = self._find_bond_mid(p)
            if ab is not None:
                for k, a in enumerate(self.atoms):
                    if a.kind == 'multi' and sorted(a.attach) == sorted(ab):
                        return k
                m = (self.atoms[ab[0]].p + self.atoms[ab[1]].p) / 2
                A = _Atom(m[0], m[1], elem=0, kind='multi')
                A.attach = list(ab)
                self.atoms.append(A)
                return len(self.atoms) - 1
        self.atoms.append(_Atom(p[0], p[1]))   # new unlabeled carbon
        return len(self.atoms) - 1

    def paint(self, p, color):
        """colour the label of the atom at point p ('red', 'navy', 'grey')."""
        i = self._find_atom(p)
        if i is None:
            raise KeyError('no atom at %r' % (p,))
        self.atoms[i].color = color

    def color_bond(self, p1, p2, color, **kw):
        return self.set_bond(p1, p2, color=color, **kw)

    def add_bond(self, p1, p2, order=1, style='solid', pos=None, color=None):
        """Bond between two points. A point on an existing atom joins that atom, a point on the
        midpoint of an existing bond makes an eta-2 bond (ChemDraw multi-centre attachment),
        any other point creates a new (unlabeled) carbon.
        order 1|2|3; style 'solid'|'dashed'|'wedge'|'hash'|'bold' (wedge/hash: narrow at p1);
        pos (double bonds): None=auto, 'center', 'left', 'right' (seen walking p1 -> p2)."""
        if style not in ('solid', 'dashed', 'wedge', 'hash', 'bold'):
            raise ValueError(style)
        a = self._resolve(p1)
        b = self._resolve(p2)
        if a == b:
            raise ValueError('bond needs two different points')
        for bd in self.bonds:
            if {bd.a, bd.b} == {a, b}:
                bd.a, bd.b, bd.order, bd.style, bd.pos = a, b, order, style, pos
                bd.color = color
                return bd
        bd = _Bond(a, b, order, style, pos, color)
        self.bonds.append(bd)
        return bd

    def set_bond(self, p1, p2, **kw):
        """change order / style / pos of an existing bond given its two atom points."""
        a, b = self._find_atom(p1), self._find_atom(p2)
        for bd in self.bonds:
            if {bd.a, bd.b} == {a, b}:
                for k, v in kw.items():
                    setattr(bd, k, v)
                if 'style' in kw and kw['style'] in ('wedge', 'hash') and bd.a != a:
                    bd.a, bd.b = bd.b, bd.a
                return bd
        raise KeyError('no bond between %r and %r' % (p1, p2))

    # ------------------------------------------------------------ graphics
    def add_text(self, x, y, text, size=None, align='left', valign='baseline', color=None):
        """Caption. (x, y) = baseline anchor of the first line (valign='center': y is the
        middle of capital letters). align 'left'|'center'|'right'. Markup <sub> <sup> <i> <b>,
        '\\n' for new lines. Returns the ink bbox (x0, y0, x1, y1)."""
        size = size or self.st['CaptionSize']
        it = dict(kind='text', x=float(x), y=float(y), text=text, size=size, align=align, color=color)
        if valign == 'center':
            it['y'] = float(y) + 0.36 * size
        self.items.append(it)
        return self._place_text(it).ink

    def add_arrow(self, x1, y1, x2, y2, head='full', dashed=False, half_side='left', color=None, lw=None,
                  bold=False):
        """straight arrow from (x1, y1) to (x2, y2); head 'full'|'half'|'none'.
        head='none' gives a plain line (ChemDraw Line tool). bold=True draws ChemDraw's Bold line
        (BoldWidth thick, e.g. the bars of an energy profile); lw sets any other line width."""
        self.items.append(dict(kind='arrow', tail=(x1, y1), head=(x2, y2), headtype=head,
                               dashed=dashed, side=half_side, color=color, lw=lw, bold=bold))

    def add_arc_arrow(self, cx, cy, r, start_deg, end_deg, head='full', dashed=False, color=None,
                      head_size=None):
        """arc arrow on a circle (centre cx, cy, radius r). Angles in degrees, 0 = 3 o'clock,
        90 = 12 o'clock (counter-clockwise on paper). Runs from start_deg to end_deg: end < start
        goes clockwise. Head at end_deg. head_size=(HeadSize, ArrowheadCenterSize, ArrowheadWidth)
        in ChemDraw units (default 1000, 875, 250; ChemDraw's small curved arrows use 800, 700, 200)."""
        self.items.append(dict(kind='arc', c=(cx, cy), r=r, a0=start_deg, a1=end_deg,
                               headtype=head, dashed=dashed, color=color, hs=head_size))

    def add_eq_arrows(self, x1, y1, x2, y2, spacing=None, color=None):
        """equilibrium arrow (two half-headed shafts), forward shaft on the left of travel
        (= on top for a left-to-right arrow)."""
        sp = spacing if spacing is not None else self.st['ArrowShaftSpacing'] / 100 * self.st['LineWidth']
        self.items.append(dict(kind='eq', tail=(x1, y1), head=(x2, y2), spacing=sp, color=color))

    def add_rect(self, x, y, w, h, dashed=False, rounded=True, color=None, fill=None):
        """box; fill='fill' gives a filled box in that colour (drawn behind everything; the
        border then takes the fill colour, as ChemDraw's 'Filled' rectangle does)."""
        self.items.append(dict(kind='rect', x=x, y=y, w=w, h=h, dashed=dashed, rounded=rounded,
                               color=(fill or color), fill=fill))

    def add_oval(self, cx, cy, rx, ry=None, fill=None, color=None, dashed=False):
        """ellipse/circle centred at (cx, cy). fill: palette name for a filled oval (drawn behind
        everything, in insertion order); color: outline colour ('none' = no outline)."""
        ry = rx if ry is None else ry
        if color is None:
            color = 'none' if fill else 'black'
        self.items.append(dict(kind='oval', cx=float(cx), cy=float(cy), rx=float(rx), ry=float(ry),
                               fill=fill, color=color, dashed=dashed))

    def add_rule(self, x1, x2, y, color='rule', lw=1.2):
        """horizontal separator line between rows of a figure."""
        self.add_arrow(x1, y, x2, y, head='none', color=color, lw=lw)

    def add_bracket(self, x, y, w, h, kind='square', label=None, label_size=None, color=None):
        """pair of brackets around the box (x, y, w, h); kind 'square'|'round'|'curly'.
        label (e.g. '&#8225;' or '+') goes at the upper right, outside."""
        self.items.append(dict(kind='bracket', x=x, y=y, w=w, h=h, bkind=kind, color=color))
        if label:
            self.add_text(x + w + 1.2, y + 0.55 * (label_size or self.st['CaptionSize']), label,
                          size=label_size, color=color)

    # ------------------------------------------------------------ layout
    def _adj(self):
        adj = {i: [] for i in range(len(self.atoms))}
        for bi, b in enumerate(self.bonds):
            adj[b.a].append((b.b, bi))
            adj[b.b].append((b.a, bi))
        return adj

    def _bond_sum(self, i, adj):
        a = self.atoms[i]
        v = np.zeros(2)
        for j, _ in adj[i]:
            v += _unit(self.atoms[j].p - a.p)
        return v

    def _label_spec(self, i, adj):
        """-> (runs for drawing, cdx runs [(text, face)], justification, anchor glyph range) or None"""
        a = self.atoms[i]
        if a.kind == 'multi':
            return None
        deg = len(adj[i])
        v = self._bond_sum(i, adj)
        if a.label is not None:
            raw = parse_markup(a.label)
            runs = formula_runs(raw)
            plain = ''.join(t for t, _ in raw)
            just = a.align
            if just is None:
                if re.fullmatch(r'\[.*\].*', plain):
                    just = 'right' if v[0] > 0.3 else ('left' if v[0] < -0.3 else 'center')
                else:
                    xs = [_unit(self.atoms[j].p - a.p)[0] for j, _ in adj[i]]
                    if len(plain) > 2 and (deg >= 3 or (any(x > 0.3 for x in xs) and any(x < -0.3 for x in xs))):
                        just = 'center'
                    elif len(plain) <= 2:
                        just = 'right' if v[0] > 0.3 else 'left'
                    else:
                        just = 'right' if v[0] > 0.15 else 'left'
            cdx = [(t, _face(f, label=True)) for t, f in raw]
            n = sum(len(t) for t, _ in runs)
            if just == 'center':
                anchor = (0, n)
            elif just == 'right':
                k = n
                flat = [(ch, f) for t, f in runs for ch in t]
                while k > 1 and flat[k - 1][1] & _SUBSUP:
                    k -= 1
                anchor = (k - 1, k)
            else:
                anchor = (0, 1)
            return runs, cdx, just, anchor
        if a.elem == 6 and deg > 0:
            return None
        sym = _symbol(a.elem)
        h = a.hcount
        chg = ''
        if a.charge:
            chg = ('' if abs(a.charge) == 1 else str(abs(a.charge))) + ('+' if a.charge > 0 else '-')
        hrun = [('H', frozenset())] + ([(str(h), frozenset({'sub'}))] if h > 1 else []) if h else []
        crun = [(chg, frozenset({'sup'}))] if chg else []
        htxt = ('H' + (str(h) if h > 1 else '')) if h else ''
        if a.align in ('left', 'right', 'center'):
            just = a.align
        else:
            xs = [_unit(self.atoms[j].p - a.p)[0] for j, _ in adj[i]]
            if not h and len(sym) > 1 and (deg >= 3 or (any(x > 0.3 for x in xs) and any(x < -0.3 for x in xs))):
                just = 'center'          # e.g. a Pd with four ligands: bonds meet the middle of "Pd"
            else:
                just = 'right' if (h and v[0] > 0.15) else 'left'
        cdx = [(sym + htxt + chg, 96)]   # typed order in the CDXML; ChemDraw shows "HO" left of a bond
        if just == 'right' and h:
            runs = hrun + [(sym, frozenset())] + crun
            if chg:                      # typed N, superscript +, H3 -> ChemDraw shows H3N+
                cdx = [(sym, 96), (chg, 64), (htxt, 96)]
            k = len(htxt)
            anchor = (k, k + 1)
        else:
            runs = [(sym, frozenset())] + hrun + crun
            anchor = (0, 1)
            if just == 'center':
                anchor = (0, len(sym))
                just = 'center'
        return _merge(runs), cdx, just, anchor

    def _place_label(self, i, spec):
        a = self.atoms[i]
        runs, cdx, just, (i0, i1) = spec
        size = self.st['LabelSize']
        (glyphs, w), = _layout(runs, size)
        xa = glyphs[i0]['x']
        xb = glyphs[i1 - 1]['x'] + glyphs[i1 - 1]['adv']
        ox = a.x - (xa + xb) / 2
        base = a.y + LABEL_BASELINE * size
        pl = _Placed([(glyphs, w)], size, [ox], [base])
        pl.just, pl.cdx, pl.width = just, cdx, w
        return pl

    def _place_text(self, it):
        lines = _layout(parse_markup(it['text']), it['size'])
        oxs, bases = [], []
        for k, (g, w) in enumerate(lines):
            if it['align'] == 'center':
                ox = it['x'] - w / 2
            elif it['align'] == 'right':
                ox = it['x'] - w
            else:
                ox = it['x']
            oxs.append(ox)
            bases.append(it['y'] + k * LINE_HEIGHT * it['size'])
        return _Placed(lines, it['size'], oxs, bases)

    def _labels(self, adj):
        out = {}
        for i in range(len(self.atoms)):
            spec = self._label_spec(i, adj)
            if spec is not None:
                out[i] = self._place_label(i, spec)
        return out

    def _ring_side(self, bond, adj):
        """centroid of the smallest ring through bond (None if acyclic)."""
        a, b = bond.a, bond.b
        prev = {a: None}
        frontier = [a]
        found = False
        for _ in range(9):
            nxt = []
            for u in frontier:
                for w, bi in adj[u]:
                    if (u == a and w == b) or (u == b and w == a):
                        continue
                    if self.atoms[w].kind == 'multi' or w in prev:
                        continue
                    prev[w] = u
                    if w == b:
                        found = True
                        break
                    nxt.append(w)
                if found:
                    break
            if found:
                break
            frontier = nxt
        if not found:
            return None
        ring, u = [], b
        while u is not None:
            ring.append(u)
            u = prev[u]
        return np.mean([self.atoms[k].p for k in ring], axis=0)

    def _double_side(self, bond, adj, labels):
        """+1 / -1: second line on the n = (-u_y, u_x) side; 0: centred."""
        A, B = self.atoms[bond.a], self.atoms[bond.b]
        u = _unit(B.p - A.p)
        n = np.array([-u[1], u[0]])
        if bond.pos == 'center':
            return 0
        if bond.pos in ('left', 'right'):
            return -1 if bond.pos == 'left' else 1
        c = self._ring_side(bond, adj)
        if c is not None:
            return 1 if np.dot(c - A.p, n) > 0 else -1
        nb_a = [j for j, _ in adj[bond.a] if j != bond.b and self.atoms[j].kind != 'multi']
        nb_b = [j for j, _ in adj[bond.b] if j != bond.a and self.atoms[j].kind != 'multi']
        if (not nb_a and bond.a in labels) or (not nb_b and bond.b in labels):
            return 0
        if not nb_a and not nb_b:
            return 0
        sides = [np.sign(np.dot(self.atoms[j].p - A.p, n)) for j in nb_a] + \
                [np.sign(np.dot(self.atoms[j].p - B.p, n)) for j in nb_b]
        plus, minus = sides.count(1.0), sides.count(-1.0)
        if plus != minus:
            return 1 if plus > minus else -1
        return 1 if n[1] >= 0 else -1      # tie: put it below the bond

    # ------------------------------------------------------------ geometry for PNG
    def _build(self):
        """everything as drawing primitives: ('line', pts, lw, cap) | ('poly', pts) | ('glyphs', placed)"""
        st = self.st
        lw = st['LineWidth']
        d = st['BondSpacing'] / 100.0 * st['BondLength']
        margin = st['MarginWidth']
        adj = self._adj()
        labels = self._labels(adj)
        ops = []
        cur = ['black']

        def clip(p, q, ia, ib):
            """clip segment p->q (p belongs to atom ia, q to ib) at labels; None if nothing left."""
            p, q = _v(p), _v(q)
            la, lb = labels.get(ia), labels.get(ib)
            if la is None and lb is None:
                return p, q
            if la is not None and lb is not None:
                m = (p + q) / 2
                p2 = _clip_toward(m, p, la, margin)
                q2 = _clip_toward(m, q, lb, margin)
                if p2 is not None and q2 is not None:
                    return p2, q2
                # a label covers the bond midpoint: clip from the far ends instead
                p2 = _clip_toward(q, p, la, margin)
                q2 = _clip_toward(p, q, lb, margin)
                if p2 is None or q2 is None or float(np.dot(q2 - p2, q - p)) <= 0:
                    return None
                return p2, q2
            if la is not None:
                p2 = _clip_toward(q, p, la, margin)
                return None if p2 is None else (p2, q)
            q2 = _clip_toward(p, q, lb, margin)
            return None if q2 is None else (p, q2)

        def nm(k):
            at = self.atoms[k]
            return at.label if at.label is not None else _symbol(at.elem)

        def line(p, q, ia, ib, width=lw, dashed=False, cap='round'):
            c = clip(p, q, ia, ib)
            vis = 0.0 if c is None else float(np.hypot(*(c[1] - c[0])))
            if vis < 0.3:
                warnings.warn('bond %s-%s at (%.1f, %.1f)-(%.1f, %.1f) is hidden by its labels and is '
                              'not drawn in the PNG (it is still in the CDXML); move the atoms apart '
                              'or change the label alignment' % (nm(ia), nm(ib), p[0], p[1], q[0], q[1]),
                              stacklevel=2)
                return
            if vis < 4.0 and (ia in labels or ib in labels):
                warnings.warn('bond %s-%s at (%.1f, %.1f)-(%.1f, %.1f) shows only %.1f pt between its labels; '
                              'lengthen it (e.g. L.ML for metal bonds) or move the labels'
                              % (nm(ia), nm(ib), p[0], p[1], q[0], q[1], vis), stacklevel=2)
            if dashed:
                on, off = DASH_BOND
                if vis < 2 * on + off:          # keep at least two dashes, or it reads as a solid bond
                    on = off = vis / 3.0
                for dpts in _dash([c[0], c[1]], on, off):
                    ops.append(('line', dpts, width, 'butt', cur[0]))
            else:
                ops.append(('line', [c[0], c[1]], width, cap, cur[0]))

        for bond in self.bonds:
            cur[0] = bond.color or 'black'
            A, B = self.atoms[bond.a], self.atoms[bond.b]
            pa, pb = A.p, B.p
            u = _unit(pb - pa)
            n = np.array([-u[1], u[0]])
            L = float(np.hypot(*(pb - pa)))
            if bond.order == 1:
                if bond.style == 'solid':
                    line(pa, pb, bond.a, bond.b)
                elif bond.style == 'dashed':
                    line(pa, pb, bond.a, bond.b, dashed=True)
                elif bond.style == 'bold':
                    line(pa, pb, bond.a, bond.b, width=st['BoldWidth'], cap='butt')
                elif bond.style in ('wedge', 'hash'):
                    c = clip(pa, pb, bond.a, bond.b)
                    if c is None:
                        continue
                    t0 = np.dot(c[0] - pa, u) / L
                    t1 = np.dot(c[1] - pa, u) / L
                    hw = WEDGE_WIDTH / 2
                    if bond.style == 'wedge':
                        ops.append(('poly', [pa + t0 * L * u + n * hw * t0, pa + t1 * L * u + n * hw * t1,
                                             pa + t1 * L * u - n * hw * t1, pa + t0 * L * u - n * hw * t0], cur[0]))
                    else:
                        sp = st['HashSpacing']
                        s = t1 * L
                        while s > max(t0 * L, 0.8):
                            w = hw * s / L
                            q = pa + s * u
                            ops.append(('line', [q - n * w, q + n * w], lw, 'butt', cur[0]))
                            s -= sp
                continue
            if bond.order == 2:
                side = self._double_side(bond, adj, labels)
                if side == 0:
                    for sg in (1, -1):
                        o = n * sg * d / 2
                        ends = []
                        for (ia, ib, pe, sgn) in ((bond.a, bond.b, pa, 1), (bond.b, bond.a, pb, -1)):
                            e = pe + o
                            if ia not in labels:
                                best = None
                                for j, _ in adj[ia]:
                                    if j == ib or self.atoms[j].kind == 'multi':
                                        continue
                                    w = _unit(self.atoms[j].p - pe)
                                    if np.sign(np.dot(w, n)) != sg:
                                        continue
                                    # intersect e + t*u with pe + s*w
                                    M = np.array([u, -w]).T
                                    if abs(np.linalg.det(M)) < 1e-6:
                                        continue
                                    t, s_ = np.linalg.solve(M, pe - e)
                                    if abs(t) < 3 * d and (best is None or abs(t) < abs(best)):
                                        best = t
                                if best is not None:
                                    e = e + best * u
                            ends.append(e)
                        line(ends[0], ends[1], bond.a, bond.b)
                    continue
                line(pa, pb, bond.a, bond.b)
                o = n * side * d
                trims = []
                for (ia, ib, pe, uu) in ((bond.a, bond.b, pa, u), (bond.b, bond.a, pb, -u)):
                    best = None
                    for j, _ in adj[ia]:
                        if j == ib or self.atoms[j].kind == 'multi':
                            continue
                        w = _unit(self.atoms[j].p - pe)
                        if np.sign(np.dot(w, n)) != side:
                            continue
                        phi = math.acos(max(-1, min(1, float(np.dot(w, uu)))))
                        if 0.2 < phi < math.pi - 0.05:
                            tr = d / math.tan(phi / 2)
                            best = tr if best is None else max(best, tr)
                    trims.append(best if best is not None else d / math.tan(math.radians(60)))
                p2 = pa + o + u * trims[0]
                q2 = pb + o - u * trims[1]
                if np.dot(q2 - p2, u) > 0.5:
                    line(p2, q2, bond.a, bond.b, dashed=(bond.style == 'dashed'))
                continue
            if bond.order == 3:
                for k in (0, 1, -1):
                    line(pa + n * k * d, pb + n * k * d, bond.a, bond.b)
                continue

        # charges on unlabeled carbons
        for i, a in enumerate(self.atoms):
            if a.charge and i not in labels and a.kind == 'elem':
                sym = '+' if a.charge > 0 else '−'
                if abs(a.charge) > 1:
                    sym = str(abs(a.charge)) + sym
                pos = self._charge_pos(i, adj)
                it = dict(x=pos[0], y=pos[1] + 0.36 * st['LabelSize'], text=sym,
                          size=st['LabelSize'], align='center')
                ops.append(('glyphs', self._place_text(it), a.color or 'black'))
        for i, pl in labels.items():
            ops.append(('glyphs', pl, self.atoms[i].color or 'black'))

        fills = []
        for it in self.items:
            k = it['kind']
            col = it.get('color') or 'black'

            def tag(L_, c=col):
                return [(o[0], o[1], o[2], o[3], c) if o[0] == 'line' else (o[0], o[1], c) for o in L_]
            if k == 'text':
                ops.append(('glyphs', self._place_text(it), col))
            elif k == 'arrow':
                aops = self._arrow_ops(_v(it['tail']), _v(it['head']), it['headtype'],
                                       it['dashed'], it.get('side', 'left'))
                if it.get('bold'):
                    aops = [(o[0], o[1], self.st['BoldWidth'], 'butt') if o[0] == 'line' else o for o in aops]
                elif it.get('lw'):
                    aops = [(o[0], o[1], it['lw'], o[3]) if o[0] == 'line' else o for o in aops]
                ops.extend(tag(aops))
            elif k == 'eq':
                t, h = _v(it['tail']), _v(it['head'])
                u = _unit(h - t)
                o = _left(u) * it['spacing'] / 2
                ops.extend(tag(self._arrow_ops(t + o, h + o, 'half', False, 'left')))
                ops.extend(tag(self._arrow_ops(h - o, t - o, 'half', False, 'left')))
            elif k == 'arc':
                ops.extend(tag(self._arc_ops(it)))
            elif k == 'rect':
                if it.get('fill'):
                    pts = self._rect_ops(dict(it, dashed=False))[0][1]
                    fills.append(('fill', pts, it['fill']))
                else:
                    ops.extend(tag(self._rect_ops(it)))
            elif k == 'bracket':
                ops.extend(tag(self._bracket_ops(it)))
            elif k == 'oval':
                pts = [np.array([it['cx'] + it['rx'] * math.cos(t), it['cy'] + it['ry'] * math.sin(t)])
                       for t in np.linspace(0, 2 * math.pi, 73)]
                if it.get('fill'):
                    fills.append(('fill', pts, it['fill']))
                if it.get('color') and it['color'] != 'none':
                    lw_ = self.st['LineWidth']
                    if it.get('dashed'):
                        ops.extend(('line', dp, lw_, 'butt', it['color']) for dp in _dash(pts, *DASH_LINE))
                    else:
                        ops.append(('line', pts, lw_, 'round', it['color']))
        ops = fills + [_norm_op(o) for o in ops]
        return ops, labels

    def _charge_pos(self, i, adj):
        v = self._bond_sum(i, adj)
        free = -_unit(v) if np.hypot(*v) > 0.3 else np.array([0.7071, -0.7071])
        pref = np.array([0.7071, -0.7071])
        dirn = _unit(free + 0.6 * pref) if np.hypot(*(free + 0.6 * pref)) > 0.1 else free
        return self.atoms[i].p + dirn * 0.5 * self.st['BondLength']

    def _head_dims(self):
        lw = self.st['LineWidth']
        return (self.st['HeadSize'] / 100 * lw, self.st['ArrowheadCenterSize'] / 100 * lw,
                self.st['ArrowheadWidth'] / 100 * lw)

    def _arrow_ops(self, t, h, headtype, dashed, side='left', u=None, dims=None):
        lw = self.st['LineWidth']
        L, C, W = dims or self._head_dims()
        if u is None:
            u = _unit(h - t)
        nl = _left(u) * (1 if side == 'left' else -1)
        ops = []
        shaft_end = h
        if headtype == 'full':
            back, notch = h - L * u, h - C * u
            ops.append(('poly', [h, back + W * nl, notch, back - W * nl]))
            shaft_end = notch + 0.15 * u
        elif headtype == 'half':
            back, notch = h - L * u, h - C * u
            ops.append(('poly', [h, back + W * nl, notch, h - 0.3 * u]))
            shaft_end = h - 0.25 * u
        pts = [t, shaft_end]
        if dashed:
            for dp in _dash(pts, *DASH_LINE):
                ops.append(('line', dp, lw, 'butt'))
        else:
            ops.append(('line', pts, lw, 'butt'))
        return ops

    def _arc_ops(self, it):
        lw = self.st['LineWidth']
        L, C, W = self._head_dims()
        if it.get('hs'):
            L, C, W = (v / 100 * lw for v in it['hs'])
        (cx, cy), r, a0, a1 = it['c'], it['r'], it['a0'], it['a1']
        sg = 1 if a1 > a0 else -1
        end = a1
        if it['headtype'] != 'none':
            end = a1 - sg * math.degrees(C / r)
        n = max(8, int(abs(end - a0) / 1.5))
        pts = [_arcpt(cx, cy, r, a) for a in np.linspace(a0, end, n)]
        ops = []
        if it['dashed']:
            for dp in _dash(pts, *DASH_LINE):
                ops.append(('line', dp, lw, 'butt'))
        else:
            ops.append(('line', pts, lw, 'butt'))
        if it['headtype'] != 'none':
            tip = _arcpt(cx, cy, r, a1)
            back = _arcpt(cx, cy, r, a1 - sg * math.degrees(L / r))
            u = _unit(tip - back)
            ops.extend([o for o in self._arrow_ops(tip - u * L, tip, it['headtype'], False, 'left', u=u,
                                                   dims=(L, C, W))
                        if o[0] == 'poly'])
        return ops

    def _rect_ops(self, it):
        lw = self.st['LineWidth']
        x, y, w, h = it['x'], it['y'], it['w'], it['h']
        if it['rounded']:
            r = 0.1 * min(w, h)
            pts = []
            for (cx, cy, a0) in ((x + w - r, y + r, 0), (x + r, y + r, 90),
                                 (x + r, y + h - r, 180), (x + w - r, y + h - r, 270)):
                for a in np.linspace(a0, a0 + 90, 10):
                    pts.append(_arcpt(cx, cy, r, a))
            pts.append(pts[0])
        else:
            pts = [_v(p) for p in ((x, y), (x + w, y), (x + w, y + h), (x, y + h), (x, y))]
        if it['dashed']:
            return [('line', dp, lw, 'butt') for dp in _dash(pts, *DASH_LINE)]
        return [('line', pts, lw, 'round')]

    def _bracket_ops(self, it):
        lw = self.st['LineWidth']
        x, y, w, h = it['x'], it['y'], it['w'], it['h']
        ops = []
        for sgn, xe in ((1, x), (-1, x + w)):
            kind = it['bkind']
            if kind == 'square':
                lip = max(2.0, min(5.0, 0.1 * h))
                pts = [(xe + sgn * lip, y), (xe, y), (xe, y + h), (xe + sgn * lip, y + h)]
            elif kind == 'round':
                lip = max(2.0, min(6.0, 0.1 * h))
                R = (h * h / 4 + lip * lip) / (2 * lip)
                cy = y + h / 2
                pts = []
                for t in np.linspace(0, 1, 60):
                    dy = y + h * t - cy
                    pts.append((xe + sgn * R - sgn * math.sqrt(max(R * R - dy * dy, 0)), y + h * t))
            else:  # curly
                k = max(3.0, min(8.0, 0.16 * h))

                def bez(P0, P1, P2, P3, n=24):
                    ts = np.linspace(0, 1, n)[:, None]
                    P0, P1, P2, P3 = map(np.array, (P0, P1, P2, P3))
                    return ((1 - ts) ** 3 * P0 + 3 * (1 - ts) ** 2 * ts * P1
                            + 3 * (1 - ts) * ts ** 2 * P2 + ts ** 3 * P3)
                half = [bez((k, 0), (k / 2, 0), (k / 2, 0), (k / 2, 0.12 * h)),
                        np.array([(k / 2, 0.12 * h), (k / 2, 0.40 * h)]),
                        bez((k / 2, 0.40 * h), (k / 2, 0.48 * h), (k / 4, 0.5 * h), (0, 0.5 * h))]
                top = np.vstack(half)
                bot = top[::-1].copy()
                bot[:, 1] = h - bot[:, 1]
                prof = np.vstack([top, bot])
                pts = [(xe + sgn * px, y + py) for px, py in prof]
            ops.append(('line', [_v(p) for p in pts], lw, 'round'))
        return ops

    def bbox(self, atoms=None):
        """ink bounding box (x0, y0, x1, y1) of the whole scene, or of the atoms given as an
        AtomMap / list of (x, y) points (their labels included). Handy for spacing."""
        ops, labels = self._build()
        if atoms is None:
            return _ops_extent(ops)
        pts = atoms.values() if isinstance(atoms, dict) else atoms
        xs, ys = [], []
        for p in pts:
            i = self._find_atom(p)
            if i is None:
                continue
            xs.append(self.atoms[i].x)
            ys.append(self.atoms[i].y)
            if i in labels:
                b = labels[i].ink
                xs += [b[0], b[2]]
                ys += [b[1], b[3]]
        return (min(xs), min(ys), max(xs), max(ys))

    # ------------------------------------------------------------ PNG
    def to_png(self, path, dpi=600, pad=4.0, transparent=False):
        """render with matplotlib (Agg). Any matplotlib format works (.png, .pdf, .svg)."""
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection, PolyCollection
        from matplotlib.path import Path as MPath
        from matplotlib.patches import PathPatch

        ops, _ = self._build()
        x0, y0, x1, y1 = _ops_extent(ops)
        x0, x1, y0, y1 = x0 - pad, x1 + pad, y0 - pad, y1 + pad
        W, H = x1 - x0, y1 - y0
        fig = plt.figure(figsize=(W / 72.0, H / 72.0), dpi=dpi)
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set_xlim(x0, x1)
        ax.set_ylim(y1, y0)
        ax.axis('off')
        fig.patch.set_facecolor('white')
        for op in ops:
            if op[0] == 'fill':
                ax.add_collection(PolyCollection([np.asarray(op[1])], facecolors=[_crgb(op[2])],
                                                 edgecolors=[_crgb(op[2])], linewidths=0.6,
                                                 antialiased=True))
        groups = {}
        for op in ops:
            if op[0] == 'line':
                groups.setdefault((op[2], op[3], op[4]), []).append(np.asarray(op[1]))
        for (w, cap, col), segs in groups.items():
            lc = LineCollection(segs, linewidths=w, colors=[_crgb(col)], capstyle=cap, joinstyle='round',
                                antialiased=True)
            ax.add_collection(lc)
        pg = {}
        for op in ops:
            if op[0] == 'poly':
                pg.setdefault(op[2], []).append(np.asarray(op[1]))
        for col, polys in pg.items():
            ax.add_collection(PolyCollection(polys, facecolors=[_crgb(col)], edgecolors=[_crgb(col)],
                                             linewidths=0.05, antialiased=True))
        for op in ops:
            if op[0] != 'glyphs':
                continue
            pl = op[1]
            gcol = _crgb(op[2])
            for (glyphs, _w), ox, bl in zip(pl.lines, pl.ox, pl.base):
                for g in glyphs:
                    gp = _fonts().glyph(g['ch'], g['b'], g['i'], g['fs'])
                    if gp is None or len(gp.vertices) == 0:
                        continue
                    v = gp.vertices.copy()
                    v[:, 0] = v[:, 0] + ox + g['x']
                    v[:, 1] = bl + g['dy'] - v[:, 1]
                    ax.add_patch(PathPatch(MPath(v, gp.codes), facecolor=gcol, edgecolor='none',
                                           lw=0, antialiased=True))
        fig.savefig(path, dpi=dpi, facecolor='none' if transparent else 'white',
                    transparent=transparent)
        plt.close(fig)
        return (x0, y0, x1, y1)

    # ------------------------------------------------------------ CDXML
    def to_cdxml(self, path, name=None):
        st = self.st
        adj = self._adj()
        labels = self._labels(adj)
        ids = iter(range(101, 10 ** 7))   # object ids; font ids (3) stay separate
        z = iter(range(1, 10 ** 7))
        fill_z = {id(it): next(z) for it in self.items if it['kind'] in ('rect', 'oval') and it.get('fill')}
        out = []
        f2 = lambda v: ('%.2f' % v).rstrip('0').rstrip('.') if abs(v - round(v)) > 1e-9 else '%d' % round(v)
        pt = lambda p: '%s %s' % (f2(p[0]), f2(p[1]))
        bb = lambda b: '%s %s %s %s' % tuple(f2(v) for v in b)
        p3 = lambda p: '%s %s 0' % (f2(p[0]), f2(p[1]))
        allx, ally = [], []

        def grow(b):
            allx.extend([b[0], b[2]])
            ally.extend([b[1], b[3]])

        # --- fragments = connected components (bonds + multi-attachment members)
        parent = list(range(len(self.atoms)))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        for b in self.bonds:
            parent[find(b.a)] = find(b.b)
        for i, a in enumerate(self.atoms):
            for j in a.attach:
                parent[find(j)] = find(i)
        comps = {}
        for i in range(len(self.atoms)):
            comps.setdefault(find(i), []).append(i)
        node_id = {}
        frag_xml = []
        record = []
        for root in sorted(comps, key=lambda r: min(comps[r])):
            members = comps[root]
            fid = next(ids)
            for i in members:
                node_id[i] = next(ids)
            # bond ids are fixed first so that a dot node can list them (BondOrdering)
            bond_id = {k: next(ids) for k, b in enumerate(self.bonds) if find(b.a) == root}
            lines = []
            fb = [1e9, 1e9, -1e9, -1e9]
            for i in members:
                a = self.atoms[i]
                attrs = [('id', node_id[i]), ('p', pt(a.p)), ('Z', next(z))]
                inner = ''
                if _is_dot(a):
                    # central allene carbon drawn as a dot, written the way ChemDraw itself stores
                    # this convention: a Fragment node holding a real C and one external
                    # connection point per bond (bonds keep their order, centred).
                    nb = [(k, b.b if b.a == i else b.a) for k, b in enumerate(self.bonds) if i in (b.a, b.b)]
                    eid = [next(ids) for _ in nb]
                    cid = next(ids)
                    attrs += [('NodeType', 'Fragment'), ('NeedsClean', 'yes')]
                    il = ['<n id="%d" p="%s" Z="%d"/>' % (cid, pt(a.p), next(z))]
                    for m, (k, j) in enumerate(nb):
                        il.append('<n id="%d" p="%s" Z="%d" NodeType="ExternalConnectionPoint" '
                                  'ExternalConnectionNum="%d"/>' % (eid[m], pt(self.atoms[j].p), next(z), m + 1))
                    for m, (k, j) in enumerate(nb):
                        o = self.bonds[k].order
                        # Z first on purpose: the figure scripts find the scene's own bonds with
                        # the pattern '<b id=', and these inner bonds must not be counted
                        il.append('<b Z="%d" id="%d" B="%d" E="%d"%s%s/>' % (
                            next(z), next(ids), eid[m], cid, '' if o == 1 else ' Order="%s"' % o,
                            ' DoublePosition="Center"' if o == 2 else ''))
                    inner = '<fragment id="%d" ConnectionOrder="%s">%s</fragment>' % (
                        next(ids), ' '.join(str(e) for e in eid), ''.join(il))
                    attrs += [('AS', 'N'), ('BondOrdering', ' '.join(str(bond_id[k]) for k, _ in nb))]
                elif a.kind == 'multi':
                    attrs += [('NodeType', 'MultiAttachment'),
                              ('Attachments', ' '.join(str(node_id[j]) for j in a.attach))]
                elif a.kind == 'nick':
                    plain = ''.join(t for t, _ in parse_markup(a.label))
                    if plain in GENERIC_NICKNAMES:
                        attrs += [('NodeType', 'GenericNickname'), ('NumHydrogens', 0),
                                  ('GenericNickname', plain)]
                    else:
                        attrs += [('NodeType', 'Unspecified')]
                    attrs += [('NeedsClean', 'yes')]
                else:
                    if a.elem != 6:
                        attrs += [('Element', a.elem), ('NumHydrogens', a.hcount)]
                    if a.charge:
                        attrs += [('Charge', a.charge)]
                    if i in labels:
                        attrs += [('NeedsClean', 'yes')]
                if i in labels:
                    cdx_runs = labels[i].cdx
                    if a.label is not None and labels[i].just == 'right':
                        typed = typed_order(cdx_runs)
                        if typed is None:
                            attrs += [('LabelDisplay', 'Right')]   # stored as shown, drawn as stored
                        else:
                            cdx_runs = typed
                    elif labels[i].just == 'center' and not _is_dot(a):
                        # without this ChemDraw re-lays out a centred label between two bonds
                        # (OTf becomes O with Tf stacked above it)
                        attrs += [('LabelDisplay', 'Center')]
                if not _is_dot(a):
                    attrs += [('AS', 'N')]
                s = '<n ' + ' '.join('%s=%s' % (k, _qattr(str(v))) for k, v in attrs)
                fb = [min(fb[0], a.x), min(fb[1], a.y), max(fb[2], a.x), max(fb[3], a.y)]
                if i in labels:
                    pl = labels[i]
                    ox, base, w = pl.ox[0], pl.base[0], pl.width
                    tx = {'left': ox, 'right': ox + w, 'center': ox + w / 2}[pl.just]
                    b = pl.bbox()
                    fb = [min(fb[0], b[0]), min(fb[1], b[1]), max(fb[2], b[2]), max(fb[3], b[3])]
                    tattrs = [('p', pt((tx, base))), ('BoundingBox', bb(b))]
                    J = pl.just.capitalize()
                    tattrs.append(('LabelJustification', J))
                    if J != 'Left':
                        tattrs.append(('Justification', J))
                    tattrs.append(('LabelAlignment', J))
                    sx = ''.join('<s font="3" size="%s" color="%d" face="%d">%s</s>'
                                 % (f2(st['LabelSize']), _cidx(a.color), face, _xesc(txt)) for txt, face in cdx_runs if txt)
                    s += '>' + inner + '<t ' + ' '.join('%s=%s' % (k, _qattr(str(v))) for k, v in tattrs) + '>' + sx + '</t></n>'
                else:
                    s += '/>'
                lines.append(s)
            fbonds = []
            for k, b in enumerate(self.bonds):
                if find(b.a) != root:
                    continue
                ba, be = b.a, b.b
                if self.atoms[be].kind == 'multi' and self.atoms[ba].kind != 'multi' \
                        and b.style not in ('wedge', 'hash'):
                    ba, be = be, ba          # ChemDraw writes eta bonds from the multi-centre node
                attrs = [('id', bond_id[k]), ('Z', next(z)), ('B', node_id[ba]), ('E', node_id[be])]
                if b.order != 1:
                    attrs.append(('Order', b.order))
                if b.color:
                    attrs.append(('color', _cidx(b.color)))
                disp = {'dashed': 'Dash', 'wedge': 'WedgeBegin', 'hash': 'WedgedHashBegin',
                        'bold': 'Bold'}.get(b.style)
                if b.order == 1 and disp:
                    attrs.append(('Display', disp))
                if b.order == 2 and b.style == 'dashed':
                    attrs.append(('Display2', 'Dash'))
                if b.order == 2 and (_is_dot(self.atoms[b.a]) or _is_dot(self.atoms[b.b])):
                    attrs.append(('DoublePosition', 'Center'))
                elif b.order == 2 and b.pos:
                    attrs.append(('DoublePosition', b.pos.capitalize()))
                attrs.append(('BS', 'N'))
                lines.append('<b ' + ' '.join('%s=%s' % (k, _qattr(str(v))) for k, v in attrs) + '/>')
                fbonds.append(b)
            grow(fb)
            frag_xml.append('<fragment id="%d" BoundingBox="%s" Z="%d">\n%s\n</fragment>'
                            % (fid, bb(fb), next(z), '\n'.join(lines)))
            record.append(dict(fid=fid, atoms=members, bonds=fbonds))
        self._frag_record = record

        # --- charge symbols for unlabeled carbons
        sym_xml = []
        for i, a in enumerate(self.atoms):
            if a.charge and a.kind == 'elem' and i not in labels:
                c = self._charge_pos(i, adj)
                stype = 'Plus' if a.charge > 0 else 'Minus'
                sym_xml.append('<graphic id="%d" BoundingBox="%s %s" Z="%d" GraphicType="Symbol" '
                               'SymbolType="%s"><represent attribute="Charge" object="%d"/></graphic>'
                               % (next(ids), pt(c), pt((c[0] - 0.75 * st['LabelSize'], c[1])), next(z),
                                  stype, node_id[i]))

        # --- captions and graphics
        g_xml = []
        L, C, W = (st['HeadSize'], st['ArrowheadCenterSize'], st['ArrowheadWidth'])
        for it in self.items:
            k = it['kind']
            if k == 'text':
                pl = self._place_text(it)
                b = pl.bbox()
                grow(b)
                attrs = [('id', next(ids)), ('p', pt((it['x'], it['y']))), ('BoundingBox', bb(b)),
                         ('Z', next(z))]
                if it['align'] != 'left':
                    J = it['align'].capitalize()
                    attrs += [('CaptionJustification', J), ('Justification', J)]
                attrs.append(('LineHeight', 'auto'))
                runs = parse_markup(it['text'])
                full = ''.join(t for t, _ in runs)
                if '\n' in full:
                    starts, acc = [], 0
                    for ln in full.split('\n')[:-1]:
                        acc += len(ln) + 1
                        starts.append(acc)
                    starts.append(len(full))
                    attrs.append(('LineStarts', ' '.join(map(str, starts))))
                sx = ''.join('<s font="3" size="%s" color="%d"%s>%s</s>'
                             % (f2(it['size']), _cidx(it.get('color')), (' face="%d"' % _face(f)) if _face(f) else '', _xesc(t))
                             for t, f in runs if t)
                g_xml.append('<t ' + ' '.join('%s=%s' % (kk, _qattr(str(v))) for kk, v in attrs)
                             + '>' + sx + '</t>')
            elif k in ('arrow', 'eq'):
                t, h = _v(it['tail']), _v(it['head'])
                pad_ = 3
                b = (min(t[0], h[0]) - pad_, min(t[1], h[1]) - pad_, max(t[0], h[0]) + pad_, max(t[1], h[1]) + pad_)
                grow(b)
                gid, aid = next(ids), next(ids)
                if k == 'eq':
                    atype, heads = 'Equilibrium', [('ArrowheadHead', 'HalfLeft'), ('ArrowheadTail', 'HalfLeft')]
                elif it['headtype'] == 'full':
                    atype, heads = 'FullHead', [('ArrowheadHead', 'Full')]
                elif it['headtype'] == 'half':
                    atype = 'HalfHead'
                    heads = [('ArrowheadHead', 'HalfLeft' if it.get('side', 'left') == 'left' else 'HalfRight')]
                else:
                    atype, heads = 'NoHead', []
                zz = next(z)
                cattr = (' color="%d"' % _cidx(it['color'])) if it.get('color') else ''
                # ChemDraw's Bold line: LineType="Bold" on both objects, arrowhead sizes doubled
                bold = bool(it.get('bold'))
                ltype = ' '.join((['Bold'] if bold else []) + (['Dashed'] if it.get('dashed') else []))
                lwattr = (' LineWidth="%s"' % f2(it['lw'])) if (it.get('lw') and not bold) else ''
                hL, hC, hW = (2 * L, 2 * C, 2 * W) if bold else (L, C, W)
                g_xml.append('<graphic id="%d" SupersededBy="%d" BoundingBox="%s %s" Z="%d"%s%s%s GraphicType="Line" '
                             'ArrowType="%s" HeadSize="%d"/>'
                             % (gid, aid, pt(h), pt(t), zz, cattr, lwattr,
                                (' LineType="%s"' % ltype) if ltype else '', atype, hL))
                attrs = [('id', aid), ('BoundingBox', bb(b)), ('Z', zz)]
                if it.get('color'):
                    attrs.append(('color', _cidx(it['color'])))
                if it.get('lw') and not bold:
                    attrs.append(('LineWidth', f2(it['lw'])))
                if ltype:
                    attrs.append(('LineType', ltype))
                attrs += [('FillType', 'None')] + heads + [('ArrowheadType', 'Solid'), ('HeadSize', hL),
                                                          ('ArrowheadCenterSize', hC), ('ArrowheadWidth', hW)]
                if k == 'eq':
                    sp = it['spacing'] / st['LineWidth'] * 100
                    attrs.append(('ArrowShaftSpacing', int(round(sp))))
                ln = float(np.hypot(*(h - t)))
                attrs += [('Head3D', p3(h)), ('Tail3D', p3(t)), ('Center3D', p3(t)),
                          ('MajorAxisEnd3D', p3(t + (ln, 0))), ('MinorAxisEnd3D', p3(t + (0, ln)))]
                g_xml.append('<arrow ' + ' '.join('%s=%s' % (kk, _qattr(str(v))) for kk, v in attrs) + '/>')
            elif k == 'arc':
                (cx, cy), r, a0, a1 = it['c'], it['r'], it['a0'], it['a1']
                h, t = _arcpt(cx, cy, r, a1), _arcpt(cx, cy, r, a0)
                samp = np.array([_arcpt(cx, cy, r, a) for a in np.linspace(a0, a1, 50)])
                b = (samp[:, 0].min() - 3, samp[:, 1].min() - 3, samp[:, 0].max() + 3, samp[:, 1].max() + 3)
                grow(b)
                gid, aid = next(ids), next(ids)
                sweep = a1 - a0
                zz = next(z)
                atype = {'full': 'FullHead', 'half': 'HalfHead', 'none': 'NoHead'}[it['headtype']]
                cattr = (' color="%d"' % _cidx(it['color'])) if it.get('color') else ''
                aL, aC, aW = it.get('hs') or (L, C, W)
                g_xml.append('<graphic id="%d" SupersededBy="%d" BoundingBox="%s %s" Z="%d"%s GraphicType="Arc" '
                             'ArrowType="%s" HeadSize="%d" AngularSize="%d"/>'
                             % (gid, aid, pt(h), pt((cx, cy)), zz, cattr, atype, aL, 90 if sweep > 0 else -90))
                heads = {'full': [('ArrowheadHead', 'Full')], 'half': [('ArrowheadHead', 'HalfLeft')],
                         'none': []}[it['headtype']]
                attrs = [('id', aid), ('BoundingBox', bb(b)), ('Z', zz)]
                if it.get('dashed'):
                    attrs.append(('LineType', 'Dashed'))
                attrs += [('FillType', 'None')] + heads + [
                    ('ArrowheadType', 'Solid'), ('HeadSize', aL), ('ArrowheadCenterSize', aC),
                    ('ArrowheadWidth', aW), ('AngularSize', f2(sweep))] + (
                    [('color', _cidx(it['color']))] if it.get('color') else []) + [
                    ('Head3D', p3(h)), ('Tail3D', p3(t)), ('Center3D', p3((cx, cy))),
                    ('MajorAxisEnd3D', p3((cx + r, cy))), ('MinorAxisEnd3D', p3((cx, cy + r)))]
                g_xml.append('<arrow ' + ' '.join('%s=%s' % (kk, _qattr(str(v))) for kk, v in attrs) + '/>')
            elif k == 'rect':
                x, y, w, hh = it['x'], it['y'], it['w'], it['h']
                grow((x, y, x + w, y + hh))
                rt = ' '.join(([('RoundEdge')] if it['rounded'] else []) + (['Dashed'] if it['dashed'] else [])
                              + (['Filled'] if it.get('fill') else [])) or 'Plain'
                zr = fill_z.get(id(it)) or next(z)
                cattr = (' color="%d"' % _cidx(it['color'])) if it.get('color') else ''
                g_xml.append('<graphic id="%d" BoundingBox="%s %s" Z="%d"%s GraphicType="Rectangle" '
                             'RectangleType="%s" Center3D="%s" MajorAxisEnd3D="%s" MinorAxisEnd3D="%s"/>'
                             % (next(ids), pt((x + w, y + hh)), pt((x, y)), zr, cattr, rt,
                                p3((x + w / 2, y + hh / 2)), p3((x + w, y + hh / 2)), p3((x + w / 2, y + hh))))
            elif k == 'oval':
                cx, cy, rx, ry = it['cx'], it['cy'], it['rx'], it['ry']
                grow((cx - rx, cy - ry, cx + rx, cy + ry))
                ot = ' '.join((['Filled'] if it.get('fill') else []) + (['Dashed'] if it.get('dashed') else [])) or 'Plain'
                zr = fill_z.get(id(it)) or next(z)
                ccol = it['fill'] if it.get('fill') else it.get('color')
                cattr = (' color="%d"' % _cidx(ccol)) if ccol and ccol != 'none' else ''
                g_xml.append('<graphic id="%d" BoundingBox="%s %s" Z="%d"%s GraphicType="Oval" OvalType="%s" '
                             'Center3D="%s" MajorAxisEnd3D="%s" MinorAxisEnd3D="%s"/>'
                             % (next(ids), pt((cx + rx, cy)), pt((cx, cy)), zr, cattr, ot,
                                p3((cx, cy)), p3((cx + rx, cy)), p3((cx, cy + ry))))
            elif k == 'bracket':
                x, y, w, hh = it['x'], it['y'], it['w'], it['h']
                grow((x, y, x + w, y + hh))
                btype = {'square': 'SquarePair', 'round': 'RoundPair', 'curly': 'CurlyPair'}[it['bkind']]
                cattr = (' color="%d"' % _cidx(it['color'])) if it.get('color') else ''
                g_xml.append('<graphic id="%d" BoundingBox="%s %s" Z="%d"%s GraphicType="Bracket" '
                             'BracketType="%s"/>' % (next(ids), pt((x, y)), pt((x + w, y + hh)), next(z), cattr, btype))

        if not allx:
            allx, ally = [0, 1], [0, 1]
        dbb = (min(allx), min(ally), max(allx), max(ally))
        pw, ph = 540.0, 719.75
        wp = max(1, int(math.ceil((dbb[2] + 36) / pw)))
        hp = max(1, int(math.ceil((dbb[3] + 36) / ph)))
        head = HEADER.replace('</colortable>', _colortable_extra() + '</colortable>').format(name=_xesc(name or 'cdxkit'), bbox=bb(dbb),
                             BondLength=f2(st['BondLength']), LineWidth=f2(st['LineWidth']),
                             BoldWidth=f2(st['BoldWidth']), HashSpacing=f2(st['HashSpacing']),
                             MarginWidth=f2(st['MarginWidth']), BondSpacing=f2(st['BondSpacing']),
                             LabelSize=f2(st['LabelSize']), CaptionSize=f2(st['CaptionSize']),
                             font=_xesc(st['Font']), version=__version__)
        page = ('<page id="%d" BoundingBox="0 0 %s %s" HeaderPosition="36" FooterPosition="36" '
                'PrintTrimMarks="yes" HeightPages="%d" WidthPages="%d">' % (next(ids), f2(pw * wp), f2(ph * hp), hp, wp))
        body = '\n'.join(frag_xml + sym_xml + g_xml)
        with open(path, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write(head + page + '\n' + body + '\n</page></CDXML>\n')
        return path

    # ------------------------------------------------------------ self-check
    def check_cdxml(self, path, verbose=True):
        """Read the CDXML back with RDKit and compare every fragment with the scene:
        node/bond counts, heavy-atom skeleton (elements, charges, bond orders) of the
        organic part, and full SMILES for untouched add_smiles molecules."""
        from rdkit import Chem
        if self._frag_record is None:
            raise RuntimeError('call to_cdxml first')
        from rdkit import RDLogger
        import os as _os
        import sys as _sys
        # RDKit's CDXML reader prints "Unhandled generic nickname: R" etc. for every generic
        # label; these are expected here, so silence the logger and the C-level stderr briefly.
        RDLogger.DisableLog('rdApp.*')
        _sys.stderr.flush()
        _saved = _os.dup(2)
        _null = _os.open(_os.devnull, _os.O_WRONLY)
        _os.dup2(_null, 2)
        try:
            raw = Chem.MolsFromCDXMLFile(path, sanitize=False, removeHs=False)
            try:
                san = Chem.MolsFromCDXMLFile(path)
            except Exception as e:  # pragma: no cover
                san = []
                if verbose:
                    print('sanitized read failed:', e)
        finally:
            _os.dup2(_saved, 2)
            _os.close(_saved)
            _os.close(_null)
            RDLogger.EnableLog('rdApp.*')
        by_raw = {m.GetIntProp('CDX_FRAG_ID'): m for m in raw if m is not None}
        by_san = {m.GetIntProp('CDX_FRAG_ID'): m for m in san if m is not None}
        ok = True
        report = []
        for fr in self._frag_record:
            m = by_raw.get(fr['fid'])
            atoms = fr['atoms']
            special = [k for k, i in enumerate(atoms) if self.atoms[i].kind != 'elem']
            if m is None:
                report.append('fragment %d: NOT READ by RDKit' % fr['fid'])
                ok = False
                continue
            na, nb = m.GetNumAtoms(), m.GetNumBonds()
            good = (na == len(atoms) and nb == len(fr['bonds']))
            exp = _skeleton_from_scene(self, atoms, fr['bonds'], special)
            got = _skeleton_from_mol(m, special)
            good_sk = (exp == got)
            line = ('fragment %d: nodes %d/%d bonds %d/%d, organic skeleton %s'
                    % (fr['fid'], na, len(atoms), nb, len(fr['bonds']), 'OK' if good_sk else 'MISMATCH'))
            if not good_sk:
                line += ' (expected %s, got %s)' % (exp, got)
            # untouched add_smiles molecule?
            grp = {self.atoms[i].group for i in atoms}
            if len(grp) == 1 and None not in grp and not special:
                g = self.groups[grp.pop()]
                if len(g['atoms']) == len(atoms) and len(fr['bonds']) == g['nbonds'] and not g['labels']:
                    ms = by_san.get(fr['fid'])
                    want = Chem.CanonSmiles(g['smiles'])
                    gotsmi = Chem.MolToSmiles(ms) if ms is not None else None
                    if gotsmi == want:
                        line += ', SMILES %s OK' % want
                    else:
                        ns = lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False) if s else s
                        if gotsmi and ns(gotsmi) == ns(want):
                            line += ', SMILES OK except stereo (%s vs %s)' % (gotsmi, want)
                        else:
                            line += ', SMILES MISMATCH %s vs %s' % (gotsmi, want)
                            good_sk = False
            if special:
                line += ', %d label/eta node(s) skipped' % len(special)
            ok = ok and good and good_sk
            report.append(line)
        if verbose:
            print('\n'.join(report))
            print('CDXML self-check:', 'PASS' if ok else 'FAIL')
        return ok, report


def _ops_extent(ops):
    xs, ys = [], []
    for op in ops:
        if op[0] in ('line', 'poly', 'fill'):
            a = np.asarray(op[1])
            xs += [a[:, 0].min(), a[:, 0].max()]
            ys += [a[:, 1].min(), a[:, 1].max()]
        else:
            x0, y0, x1, y1 = op[1].ink
            xs += [x0, x1]
            ys += [y0, y1]
    if not xs:
        raise ValueError('empty scene')
    return (min(xs), min(ys), max(xs), max(ys))


def _skeleton_smiles(rw):
    from rdkit import Chem
    for a in rw.GetAtoms():
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
        a.SetIsotope(0)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        a.SetIsAromatic(False)
    for b in rw.GetBonds():
        b.SetStereo(Chem.BondStereo.STEREONONE)
        b.SetBondDir(Chem.BondDir.NONE)
        b.SetIsAromatic(False)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(m)
    return Chem.MolToSmiles(m, isomericSmiles=False, kekuleSmiles=True)


def _skeleton_from_scene(scene, atoms, bonds, special):
    from rdkit import Chem
    rw = Chem.RWMol()
    idx = {}
    for k, i in enumerate(atoms):
        a = scene.atoms[i]
        at = Chem.Atom(a.elem if a.kind == 'elem' else 0)
        at.SetFormalCharge(a.charge if a.kind == 'elem' else 0)
        idx[i] = rw.AddAtom(at)
    bt = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
    for b in bonds:
        rw.AddBond(idx[b.a], idx[b.b], bt[b.order])
    for k in sorted(special, reverse=True):
        rw.RemoveAtom(k)
    return _skeleton_smiles(rw)


def _skeleton_from_mol(m, special):
    from rdkit import Chem
    rw = Chem.RWMol(m)
    for k in sorted(special, reverse=True):
        rw.RemoveAtom(k)
    return _skeleton_smiles(rw)


HEADER = '''<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >
<CDXML
 CreationProgram="cdxkit {version}"
 Name="{name}"
 BoundingBox="{bbox}"
 WindowPosition="0 0"
 WindowSize="0 0"
 FractionalWidths="yes"
 InterpretChemically="yes"
 ShowAtomQuery="yes"
 ShowAtomStereo="no"
 ShowAtomEnhancedStereo="yes"
 ShowAtomNumber="no"
 ShowResidueID="no"
 ShowBondQuery="yes"
 ShowBondRxn="yes"
 ShowBondStereo="no"
 ShowTerminalCarbonLabels="no"
 ShowNonTerminalCarbonLabels="no"
 HideImplicitHydrogens="no"
 LabelFont="3"
 LabelSize="{LabelSize}"
 LabelFace="96"
 CaptionFont="3"
 CaptionSize="{CaptionSize}"
 HashSpacing="{HashSpacing}"
 MarginWidth="{MarginWidth}"
 LineWidth="{LineWidth}"
 BoldWidth="{BoldWidth}"
 BondLength="{BondLength}"
 BondSpacing="{BondSpacing}"
 ChainAngle="120"
 LabelJustification="Auto"
 CaptionJustification="Left"
 AminoAcidTermini="HOH"
 ShowSequenceTermini="yes"
 ShowSequenceBonds="yes"
 ShowSequenceUnlinkedBranches="no"
 ResidueWrapCount="40"
 ResidueBlockCount="10"
 ResidueZigZag="yes"
 NumberResidueBlocks="no"
 PrintMargins="36 36 36 36"
 color="0"
 bgcolor="1"
><colortable>
<color r="1" g="1" b="1"/>
<color r="0" g="0" b="0"/>
<color r="1" g="0" b="0"/>
<color r="1" g="1" b="0"/>
<color r="0" g="1" b="0"/>
<color r="0" g="1" b="1"/>
<color r="0" g="0" b="1"/>
<color r="1" g="0" b="1"/>
<color r="0.4745" g="0.4745" b="0.4745"/>
<color r="0.6902" g="0" b="0.1647"/>
<color r="0.1098" g="0.1569" b="0.6"/>
<color r="0.851" g="0.902" b="0.949"/>
<color r="0.7059" g="0.7059" b="0.7059"/>
<color r="0.9569" g="0.8549" b="0.8745"/>
<color r="0.8471" g="0.8627" b="0.949"/>
<color r="0.9098" g="0.9098" b="0.9098"/>
</colortable><fonttable>
<font id="3" charset="iso-8859-1" name="{font}"/>
</fonttable>'''
