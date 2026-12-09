"""Two transition states in the comp-chem style: a Zimmerman-Traxler chair for a boron aldol
reaction and a four-membered Cu-H insertion TS with a chelating bisphosphine. Forming and
breaking bonds are dashed (a C=X bond that is becoming single, or the reverse, keeps one solid
line and one dashed line), dative bonds are grey, and the TS numbers are bold with no brackets.
The structures are textbook examples drawn for this demo, not results of a calculation.

    python examples/05_transition_states.py
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from cdxkit import Scene  # noqa: E402
from cdxkit import layout as L  # noqa: E402

BL, ML = L.BL, L.ML


def _unit(dx, dy):
    d = math.hypot(dx, dy)
    return dx / d, dy / d


def zimmerman_traxler(s, cx, cy):
    """(E)-boron enolate + aldehyde through a chair; R and Me equatorial give the anti aldol."""
    p = L.chair((cx, cy), side=30.0)
    # ring order on the chair positions: B5 - O0 - C1 - C2 - C3 - O4 - back to B5
    b, o_ald, c_ald, c_a, c_en, o_en = p[5], p[0], p[1], p[2], p[3], p[4]
    s.add_atom_label(*b, 'B')
    s.add_atom_label(*o_ald, 'O')
    s.add_atom_label(*o_en, 'O')
    s.add_bond(o_ald, b, color='grey')                       # aldehyde O on boron: dative
    s.add_bond(c_ald, o_ald, order=2, style='dashed')  # C=O becoming single
    s.add_bond(c_ald, c_a, style='dashed')                   # C-C forming
    s.add_bond(c_a, c_en, order=2, style='dashed')     # C=C becoming single
    s.add_bond(c_en, o_en, order=2, style='dashed')    # C-O becoming C=O
    s.add_bond(o_en, b)

    # axial bonds are vertical: the tips 5 (down) and 2 (up), alternating round the ring
    up = {5: False, 0: True, 1: False, 2: True, 3: False, 4: True}

    def axial(i, d=BL):
        return (p[i][0], p[i][1] + (-d if up[i] else d))

    def equatorial(i, d=BL):
        ox, oy = _unit(p[i][0] - cx, p[i][1] - cy)
        ex, ey = _unit(ox, oy + (0.45 if up[i] else -0.45))
        return (p[i][0] + d * ex, p[i][1] + d * ey)

    # boron: two butyl groups, one axial and one equatorial
    s.add_bond(b, s.add_atom_label(*axial(5), 'Bu'))
    s.add_bond(b, s.add_atom_label(*equatorial(5), 'Bu', align='right'))
    # aldehyde carbon: R equatorial
    s.add_bond(c_ald, s.add_atom_label(*equatorial(1), 'R'))
    # (its axial H points into the ring in this projection and is left out, as usual)
    # enolate alpha carbon: Me equatorial (E enolate), H axial
    s.add_bond(c_a, equatorial(2))
    s.add_bond(c_a, s.add_atom_label(*axial(2), 'H'))
    # enolate carbon: Et equatorial
    e1 = equatorial(3)
    s.add_bond(c_en, e1)
    s.add_bond(e1, L.pol(e1, -60 if e1[0] > c_en[0] else 240))
    return p


def cuh_insertion(s, x0, y0):
    """1,2-insertion of an alkenyl boronate into L2Cu-H: square Ca-Cb-H-Cu with side L.ML."""
    S = ML
    ca, cb = (x0, y0), (x0 + S, y0)
    cu_xy, h_xy = (x0, y0 + S), (x0 + S, y0 + S)
    cu = s.add_atom_label(*cu_xy, 'Cu')
    h = s.add_atom_label(*h_xy, 'H')
    s.add_bond(ca, cb, order=2, style='dashed', pos='right')  # C=C becoming single
    s.add_bond(cu, ca, style='dashed')                         # Cu-C forming
    s.add_bond(h, cb, style='dashed')                          # C-H forming
    s.add_bond(cu, h, style='dashed')                          # Cu-H breaking
    s.add_bond(ca, s.add_atom_label(*L.pol(ca, 150), 'pinB'), style='hash')
    s.add_bond(ca, s.add_atom_label(*L.pol(ca, 210), 'H'), style='wedge')
    c1 = L.pol(cb, 30)
    s.add_bond(cb, c1, style='wedge')
    c2 = L.pol(c1, -30)
    s.add_bond(c1, c2)
    s.add_bond(c2, s.add_atom_label(*L.pol(c2, 30), 'Ph'))
    s.add_bond(cb, s.add_atom_label(*L.pol(cb, -30), 'H'), style='hash')
    # chelating bisphosphine: grey dative Cu-P bonds, backbone drawn as an arc
    a1, a2 = 205.0, 265.0
    p1_xy, p2_xy = L.pol(cu_xy, a1, S), L.pol(cu_xy, a2, S)
    s.add_bond(cu, s.add_atom_label(*p1_xy, 'P'), color='grey')
    s.add_bond(cu, s.add_atom_label(*p2_xy, 'P'), color='grey')
    mx, my = (p1_xy[0] + p2_xy[0]) / 2, (p1_xy[1] + p2_xy[1]) / 2
    r = math.hypot(p1_xy[0] - p2_xy[0], p1_xy[1] - p2_xy[1]) / 2
    out = (a1 + a2) / 2
    trim = math.degrees(8.5 / r)
    s.add_arc_arrow(mx, my, r, out - 90 + trim, out + 90 - trim, head='none')
    bx = L.pol((mx, my), out, r)
    s.add_text(bx[0] + 4, bx[1] + 14, '(<i>R</i>)-DTBM-SEGPHOS', align='center')


def build():
    s = Scene()
    zimmerman_traxler(s, 60, 60)
    z = s.bbox()
    cuh_insertion(s, z[2] + 85, 45)
    full = s.bbox()
    base = full[3] + 18
    s.add_text((z[0] + z[2]) / 2, base, '<b>TS1</b>', align='center')
    s.add_text((z[2] + full[2]) / 2 + 20, base, '<b>TS2</b>', align='center')
    return s


if __name__ == '__main__':
    L.save(build(), os.path.join(HERE, 'out', '05_transition_states'))
