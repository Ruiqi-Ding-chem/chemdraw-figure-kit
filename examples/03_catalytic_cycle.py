"""A generic catalytic cycle for pi-acid-assisted propargylic deprotonation, with reagents and
products entering and leaving on hooks tangent to the cycle.

    python examples/03_catalytic_cycle.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from cdxkit import Scene, mid  # noqa: E402
from cdxkit import layout as L  # noqa: E402
from cdxkit.cycle import Cycle  # noqa: E402

BL, ML = L.BL, L.ML
MP, M = '[M]<sup>+</sup>', '[M]'


def alkyne_complex(s, x, y, sub, metal_below=True):
    """R1-CH(X)-C#C-R2 with the metal on the triple bond; X = H (red) or E (navy, bold bond)."""
    c2, c3 = (x - BL / 2, y), (x + BL / 2, y)
    c1 = (x - 1.5 * BL, y)
    r2 = s.add_atom_label(x + 1.5 * BL, y, 'R<sup>2</sup>')
    s.add_bond(c1, c2)
    s.add_bond(c2, c3, order=3)
    s.add_bond(c3, r2)
    r1 = s.add_atom_label(*L.pol(c1, 240 if metal_below else 120), 'R<sup>1</sup>')
    s.add_bond(c1, r1)
    if sub == 'H':
        L.add_h(s, c1, 120 if metal_below else 240, color='red')
    else:
        e = s.add_atom_label(*L.pol(c1, 120 if metal_below else 240), 'E')
        s.add_bond(c1, e, color='red', style='bold')
        s.paint(e, 'navy')
    m = mid(c2, c3)
    fe = s.add_atom_label(m[0], m[1] + (ML if metal_below else -ML), MP)
    s.add_bond(fe, m, style='dashed')


def allenyl_metal(s, x, y):
    c1, c2, c3 = (x - BL, y), (x, y), (x + BL, y)
    s.add_bond(c1, c2, order=2, pos='center')
    s.add_bond(c2, c3, order=2, pos='center')
    L.allene_dot(s, c2)
    s.add_bond(c1, s.add_atom_label(*L.pol(c1, 120), 'R<sup>1</sup>'))
    s.add_bond(c3, s.add_atom_label(*L.pol(c3, 60, ML), M))
    s.add_bond(c3, s.add_atom_label(*L.pol(c3, -60), 'R<sup>2</sup>'))


def free_alkyne(s, o):
    c1 = o
    c2, c3 = (c1[0] + BL, c1[1]), (c1[0] + 2 * BL, c1[1])
    s.add_bond(c1, c2)
    s.add_bond(c2, c3, order=3)
    s.add_bond(c3, s.add_atom_label(c1[0] + 3 * BL, c1[1], 'R<sup>2</sup>'))
    s.add_bond(c1, s.add_atom_label(*L.pol(c1, 240), 'R<sup>1</sup>'))


def build():
    s = Scene()
    cx, cy, r = 200.0, 140.0, 58.0
    cyc = Cycle(s, cx, cy, r)
    alkyne_complex(s, cx, cy - r - 14, 'H', metal_below=True)
    allenyl_metal(s, cx + r + 34, cy - 2)
    alkyne_complex(s, cx, cy + r + 16, 'E', metal_below=False)
    cyc.arc(62, 16)
    cyc.arc(-16, -62)
    cyc.arc(240, 120)
    cyc.hook(50, 'in', 'base')
    cyc.hook(34, 'out', 'BH<sup>+</sup>')
    cyc.hook(-30, 'in', 'E<sup>+</sup>', color='navy')
    cyc.hook(218, 'out', 'product')
    cyc.hook(148, 'in', free_alkyne)
    # step names inside the cycle, each next to its own arc
    cyc.label(26, 'deprotonation', dist=8, color='navy')
    cyc.label(-30, 'S<sub>E</sub>2&#8242;', dist=10, color='navy')
    cyc.label(178, 'exchange', dist=10, color='navy')
    return s


if __name__ == '__main__':
    L.save(build(), os.path.join(HERE, 'out', '03_catalytic_cycle'))
