"""Quickstart: a cationic iron-alkene pi complex is deprotonated to an eta1-allyl complex.

Plain ACS 1996 style, black only.  python examples/01_quickstart.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from cdxkit import Scene  # noqa: E402
from cdxkit import layout as L  # noqa: E402


def build():
    s = Scene()
    # 1-butene with the metal bound to the C=C midpoint (eta-2, dashed line)
    m, box = L.place(s, 'C=CCC', 10, 60)
    fe = s.add_atom_label(*L.metal_above(m[0], m[1]), 'Fp<sup>+</sup>')
    L.eta2(s, fe, m[0], m[1])
    L.add_h(s, m[2], deg=-90)                       # the allylic H that is removed
    x = L.arrow_with_conditions(s, box[2] + 14, 60, above=['Et<sub>3</sub>N'],
                                below=['CH<sub>2</sub>Cl<sub>2</sub>'])
    # eta-1 crotyl complex; '*' carries the Fp label
    p, pbox = L.place(s, '*CC=CC', x + 12, 60, labels={0: 'Fp'})
    L.caption_under(s, (box[0], 0, pbox[2], max(box[3], pbox[3])), 'Fp = CpFe(CO)<sub>2</sub>', dy=26)
    return s


if __name__ == '__main__':
    L.save(build(), os.path.join(HERE, 'out', '01_quickstart'))
