"""One literature reaction per row, in the 'literature-rows' style (styles/literature-rows.md):
bold "Author, year" title, conditions on the arrow, the removed H in red, light grey rules.
(Yields are left out of this demo; in a real figure they go in bold under each product.)

    python examples/02_literature_rows.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from cdxkit import layout as L  # noqa: E402

RED, NAVY = 'red', 'navy'


def soft_enolization(s):
    # Mukaiyama and Inoue 1976: dibutylboron triflate + amine -> boron enolate
    m, box = L.place(s, 'CCC(=O)c1ccccc1', 0, 0)
    L.add_h(s, m[1], deg=90, color=RED)
    x = L.arrow_with_conditions(s, box[2] + 12, 0,
                                above=['<i>n</i>-Bu<sub>2</sub>BOTf'],
                                below=['<i>i</i>-Pr<sub>2</sub>NEt'])
    # same orientation as the substrate (phenyl on the right), so the change is easy to see
    # (Z)-enolate (O and CH3 cis). The bond reaches the label from above, so the label starts
    # with the bonded atom and is left-aligned on it: OBBu2
    L.place(s, 'C/C=C(\\*)c1ccccc1', x + 12, 0, labels={3: ('OBBu<sub>2</sub>', 'left')}, flip=True)


def fp_alkene(s):
    # Rosenblum: cationic CpFe(CO)2(alkene) complexes are deprotonated by Et3N
    m, box = L.place(s, 'C=CCC', 0, 0)
    fe = s.add_atom_label(*L.metal_above(m[0], m[1]), 'Fp<sup>+</sup>')
    L.eta2(s, fe, m[0], m[1])
    L.add_h(s, m[2], deg=-90, color=RED)
    x = L.arrow_with_conditions(s, box[2] + 12, 0, above=['Et<sub>3</sub>N'], below=['CH<sub>2</sub>Cl<sub>2</sub>'])
    p, pbox = L.place(s, '*CC=CC', x + 12, 0, labels={0: 'Fp'})
    L.caption_under(s, pbox, 'Fp = CpFe(CO)<sub>2</sub>', dy=18)


def build():
    fig = L.RowFigure(width=468, tag_color=NAVY)
    fig.row('Mukaiyama and Inoue, 1976', soft_enolization, tag='soft enolization')
    fig.row('Rosenblum, 1975', fp_alkene, tag='&#960;-complex deprotonation')
    return fig.build()


if __name__ == '__main__':
    L.save(build(), os.path.join(HERE, 'out', '02_literature_rows'))
