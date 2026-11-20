"""A reaction energy profile in the liu-group style: two competing pathways that branch from a
shared intermediate, a reagent entering and a product leaving on the connectors, a scale break
before the very exergonic last step, and structures drawn the liu-group way (forming/breaking
bonds dashed in the TS, dative bonds grey, metal-ligand bonds longer). The energies and the
chemistry are made up for the example; they are not from a calculation.

    python examples/04_energy_profile.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from cdxkit import layout as L  # noqa: E402
from cdxkit.energy import EnergyProfile  # noqa: E402

BL, ML = L.BL, L.ML

# label -> ΔG in kcal/mol. In real use read them from your table, never retype them:
#     E = load_energies('energies.csv', column='M06/def2-TZVP')
E = {'1': 0.0, 'TS1': 12.4, '2': -9.6, '3': -12.0, 'TS3a': 4.1, 'TS3b': 7.8,
     '4a': -21.3, '4b': -14.6, '5a': -48.5, '5b': -41.0}


def ts1(s):
    """1,2-insertion TS: a four-membered Cu-H-C-C ring, forming and breaking bonds dashed."""
    c2, c1 = (0.0, 0.0), (BL, 0.0)
    cu_xy, h_xy = (-3.3, 20.7), (BL + 3.3, 20.7)          # Cu-C and H-C about 21 pt
    cu = s.add_atom_label(*cu_xy, 'Cu')
    h = s.add_atom_label(*h_xy, 'H')
    s.add_bond(c2, c1, order=2)
    s.add_bond(c1, s.add_atom_label(*L.pol(c1, 60), 'R'))
    s.add_bond(cu, c2, style='dashed')
    s.add_bond(h, c1, style='dashed')
    s.add_bond(cu, h, style='dashed')
    s.add_bond(cu, s.add_atom_label(*L.pol(cu_xy, 210, ML), 'L'), color='grey')   # dative: grey


def alkyl(s):
    """L-Cu-CH2CH2R: the dative L-Cu bond grey, metal-ligand bonds about 21 pt."""
    cu_xy = (0.0, 0.0)
    cu = s.add_atom_label(*cu_xy, 'Cu')
    s.add_bond(cu, s.add_atom_label(*L.pol(cu_xy, 180, ML), 'L'), color='grey')
    c1 = L.pol(cu_xy, -30, ML)
    s.add_bond(cu, c1)
    c2 = L.pol(c1, 30)
    s.add_bond(c1, c2)
    s.add_bond(c2, s.add_atom_label(*L.pol(c2, -30), 'R'))


def build(bars='lines'):
    ep = EnergyProfile(energies=E, bars=bars)
    ep.path(['1', 'TS1', ('2', None, dict(add='R<sub>2</sub>C=O')), '3', 'TS3a',
             ('4a', None, dict(add='R<sub>3</sub>SiH', remove='LCuH')), ('5a', None, dict(shift=25))],
            name='a')
    ep.path(['3', 'TS3b', '4b', ('5b', None, dict(shift=25))], name='b')
    ep.structure('TS1', ts1)
    ep.structure('2', alkyl)
    return ep


if __name__ == '__main__':
    build().save(os.path.join(HERE, 'out', '04_energy_profile'))
