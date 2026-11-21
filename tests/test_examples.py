"""Build every example, write CDXML + PNG to a temporary folder and require the read-back checks
to pass; plus unit tests of the energy-profile module.   python -m pytest tests
(or without pytest: python tests/test_examples.py)"""
import glob
import importlib.util
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from cdxkit import layout as L  # noqa: E402
from cdxkit.energy import EnergyProfile, fmt_energy, load_energies  # noqa: E402


def _load(path):
    spec = importlib.util.spec_from_file_location(os.path.basename(path)[:-3], path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_examples(tmp_path):
    files = sorted(glob.glob(os.path.join(ROOT, 'examples', '[0-9]*.py')))
    assert files
    for f in files:
        obj = _load(f).build()
        base = str(tmp_path / os.path.basename(f)[:-3])
        if isinstance(obj, EnergyProfile):
            assert obj.save(base, quiet=True), f
            assert not [w for w in obj.warnings if w.startswith('OVERLAP')], obj.warnings
        else:
            assert L.save(obj, base, quiet=True), f
        assert os.path.getsize(base + '.png') > 1000


def test_register_color(tmp_path):
    from cdxkit import Scene, register_color
    register_color('teal_test', '#13786F')
    s = Scene()
    s.add_text(0, 0, 'teal', color='teal_test')
    p = str(tmp_path / 't.cdxml')
    s.to_cdxml(p)
    assert '0.0745' in open(p, encoding='utf-8').read()


def test_fmt_energy(tmp_path):
    m = '−'
    cases = {0.0: '0.0', -0.04: '0.0', 0.05: '0.1', -0.05: m + '0.1', 12.25: '12.3',
             -13.35: m + '13.4', 1.0: '1.0', -45.0: m + '45.0'}
    for v, want in cases.items():
        assert fmt_energy(v) == want, (v, fmt_energy(v))


def test_energy_check_catches_a_changed_value(tmp_path):
    ep = EnergyProfile()
    ep.path([('1', 0.0), ('TS1', 14.8), ('2', -10.3), ('TS2', 3.1), ('3', -21.5)])
    base = str(tmp_path / 'p')
    assert ep.save(base, png=False, quiet=True)
    txt = open(base + '.cdxml', encoding='utf-8').read()
    assert '>14.8<' in txt
    open(base + '.cdxml', 'w', encoding='utf-8').write(txt.replace('>14.8<', '>14.3<'))
    ok, rep = ep.verify(base + '.cdxml')
    assert not ok and any('14.8' in r for r in rep), rep


def test_bonds_mode_and_branching(tmp_path):
    ep = EnergyProfile(bars='bonds')
    ep.path([('1', 0.0), ('TS1', 14.8), ('2', -10.3), ('TS2a', -6.8), ('3a', -14.5)])
    ep.path(['2', ('TS2b', -8.7), ('3b', -14.0)])
    assert ep.save(str(tmp_path / 'b'), png=False, quiet=True)
    sides = {k: p['side'] for k, p in ep.points.items()}
    assert sides['TS2a'] == 'above' and sides['TS2b'] == 'below', sides     # mirrored texts
    assert sides['3b'] == 'above' and sides['3a'] == 'below', sides


def test_shared_label_must_have_one_energy(tmp_path):
    ep = EnergyProfile()
    ep.path([('1', 0.0), ('2', -5.0)])
    ep.path([('2', -6.0), ('3', -9.0)])
    try:
        ep.build()
    except ValueError as e:
        assert 'different labels' in str(e)
    else:
        raise AssertionError('conflicting energies for one label were accepted')


def test_converging_branches_and_benchmark_pair(tmp_path):
    """two routes to one product, a product leaving on the favoured route: the curve must find
    the free side; two methods must get one text layout via common_sides."""
    from cdxkit.energy import common_sides
    tables = [dict(A1=0.0, TS1=18.6, A2=-4.2, TS2a=12.9, TS2b=15.1, A3a=-15.7, A3b=-11.3, P=-32.4),
              dict(A1=0.0, TS1=16.9, A2=-5.0, TS2a=11.4, TS2b=13.0, A3a=-16.8, A3b=-12.9, P=-33.1)]
    eps = []
    for E in tables:
        ep = EnergyProfile(energies=E)
        ep.path([('A1', None, dict(add='HBpin')), 'TS1', 'A2', 'TS2a',
                 ('A3a', None, dict(remove='H<sub>2</sub>')), 'P'])
        ep.path(['A2', 'TS2b', 'A3b', 'P'])
        eps.append(ep)
    common_sides(*eps)
    layouts = []
    for k, ep in enumerate(eps):
        assert ep.save(str(tmp_path / ('m%d' % k)), png=False, quiet=True)
        assert not [w for w in ep.warnings if w.startswith('OVERLAP')], ep.warnings
        layouts.append({lab: p['side'] for lab, p in ep.points.items()})
    assert layouts[0] == layouts[1], layouts


def test_short_dashed_bond_warns(tmp_path):
    import warnings
    from cdxkit import Scene
    s = Scene()
    cu = s.add_atom_label(0, 0, 'Cu')
    h = s.add_atom_label(*L.pol((0, 0), -60), 'H')
    s.add_bond(cu, h, style='dashed')
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        s.to_png(str(tmp_path / 'd.png'), dpi=100)
    assert any('shows only' in str(x.message) for x in w), [str(x.message) for x in w]


def test_chair_and_boat(tmp_path):
    import math
    p = L.chair((0, 0), side=L.ML)
    edges = [(p[(k + 1) % 6][0] - p[k][0], p[(k + 1) % 6][1] - p[k][1]) for k in range(6)]
    assert all(abs(math.hypot(*e) - L.ML) < 1e-9 for e in edges)
    for i in range(3):                                   # three pairs of parallel edges
        a, b = edges[i], edges[i + 3]
        assert abs(a[0] * b[1] - a[1] * b[0]) < 1e-9
    assert p[2][1] < p[1][1] and p[5][1] > p[4][1]       # right tip up, left tip down
    q = L.chair((0, 0), flip=True)
    assert q[2][1] > q[1][1]
    b = L.boat((0, 0), side=L.ML)
    assert len(b) == 6 and abs(math.dist(b[1], b[2]) - L.ML) < 1e-9
    assert b[0][1] < b[5][1] and b[3][1] < b[4][1]       # both tips above the front edge


def test_load_energies(tmp_path):
    p = tmp_path / 'e.csv'
    p.write_text('label,M06/def2-TZVP,"M06/6-311+G(d,p)",#source\n'
                 'A2,0.0,0.0,a.out\nTS1,26.2,n.a.,b.out\nB1,−3.4,-2.9,c.out\n', encoding='utf-8')
    e = load_energies(str(p), column='M06/def2-TZVP')
    assert e == {'A2': 0.0, 'TS1': 26.2, 'B1': -3.4}
    e2 = load_energies(str(p), column='M06/6-311+G(d,p)')
    assert e2['TS1'] is None and e2['B1'] == -2.9


def _skip(msg):
    try:
        import pytest
    except ImportError:
        print('  skipped:', msg)
        return
    pytest.skip(msg)


def _shown(markup):
    from cdxkit.core import _face, parse_markup, typed_order
    r = typed_order([(t, _face(f, label=True)) for t, f in parse_markup(markup)])
    return None if r is None else ''.join(t for t, _ in r)


def _label_sheet():
    """labels left of their bond (stored in typed order or marked LabelDisplay="Right"),
    element labels with H, and centred labels between two bonds."""
    from cdxkit import Scene
    s = Scene()
    labs = ['TBDPSO', '<i>t</i>-BuO<sub>2</sub>S', 'R<sub>2</sub>N', 'H<sub>2</sub>C', 'HO', 'MeO<sub>2</sub>C',
            'BocHN', '(dpms)Pt', 'Ph<sub>3</sub>Si', 'Me<sub>3</sub>N<sup>+</sup>', 'L<sub>n</sub>Pd',
            'PAHN', 'Ar′', 'C<sub>5</sub>H<sub>11</sub>', 'Bpin', '[Fe]']
    for k, lab in enumerate(labs):
        x, y = 40 + (k % 4) * 100, 20 + (k // 4) * 30
        p = s.add_atom_label(x, y, lab)
        s.add_bond(p, (x + 12.47, y - 7.2))
        s.add_bond((x + 12.47, y - 7.2), (x + 24.94, y))
    for k, sm in enumerate(['OCCC', 'NCCC', '[NH3+]CCC']):
        s.add_smiles(sm, 60 + k * 100, 150, flip=True)
    for k, lab in enumerate(['OTf', 'NHTs', 'AcO']):
        x = 60 + k * 100
        p = s.add_atom_label(x, 185, lab, align='center')
        s.add_bond((x - 20, 185), p)
        s.add_bond(p, (x + 20, 185))
    return s


def test_label_typed_order(tmp_path):
    import re
    cases = {'TBDPSO': 'OTBDPS', '<i>t</i>-BuO<sub>2</sub>S': 'SO2t-Bu', 'H<sub>2</sub>C': 'CH2',
             'HO': 'OH', 'R<sub>2</sub>N': 'NR2', 'MeO<sub>2</sub>C': 'CO2Me', '(dpms)Pt': 'Pt(dpms)',
             'BocHN': 'NHBoc', 'Ph<sub>3</sub>Si': 'SiPh3', 'Me<sub>3</sub>N<sup>+</sup>': 'N+Me3',
             '(<i>i</i>-Pr)<sub>2</sub>N': 'N(i-Pr)2', 'Boc': 'Boc', '<i>t</i>-Bu': 't-Bu'}
    for shown, typed in cases.items():
        assert _shown(shown) == typed, (shown, _shown(shown))
    for shown in ['PAHN', 'Ar′', "R'O", 'C<sub>5</sub>H<sub>11</sub>', '<i>n</i>-C<sub>5</sub>H<sub>11</sub>',
                  'Bpin', 'pinB', '[Fe]', 'DMBO']:
        assert _shown(shown) is None, shown
    L.save(_label_sheet(), str(tmp_path / 'labels'), quiet=True)
    x = (tmp_path / 'labels.cdxml').read_text(encoding='utf-8')
    assert '>OTBDPS</s>' in x and 'TBDPSO' not in x
    assert re.search(r'LabelDisplay="Right"[^>]*><t [^>]*><s [^>]*>PAHN</s>', x)
    assert re.search(r'NumHydrogens="1"[^>]*><t [^>]*LabelJustification="Right"[^>]*><s [^>]*>OH</s>', x)
    assert re.search(r'>N</s><s [^>]*face="64">\+</s><s [^>]*>H3</s>', x)          # shown H3N+
    assert len(re.findall(r'LabelDisplay="Center"', x)) == 3


def test_chemdraw_keeps_labels(tmp_path):
    """Opt-in (set CDXKIT_CHEMDRAW=1; Windows with ChemDraw, closed). ChemDraw must draw every label
    the same when it opens the file, after it has saved and reopened it, and as in a reference copy
    where every label left of its bond is stored as shown with LabelDisplay="Right" (drawn literally)."""
    if os.environ.get('CDXKIT_CHEMDRAW') != '1':
        return _skip('set CDXKIT_CHEMDRAW=1 to run the ChemDraw round trip')
    from matplotlib.image import imread
    import numpy as np
    from cdxkit import chemdraw, core
    if os.name != 'nt' or chemdraw.chemdraw_running():
        return _skip('needs Windows with ChemDraw installed and closed')
    new, ref = str(tmp_path / 'new'), str(tmp_path / 'ref')
    L.save(_label_sheet(), new, quiet=True)
    keep = core.typed_order
    core.typed_order = lambda cdx: None
    try:
        L.save(_label_sheet(), ref, quiet=True)
    finally:
        core.typed_order = keep
    pngs = []
    for b in (new, ref):
        chemdraw.export(b + '.cdxml', [b + '_open.png', b + '_saved.cdxml'])
        chemdraw.export(b + '_saved.cdxml', [b + '_reopen.png'])
        pngs += [b + '_open.png', b + '_reopen.png']
    imgs = [imread(p) for p in pngs]
    for p, im in zip(pngs[1:], imgs[1:]):
        assert im.shape == imgs[0].shape and np.array_equal(im, imgs[0]), p


if __name__ == '__main__':
    import pathlib
    import tempfile
    for fn in (test_examples, test_register_color, test_fmt_energy, test_energy_check_catches_a_changed_value,
               test_bonds_mode_and_branching, test_shared_label_must_have_one_energy,
               test_converging_branches_and_benchmark_pair, test_short_dashed_bond_warns,
               test_chair_and_boat, test_load_energies, test_label_typed_order, test_chemdraw_keeps_labels):
        with tempfile.TemporaryDirectory() as d:
            fn(pathlib.Path(d))
        print(fn.__name__, 'ok')
