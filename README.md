# chemdraw-figure-kit (cdxkit)

Draw chemistry figures in Python and get **editable ChemDraw files** (CDXML) plus a matching
**600 dpi PNG**: reaction schemes, rows of literature reactions, catalytic cycles,
organometallic π complexes, and reaction energy profiles drawn to scale from DFT energies, in
ChemDraw's ACS Document 1996 style.

The repository is also a **Claude Code skill**. With it installed, an AI assistant can draw
publication figures on request, follow a named house style, and hand back files that open
and stay editable in ChemDraw.

| cdxkit's own PNG | the same CDXML opened and rendered by ChemDraw 23 |
|---|---|
| ![rows](examples/out/02_literature_rows.png) | ![rows in ChemDraw](examples/out/chemdraw/02_literature_rows_chemdraw.png) |
| ![cycle](examples/out/03_catalytic_cycle.png) | ![cycle in ChemDraw](examples/out/chemdraw/03_catalytic_cycle_chemdraw.png) |
| ![energy profile](examples/out/04_energy_profile.png) | ![energy profile in ChemDraw](examples/out/chemdraw/04_energy_profile_chemdraw.png) |
| ![transition states](examples/out/05_transition_states.png) | ![transition states in ChemDraw](examples/out/chemdraw/05_transition_states_chemdraw.png) |

## Why

ChemDraw is the standard for chemistry figures, but drawing by hand is slow to repeat. When a
reviewer asks you to change the colour of every removed hydrogen, re-centre twenty rows, or
redraw a catalytic cycle, every figure has to be edited one at a time. cdxkit keeps each figure
as a short script:

- **Reproducible:** change one line and regenerate every figure in the same style.
- **Still ChemDraw:** the output is a real CDXML document, with ACS 1996 settings, molecules
  as fragments, and arrows as ChemDraw arrow objects, so the final touches can be made in
  ChemDraw.
- **Checked:** each CDXML is read back with RDKit and compared with what was drawn. Problems that
  only show in the picture, such as a bond hidden behind two labels, are reported as warnings.
  For energy profiles, every bar height and every printed value is read back from the file and
  checked against the input energies. On Windows, the file can also be opened by ChemDraw
  itself through COM automation.

## Features

- Molecules from SMILES, laid out by RDKit and scaled to 14.4 pt bonds. You can rotate, mirror
  and add abbreviation labels (`Ar`, `TIPSO`, `[Fe]`). Wedge and hash bonds come from the
  stereochemistry.
- Hand-drawn fragments for organometallics. Metal–π coordination is a dashed line to a bond
  midpoint, written as a ChemDraw multi-centre attachment. Explicit H atoms are placed in the
  open direction, and an allene centre can be shown as a dot.
- Text with sub/superscripts, italics and bold, using ChemDraw's label and caption
  conventions.
- Arrow types: straight, half-headed, equilibrium, dashed, arc, and curved *hook* arrows
  tangent to a catalytic cycle.
- Boxes, filled tiles, brackets, row separators, and named colours, with your own colours
  added to the CDXML colour table.
- Layout helpers:
  - place a molecule by the edge of its ink box;
  - draw an arrow long enough for its conditions;
  - stack rows (`RowFigure`) and centre each one;
  - move or measure any part of a scene.
- Reaction energy profiles (`cdxkit.energy`):
  - layout: one to three pathways drawn to scale (10 kcal/mol = 1 in), branches from shared
    intermediates, mirrored labels for close bars, scale breaks;
  - annotations: curved lines and arrows for reagents entering and products leaving;
  - structures: TS structures above the profile and intermediates below, each moved to a
    free place automatically;
  - checks: the energies are read from a CSV table, written back out of the CDXML and compared,
    and overlaps are reported.
- Three style guides (`styles/`): plain ACS; *literature-rows* for thesis or review
  background figures; and *comp-chem* for computational figures, i.e. energy profiles and TS
  structures.

## Install

```bash
git clone https://github.com/Ruiqi-Ding-chem/chemdraw-figure-kit.git
cd chemdraw-figure-kit
pip install -r requirements.txt        # numpy, matplotlib, rdkit
python examples/02_literature_rows.py  # writes examples/out/02_literature_rows.cdxml + .png
```

## Quick start

```python
from cdxkit import Scene
from cdxkit import layout as L

s = Scene()                                      # ACS 1996: Arial 10 pt, bonds 14.4 pt
m, box = L.place(s, 'C=CCC', 10, 60)             # 1-butene; m = {atom index: (x, y)}
fp = s.add_atom_label(*L.metal_above(m[0], m[1]), 'Fp<sup>+</sup>')
L.eta2(s, fp, m[0], m[1])                        # dashed eta-2 bond to the C=C midpoint
L.add_h(s, m[2], deg=-90, color='red')           # the allylic H that is removed
x = L.arrow_with_conditions(s, box[2] + 14, 60, above=['Et<sub>3</sub>N'])
L.place(s, '*CC=CC', x + 12, 60, labels={0: 'Fp'})
L.save(s, 'out/fp_allyl')                        # out/fp_allyl.cdxml + .png, self-check PASS
```

Units are points (1/72 in) with y pointing down, as in CDXML. Angles are degrees
counter-clockwise on paper. Draw at print size, and the figure comes out at ACS sizes when
inserted at 100 %.

More in `examples/`:

- `01_quickstart.py`: a single scheme;
- `02_literature_rows.py`: one literature reaction per row;
- `03_catalytic_cycle.py`: a catalytic cycle with hook arrows;
- `04_energy_profile.py`: an energy profile with two competing pathways (made-up energies);
- `SKILL.md`: a compact API table.

## Reaction energy profiles

```python
from cdxkit.energy import EnergyProfile, load_energies

E = load_energies('energies.csv', column='M06/def2-TZVP')   # label, one column per method
ep = EnergyProfile(energies=E)
ep.path(['1', 'TS1', ('2', None, dict(add='R<sub>2</sub>C=O')), '3', 'TS3a', '4a'])
ep.path(['3', 'TS3b', '4b'])                    # a branch: starts at the shared point 3
ep.structure('TS1', draw_ts1)                   # your drawing function, placed above TS1
ep.save('out/profile')
```

The layout follows [`styles/comp-chem.md`](styles/comp-chem.md):
- Format: one column (4.5 in) up to 5 structures, two columns (10 in) for 6–10. Bars are
  0.6 in.
- Labels: one-decimal values with a true minus sign above each bar, and bold compound numbers
  below.
- Pathways in black, dark blue and dark red, joined by thin solid connectors.

`save()` reads the CDXML back and reports `energy check PASS` only if every bar sits at the
height of its value and every value text sits next to its bar. It also lists numbers that
belong to no bar and texts or curves that overlap, and prints the table of values as drawn.
Bars can be ChemDraw Bold lines (default) or bold bonds (`bars='bonds'`), so that connectors
follow when a bar is dragged in ChemDraw.

## Catalytic cycles

```python
from cdxkit.cycle import Cycle
cyc = Cycle(s, cx=200, cy=140, r=58)        # clockwise
cyc.arc(62, 16)                             # arc arrow between two intermediates
cyc.hook(54, 'in', 'base')                  # reagent joins the cycle tangentially
cyc.hook(34, 'out', 'BH<sup>+</sup>')       # by-product leaves
cyc.hook(148, 'in', draw_substrate)         # a structure instead of a caption
```

Each hook runs on a small circle that touches the cycle from outside, so it merges with the
cycle's direction instead of meeting it at an angle.

## Open in ChemDraw (optional, Windows)

```bash
python -m cdxkit.chemdraw examples/out/03_catalytic_cycle.cdxml cycle_chemdraw.png cycle.cdx
```

This uses ChemDraw's COM automation to open the CDXML and save it again (`.png`, `.cdx`,
`.emf`). It refuses to run while ChemDraw is already open, so unsaved work cannot be touched,
and it only quits a ChemDraw instance it started itself.

## Use as a Claude Code skill

```powershell
./install_skill.ps1        # Windows: copies the kit to ~/.claude/skills/chemdraw-figures
```
```bash
./install_skill.sh         # macOS / Linux
```

Then ask Claude Code for a figure, e.g. *"redraw this scheme in ChemDraw"*, *"draw the
catalytic cycle in the literature-rows style"* or *"make the energy profile from energies.csv
in the comp-chem style"*. The skill (`SKILL.md`) tells the assistant three things:

- **Choose a style first.** Use a style only when you name it; otherwise ask which one you
  want.
- **Follow rules that hold in every style.** Draw structures as the source does (no flipped
  products), copy numbers exactly and say what kind they are, and keep one drawing convention
  within a figure.
- **Check the result.** Render, look at the PNG, run the CDXML self-check, and hand back both
  files.

## Styles

- [`styles/acs-plain.md`](styles/acs-plain.md): ChemDraw ACS Document 1996, black only.
- [`styles/literature-rows.md`](styles/literature-rows.md): background figures for a thesis or
  review chapter.
  - One literature reaction per row, with a bold "Author, year" title.
  - A small palette where each colour has one meaning: removed H and new bond, labels,
    catalyst box, side paths.
  - Curved in/out arrows on catalytic cycles.
- [`styles/comp-chem.md`](styles/comp-chem.md): computational figures (energy profiles,
  transition states, intermediates).
  - Dashed bonds only for bonds forming or breaking in a TS; dative bonds in grey.
  - Energy profiles drawn to scale, with pathway colours by rank.
  - Copy it under a new name to make your own group's house style.

Add your own by writing a new `styles/<name>.md`.

## Tests

```bash
python tests/test_examples.py      # or: python -m pytest tests
```

The tests do the following:
- build every example, write it, and read it back with RDKit;
- read the energy-profile example back for bar heights and values;
- check energy rounding (half away from zero, never "−0.0") and CSV reading;
- check that one label given two energies is rejected;
- check that a value changed in the file is caught by the read-back;
- check that labels left of their bond are stored in ChemDraw's typed order.

With ChemDraw installed (Windows), `CDXKIT_CHEMDRAW=1 python tests/test_examples.py` also lets
ChemDraw open, save and reopen a sheet of labels, and requires the same picture each time.

## Limitations

- The PNG is cdxkit's own rendering, made to match ChemDraw. Label clipping, double-bond
  offsets and kerning differ slightly from ChemDraw's output (compare the gallery above).
- Labels are written as they should appear (`TIPSO` left of its bond). In the CDXML they are
  stored in ChemDraw's typed order (`OTIPS`), so ChemDraw shows the same label when it opens
  the file and after it saves it. Labels cdxkit cannot split into units the way ChemDraw does
  (`Ar′`, `[Fe]`, `Bpin`, `C5H11`, unknown abbreviations) are stored as shown and marked to be
  drawn as stored; ChemDraw may mark these as uninterpreted.
- Reactions are drawn as graphics, not ChemDraw reaction objects. Molecules do not avoid each
  other automatically; only structures on an energy profile look for a free place.
- Not drawn: radical dots, orbitals, perspective rings with gaps at crossing bonds, insets at a
  different scale. Add them in ChemDraw.
- cdxkit draws new energy profiles. To put new numbers into a hand-finished ChemDraw profile,
  edit that file instead.

## License

MIT, © 2026 Ruiqi Ding. Developed with Claude Code.
