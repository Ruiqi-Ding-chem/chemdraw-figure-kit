# Style: literature-rows

Background figures for a thesis or review chapter: each row shows one reaction from the
literature, as the original paper reported it. Developed for the introduction chapter of a
PhD thesis (organic and organometallic chemistry) and refined over several rounds of the
author's comments. Also called "Chapter 1 style" / "第 1 章那种风格".

Example: `examples/02_literature_rows.py`, `examples/03_catalytic_cycle.py`.

## Rows

- One reaction per row: real substrate, real conditions, the reported yield (isolated yields
  only; if only an NMR yield exists, say so in the label, e.g. "85% (NMR)"). Keep the text in
  the figure short; the explanation belongs in the caption or the main text.
- Row title in bold at the top left: corresponding author (or "Author and coworkers") and
  year, e.g. **Mukaiyama and Inoue, 1976**. An optional short tag follows in navy italics.
  The same names and years are used in the text that cites the row.
- Reaction left to right; conditions above and below the arrow; yield in bold under the
  product. Light grey rules between rows.
- Each row is centred in the width of the figure (no empty right side). For figures with many
  short rows, the title can go in a left column (`RowFigure(title_position='left')`) to save
  height.
- Group related rows into blocks with panel letters A, B, C …; the main text cites panels,
  e.g. "(Figure 2A)", "(Figure 8, ii)".
- Draw products exactly as the original paper does (orientation and stereochemistry). Do not
  flip a structure to make the row look tidier.
- Within one figure, every compound is drawn the same way (all structures, or the same
  abbreviation everywhere), with the same bond length.

## Colours (at most these, each with one meaning)

| name | hex | meaning |
|---|---|---|
| `red` | #B0002A | the hydrogen that is removed, and the new bond (drawn bold) |
| `navy` | #1C2899 | row tags, step labels in cycles, the electrophile E |
| `fill` | #D9E6F2 | light-blue box behind catalysts, or marking "this work / this dissertation" |
| `grey` | #797979 | side pathways, minor or unproductive routes |
| `rule` | #B4B4B4 | separators between rows |

Everything else is black. Do not add a legend; the caption explains the colours once.

## Organometallic conventions

- Metal–π coordination: dashed line from the midpoint of the π bond to the metal label;
  metal–ligand bonds about 21 pt (a little longer than C–C bonds).
- Metals are written as text (`[Fe]<sup>+</sup>`, `[M]`, `Cp*Ir`), not drawn as spheres or
  3D balls; in overview figures different metals can be told apart by coloured text.
- The highlighted C–H bond points into an open position (not across other bonds).
- Central allene carbon drawn as a dot (•).

## Catalytic cycles

- Arc arrows between the intermediates, clockwise; radius about 55–65 pt.
- Reagents enter and products leave on curved hooks tangent to the cycle
  (`Cycle.hook(theta, 'in'|'out', ...)`), not on straight spurs.
- What enters and leaves:
  - the substrate whose C–H bond is functionalised is drawn as a structure (pass a draw
    function);
  - small reagents and by-products are written as short text (base, BH<sup>+</sup>,
    E<sup>+</sup>, product).
  - If the user wants every species as a structure, do that consistently instead.
- Step names (deprotonation, S<sub>E</sub>2′, exchange …) in navy, inside the cycle, each
  next to its own arc (`Cycle.label`), spread out so they do not crowd.
- Colours inside a cycle:
  - red marks the H that is removed and the bond formed in the bond-forming step (bold), on
    the intermediates where they appear;
  - navy marks step names and the generic electrophile label E / E<sup>+</sup>; specific
    reagents (ArX, an aldehyde …) stay black;
  - the catalyst or resting state can sit on a light-blue tile (`L.fill_box(s, mark)`).
- Intermediates are drawn with the same conventions as each other: same metal label, same
  ligand abbreviations, same bond lengths (`L.ML` for metal–ligand bonds).

## Size

- Draw on a canvas a little wider than the printed width (e.g. 684 pt drawn, inserted at
  6.3 in) so that text prints at about 7–8 pt; never smaller than about 6 pt. Split a figure
  into two rather than shrinking text further.
