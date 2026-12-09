# Style: comp-chem

Figures for computational-chemistry papers and SI: reaction energy profiles, transition states
and intermediates. Also called "computational style" or "计算化学风格".

Energy profiles are drawn with `cdxkit.energy.EnergyProfile`, whose defaults already follow
the rules below; structures are drawn with the usual cdxkit calls. A group or journal with its
own house rules can copy this file under a new name (for example `styles/my-group.md`) and
edit it; the skill offers every style file it finds in `styles/`.

## Document and size

- ChemDraw "ACS Document 1996" settings, which are `Scene()`'s defaults: Arial 10 pt for atom
  labels and captions, bonds 14.4 pt, lines 0.6 pt, bold 2.0 pt. Use 7–8 pt only for (R)/(S)
  descriptors and distances.
- Metal–ligand bonds a little longer than organic bonds, so the metal and its labels have
  room: `L.ML` = 21 pt. Other bonds stay 14.4 pt.
- Draw at full size with 10 pt text and reduce the finished figure once, as a whole, when it
  goes into the manuscript. Check that no text ends up smaller than about 5 pt.

## Structures

- Plain bonds unless a stereocentre is shown. Put wedges outside a ring angle.
- **Transition states:**
  - forming and breaking bonds are dashed (`style='dashed'`), and nothing else is dashed;
    a C=X bond that is becoming single (or the reverse) is one solid and one dashed line
    (`order=2, style='dashed'`);
  - label each TS with its bold number (**TS1**);
  - draw six-membered cyclic TSs (Zimmerman–Traxler and the like) as a **chair or a boat**,
    whichever the computed structure is, not as a flat hexagon:
    - chair: `L.chair(center, side=...)` gives the six positions of the usual textbook chair
      (`flip=True` gives the other chair, `mirror=True` swaps left and right);
    - boat: `L.boat(center, side=...)` follows ChemDraw's boat template. Draw its front edge
      bold and the two edges from the tips to the front as wedges, as the docstring shows.
  - With labelled atoms in a small ring, use a longer side (`side=L.ML` or more) so every
    dashed bond still shows at least two dashes between its labels. cdxkit warns when a bond
    shows less than 4 pt.
  - `examples/05_transition_states.py` shows both kinds.
- **Dative bonds** (L-type ligands, Li–O, a metal on a π bond): a plain bond in grey
  (`color='grey'`), never dashed, so it cannot be mistaken for a TS bond. For a metal on a
  C=C bond, use `L.eta2(s, metal, a1, a2, style='solid', color='grey')`.
- **Colour:** structures stay black. Only the bold compound number takes its pathway's colour.
- cdxkit does not draw radical dots, perspective gaps at crossing bonds or orbital lobes: add
  them in ChemDraw.
- Never draw a five-valent carbon, and never leave out a formal charge.
- Labels and text: subscripts and superscripts written as such (CO<sub>2</sub>Me,
  R<sup>1</sup>); italics for *t*-Bu, *i*-Pr, (*R*)/(*S*), (*E*)/(*Z*), Δ*G*; the true minus
  sign (−, U+2212); compound numbers bold, the digit not subscripted.
- Tell the user to turn off "Automatically rectify hydrogens in atom labels" in ChemDraw
  before editing by hand: it miscounts H on metals and transition-state centres.

## Energy profiles

**Size and spacing**

- `EnergyProfile` sets the width from the number of structures on the longest pathway (one
  column up to 5, two columns for 6–10) and warns above 10: split such a profile into two
  figures. With only 2–3 structures a table or scheme is often clearer.
- The vertical scale is fixed (7.2 pt per kcal/mol by default), so profiles of one paper can be
  compared by eye.
- A very exergonic step can take a scale break: two wavy lines across the connector (step
  option `shift=`).

**Values and numbers**

- Each value to one decimal, including 0.0, with a true minus sign; the value above its bar
  and the bold compound number below it.
- When two bars of one column are close, the upper bar takes both its texts above it and the
  lower bar both below it. This is automatic.
- Figures of one mechanism (a benchmark set, or main text plus SI) use the same layout: call
  `common_sides(...)` on them.
- ΔH, if shown, goes as "(ΔH)" under ΔG (`enthalpies=`).

**Lines and pathways**

- Connectors are thin solid lines; a dashed path reads as "does not happen".
- Competing pathways get one colour each (default order: black, dark blue, dark red). The
  colour applies to the bars, connectors, values and numbers of that pathway.
- Isomers or conformers that compete are branches in the same column. A species reached by two
  routes is one point (same label), drawn once.

**Reagents entering and products leaving**

- Drawn on the connector where they enter or leave: a reagent entering is a curved line
  (`add=`), a product leaving a curved arrow (`remove=`), both at once one curved arrow from
  the reagent to the product.

**Axis and structures**

- An upward arrow beside "Δ*G*" and "(kcal/mol)" at the top left. The solvent may be a
  subscript: `axis='Δ<i>G</i><sub>DCE</sub>\n(kcal/mol)'`.
- Transition-state structures above the profile, intermediates below.
- No level-of-theory line on the figure unless the user asks (`ep.note(...)`); it usually
  belongs in the caption.

**Where the numbers come from**

- Every value on the figure must match the energy table to 0.1 kcal/mol. Pass the table to
  `EnergyProfile(energies=load_energies(csv, column=...))`; never retype numbers, and
  regenerate the figure whenever the table changes.
- If the user has a hand-finished ChemDraw profile and new numbers, do not redraw it: change
  the bars and values in that file. If a number cannot be updated, mark it for the user.
