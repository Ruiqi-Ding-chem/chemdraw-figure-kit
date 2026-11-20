# Style: liu-group

Figures for computational-chemistry papers and SI: reaction energy profiles, transition states
and intermediates. The rules summarise the figure, ChemDraw and reaction-energy-profile SOPs of
the Liu group (Peng Liu, University of Pittsburgh), with a few habits added from figures made
for that group. Also called "刘组风格" or "Liu group style".

Energy profiles are drawn with `cdxkit.energy.EnergyProfile`, whose defaults already follow
the rules below; structures are drawn with the usual cdxkit calls.

## Document and size

- ChemDraw "ACS Document 1996" settings, which are `Scene()`'s defaults: Arial 10 pt for every
  atom label and caption, bonds 14.4 pt (0.20 in), lines 0.6 pt, bold 2.0 pt. Use 7–8 pt only
  for (R)/(S) descriptors and distances.
- Metal–ligand bonds 0.28–0.30 in (20.2–21.6 pt): `L.ML` = 21 pt. Other bonds stay 14.4 pt.
- The SOP sets the double-bond spacing to an absolute 0.036 in (2.59 pt). At 14.4 pt bonds
  that equals ChemDraw's 18 %, so cdxkit draws the same thing; set "Absolute" in ChemDraw's
  Document Settings if the figure will be rescaled there.
- Draw at full size with 10 pt text. The finished figure goes into Word at one reduction for
  the whole paper, 60–80 % (66.7 % turns a 10.5 in canvas into 7.0 in, text 6.7 pt).
- Canvas widths before the reduction:
  - one-column figure: 4.0–5.5 in;
  - two-column figure: 9.0–11.5 in (ideal 10.5 in, maximum 11.67 in);
  - JACS TOC graphic: 4.6 × 2.5 in to 5.4 × 2.9 in (ratio 1.86 : 1).
- Nothing may end up smaller than 4.5 pt after the reduction.
- Tell the user to set two options in ChemDraw before editing by hand:
  - turn off "Automatically rectify hydrogens in atom labels" (it miscounts H on metals and
    transition-state centres);
  - turn on Object > Fix Lengths and Fix Angles.

## Structures

- Plain bonds unless a stereocentre is shown. Put wedges outside a ring angle, the solid and
  hashed wedge next to each other.
- **Transition states:**
  - forming and breaking bonds are dashed (`style='dashed'`), and nothing else is dashed;
  - no square brackets or ‡: a TS is identified by its bold number (**TS1**);
  - draw six-membered cyclic TSs (Zimmerman–Traxler and the like) as a **chair or a boat**,
    whichever the computed structure is, never as a flat hexagon and never freehand:
    - chair: `L.chair(center, side=...)` gives the six positions of the usual textbook chair,
      in plain lines with three pairs of parallel edges (`flip=True` gives the other chair,
      `mirror=True` swaps left and right);
    - boat: `L.boat(center, side=...)` follows ChemDraw's boat template. Draw its front edge
      bold and the two edges from the tips to the front as wedges, as the docstring shows.
  - Ring size: with the metal in the ring use `side=L.ML` (21 pt), so the metal's bonds have
    their proper length and the other ring bonds match. For an all-organic ring use
    `side=L.BL`. Bonds outside the ring stay 14.4 pt.
  - Check that every dashed bond still shows at least two dashes between its labels. cdxkit
    warns when a bond shows less than 4 pt.
- **Dative bonds** (L-type ligands, Li–O, Li–solvent, a metal on a π bond): a plain bond in
  dark grey #797979 (`color='grey'`), never dashed, so it cannot be mistaken for a TS bond.
  For a metal on a C=C bond, use `L.eta2(s, metal, a1, a2, style='solid', color='grey')`.
  This is the opposite of literature-rows, where η² is dashed.
- **Colour:** structures stay black. Only the bold compound number takes its pathway's colour.
  A highlight inside a structure (a reacting fragment, a steric clash) is allowed if sparing.
- Radical centres: ChemDraw's default dot is too small. Scale it to 180 % in ChemDraw, or to
  140 % when it sits in a p orbital drawn in the same accent colour. cdxkit does not draw
  radical dots: add them in ChemDraw.
- Never draw a five-valent carbon, and never leave out a formal charge.
- Writing labels and text:
  - subscripts and superscripts written as such (CO<sub>2</sub>Me, R<sup>1</sup>);
  - italics for *t*-Bu, *i*-Pr, *n*-Bu, *o*/*m*/*p*-, (*R*)/(*S*), (*E*)/(*Z*), *cis*/*trans*,
    Δ*G*, Δ*H*;
  - the true minus sign (−, U+2212) in every negative number;
  - compound numbers bold, the digit not subscripted (**TS1**);
  - one abbreviation per group in a paper (Me or CH<sub>3</sub>, not both).
- Perspective drawings and gaps at crossing bonds are not supported: finish them in ChemDraw
  (Object > Bring to Front on the front bond).

## Energy profiles

**Size and spacing**

- How many structures are on the longest pathway decides the format:
  - 2 structures: no profile; use a table, a bar graph or a scheme;
  - 3 structures: think about whether a scheme or table is clearer;
  - 4–5 structures: one column, bars spread over 4.5 in, each bar 0.6 in;
  - 6–10 structures: two columns, bars spread over 10 in, each bar 0.6 in (0.5 in with 10);
  - more than 10 structures: split into two figures.

  `EnergyProfile` picks the format and warns when it is outside these limits.
- Vertical scale: 10 kcal/mol = 1 in (7.2 pt per kcal/mol).
- When a step is very exergonic, use a scale break: two wavy lines across the connector (step
  option `shift=`). The steps after the break keep the scale among themselves. The SOP covers
  the connector with a white rectangle; cdxkit leaves a gap in the connector instead, which
  looks the same.

**Values and numbers**

- Each value is written to one decimal, including 0.0, with a true minus sign.
- The value goes above its bar in regular type, and the compound number below it in bold. A
  bare number or TSn is preferred to "Int 1".
- When two bars of one column are close (isomers, competing TSs), the upper bar takes both its
  texts above it and the lower bar both below it, mirrored. This is automatic.
- Figures of one mechanism (a benchmark set, or main text plus SI) use the same layout: call
  `common_sides(...)` on them.
- Main-text figures show ΔG only. ΔH goes in the SI, as "(ΔH)" under ΔG (`enthalpies=`).

**Lines and pathways**

- Connectors are thin solid lines, never dashed: a dashed path reads as "does not happen".
- Competing pathways are coloured by rank: black (favoured), dark blue #011993, dark red
  #941100. Use at most three in a main-text figure and move the rest to the SI. The colour
  applies to the bars, connectors, values and numbers of that pathway; a branch connector takes
  the colour of the pathway it leads to.
- Isomers or conformers that compete are branches in the same column, not steps in a row. A
  species reached by two routes is one point (same label), drawn once.

**Reagents entering and products leaving**

- These are drawn on the connector where they enter or leave, never as "+ reagent" text on the
  axis:
  - a reagent entering: a curved line without an arrowhead (`add=`);
  - a product leaving: a curved arrow (`remove=`);
  - both at once: one curved arrow from the reagent to the product.

  The curves are ChemDraw arc arrows with ChemDraw's small arrowhead. A curve sits on the free
  side of its connector, where it crosses no other pathway.
- Several species entering at once go in one text: "**B1** & TESOTf".

**Axis, structures and notes**

- At the top left, an upward arrow beside "Δ*G*" and "(kcal/mol)" on two lines. The solvent
  may be a subscript: `axis='Δ<i>G</i><sub>DCE</sub>\n(kcal/mol)'`.
- Transition-state structures go above the profile and intermediates below. Move a structure
  into free space rather than leaving white space. Each structure keeps its bold number in the
  pathway colour.
- No notes on the figure by default: no level-of-theory line, subtitle, zero line or
  "reference" text. Put those in the caption. Some figures do carry the level of theory: add it
  (`ep.note(...)`, one plain line centred on top) only when the user asks for it on that
  figure.
- The caption goes under the figure: "Figure X. Reaction energy profile(s) of the … of **Y**.
  All Gibbs free energies are in kcal/mol with respect to **Z**."

**Where the numbers come from** (the SOP is strict here)

- Every value on the figure must match the energy table to 0.1 kcal/mol.
- Pass the table to `EnergyProfile(energies=load_energies(csv, column=...))`; never retype
  numbers. Regenerate the figure whenever the table changes, and never leave a stale number.
- All energies come from one consistent thermochemistry run: same program, temperature,
  standard state and quasi-harmonic treatment. Every point must be mass-balanced against the
  zero, spectators included.
- Main-text profiles show full-ligand results only. Small-model benchmarks go in the SI.
- For open-shell or multimetallic profiles in reports, add a table of the spin states under
  the profile. Mark each as adiabatic (its own optimization) or vertical (a single point at
  the ground-state geometry).

**When a figure already exists**

- If the user has a hand-finished ChemDraw profile and new numbers, do not redraw it: change
  the bars and values in that file and keep its structures and drawing parameters.
- If a number cannot be updated, mark it for the user rather than leaving it silently.
