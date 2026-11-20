# Style: acs-plain

ChemDraw's "ACS Document 1996" style sheet and nothing else. This is what `Scene()` gives you
without any options.

- Arial 10 pt for atom labels and captions; bond length 14.4 pt; line width 0.6 pt; bold
  width 2 pt; hash spacing 2.5 pt; margin 1.6 pt; double-bond spacing 18 % of bond length.
- Black only. No coloured highlights, no filled boxes, no row titles unless asked for.
- Conditions above and below the arrow, centred; compound numbers bold under the structures.
- Size: draw at the size it will be printed (a page column is about 468 pt = 6.5 in wide), so
  that text and bonds come out at their ACS sizes when inserted at 100 %.
- Rows (if any): `RowFigure(rule_color=None)`, no tags, black titles.
