"""cdxkit.cycle - catalytic cycles: arc arrows between species, curved "hook" arrows that bring
reagents in and take products out tangentially to the cycle, and step names next to the arcs.

    from cdxkit import Scene
    from cdxkit.cycle import Cycle
    s = Scene()
    cyc = Cycle(s, cx=150, cy=120, r=55)          # clockwise by default
    cyc.arc(62, 16)                               # arc arrow from 62 deg to 16 deg
    cyc.hook(40, 'in', 'base')                    # reagent joins the cycle at 40 deg
    cyc.hook(25, 'out', 'BH<sup>+</sup>')         # by-product leaves at 25 deg
    cyc.label(39, 'deprotonation')                # step name inside the cycle, next to its arc

Angles are degrees counter-clockwise on paper, 0 = 3 o'clock, 90 = 12 o'clock.

Where things end up (clockwise cycle): a hook leaves the cycle at theta and curls outwards over
`hook_sweep` degrees of a small circle of radius `hook_radius` that touches the cycle there.
The free end of an 'in' hook lies upstream of theta (counter-clockwise side); the free end of an
'out' hook lies downstream (clockwise side). The label or structure is placed beyond the free
end, pushed away from the cycle centre. For a counter-clockwise cycle the sides swap.
Typical sizes with 10 pt text: r = 55-65 pt, hook_radius = 17 pt, hook_sweep = 72 deg.
"""
from __future__ import annotations

import math

from .layout import pol, text_width


def _cos(deg):
    c = math.cos(math.radians(deg))
    return 0.0 if abs(c) < 1e-9 else c


class Cycle:
    def __init__(self, s, cx, cy, r, clockwise=True, hook_radius=17.0, hook_sweep=72.0):
        self.s, self.cx, self.cy, self.r = s, float(cx), float(cy), float(r)
        self.clockwise = clockwise
        self.rs, self.sweep = hook_radius, hook_sweep

    # -------------------------------------------------------------- main arcs
    def point(self, theta, dr=0.0):
        """point on (dr = 0) or dr pt outside the cycle at angle theta."""
        return pol((self.cx, self.cy), theta, self.r + dr)

    def arc(self, start_deg, end_deg, **kw):
        """arc arrow on the cycle from start_deg to end_deg (head at end_deg).
        For a clockwise cycle end_deg < start_deg. kw: head, dashed, color."""
        self.s.add_arc_arrow(self.cx, self.cy, self.r, start_deg, end_deg, **kw)

    # -------------------------------------------------------------- hooks
    def hook(self, theta, kind, label=None, color=None, gap=6.0, head_in='none', side='auto'):
        """curved arrow tangent to the cycle at angle theta.

        kind  'in'  : a reagent joins the cycle (the arc ends on the cycle; no head by default,
                      head_in='full' gives it one)
              'out' : a product leaves the cycle (the arc starts on the cycle; full head)
        label : caption text, or a function draw(scene, (x, y)) that draws a structure with its
                own origin at (x, y); the structure is measured and placed beyond the free end.
        side  : where a label/structure sits relative to the free end:
                'auto'   - right of it on the right half of the cycle, left of it on the left
                           half, centred under/over it near the top and bottom (|cos| < 0.25);
                'left' | 'right' | 'center' to force one.
        gap   : distance (pt) between the free end and the label, along the outward direction.
        """
        cs = pol((self.cx, self.cy), theta, self.r + self.rs)
        ft = theta + 180.0                       # contact point, seen from the small circle
        sw = self.sweep if self.clockwise else -self.sweep
        if kind == 'in':
            a0, a1, free = ft - sw, ft, ft - sw
            head = head_in
        elif kind == 'out':
            a0, a1, free = ft, ft + sw, ft + sw
            head = 'full'
        else:
            raise ValueError("kind must be 'in' or 'out'")
        self.s.add_arc_arrow(cs[0], cs[1], self.rs, a0, a1, color=color, head=head)
        if label is None:
            return
        end = pol(cs, free, self.rs)
        ca, sa = _cos(theta), math.sin(math.radians(theta))
        t = (end[0] + gap * ca, end[1] - gap * sa)
        if side == 'auto':
            side = 'right' if ca > 0.25 else ('left' if ca < -0.25 else 'center')
        if callable(label):
            from .core import Scene
            probe = Scene(**self.s.st)
            label(probe, (0.0, 0.0))
            x0, y0, x1, y1 = probe.bbox()
            if side == 'right':          # structure starts just right of the free end
                dx = t[0] + 2.0 - x0
            elif side == 'left':         # structure ends just left of the free end
                dx = t[0] - 2.0 - x1
            else:
                dx = t[0] - (x0 + x1) / 2
            if side == 'center':         # above the free end near the top, below it near the bottom
                dy = (t[1] - 2.0 - y1) if sa > 0 else (t[1] + 2.0 - y0)
            else:
                dy = t[1] - (y0 + y1) / 2
            label(self.s, (dx, dy))
        else:
            align = {'right': 'left', 'left': 'right'}.get(side, 'center')
            if side == 'center':
                y = t[1] - 4.0 if sa > 0 else t[1] + 10.0
                self.s.add_text(t[0], y, label, align='center', color=color)
            else:
                self.s.add_text(t[0], t[1], label, align=align, valign='center', color=color)

    # -------------------------------------------------------------- step names
    def label(self, theta, text, inside=True, dist=10.0, color=None, align=None, step=11.5):
        """step name next to the arc at angle theta, inside (default) or outside the cycle.
        Multi-line text ('reductive\\nelimination') is centred as a block. Near the top and
        bottom of the cycle, wide text is moved further in so its ends clear the curved arc."""
        lines = text.split('\n')
        ca, sa = _cos(theta), math.sin(math.radians(theta))
        if align is None:
            if inside:
                align = 'right' if ca > 0.25 else ('left' if ca < -0.25 else 'center')
            else:
                align = 'left' if ca > 0.25 else ('right' if ca < -0.25 else 'center')
        d = dist
        if align == 'center':
            half = max(text_width(t) for t in lines) / 2 + 2.0
            if half < self.r:
                d += self.r - math.sqrt(self.r ** 2 - half ** 2)
        d += (len(lines) - 1) * step / 2 * abs(sa)
        p = pol((self.cx, self.cy), theta, self.r - d if inside else self.r + d)
        y0 = p[1] - (len(lines) - 1) * step / 2
        for k, t in enumerate(lines):
            self.s.add_text(p[0], y0 + k * step, t, align=align, valign='center', color=color)
