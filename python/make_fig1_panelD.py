"""New Fig. 1D, replacing the survival-LLR panel (moved to the SI) and the former Table 1. Canvas 337 x 330 pt (1 pt = 1 px of the 1024 x 768
Keynote composite), Arial bold labels and STIX math to match Fig. 1A-C. Shows the three counts with their status and the sequence of a
scored molly interaction."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Ellipse, FancyBboxPatch, Circle, FancyArrowPatch
from matplotlib.transforms import Affine2D
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})
RED = (0.80, 0.15, 0.10); BLUE = (0.18, 0.45, 0.70); GREY = (0.45, 0.45, 0.45); GREEN = (0.13, 0.55, 0.13)
LBLUE = (0.66, 0.78, 0.88); LGREEN = (0.70, 0.86, 0.74)
W, H = 337.0, 330.0
HC = 300.0
fig = plt.figure(figsize=(W/72, HC/72)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H - HC, H); ax.axis('off')
def fish(x, y, ang=0, s=1.0, color='k', z=5):
    body = Ellipse((0, 0), 2.0, 0.62, color=color, lw=0)
    tail = Polygon([[-0.85, 0], [-1.6, 0.52], [-1.35, 0], [-1.6, -0.52]], closed=True, color=color, lw=0)
    fin = Polygon([[-0.15, 0.25], [0.35, 0.25], [0.0, 0.66]], closed=True, color=color, lw=0)
    for p in (body, tail, fin):
        p.set_transform(Affine2D().scale(s).rotate_deg(ang).translate(x, y) + ax.transData); p.set_zorder(z); ax.add_patch(p)
lab = dict(fontweight='bold', va='center')
ax.text(2, H-22, 'D', fontsize=31.2, fontweight='bold', va='center')
# ---- shoal with rings (left)
ax.add_patch(FancyBboxPatch((3, 160), 104, 132, boxstyle='round,pad=0,rounding_size=13', fc=LBLUE, ec='none', zorder=0))
rng = np.random.default_rng(6); c = np.array([55.0, 226.0]); rM, rK = 35.0, 18.5
pts = []; tries = 0
while len(pts) < 7 and tries < 20000:
    tries += 1; p = np.array([rng.uniform(12, 96), rng.uniform(166, 284)])
    if np.linalg.norm(p - c) > rM + 9 and all(np.linalg.norm(p - q) > 17 for q in pts): pts.append(p)
for p in pts: fish(p[0], p[1], ang=rng.uniform(-20, 20) + (0 if rng.random() < .7 else 180), s=5.8, color='k', z=3)
ax.add_patch(Circle(c, rM, fc='none', ec=GREY, lw=2.0, ls=(0, (4, 3)), zorder=4))
ax.add_patch(Circle(c, rK, fc=LGREEN, ec=GREEN, lw=2.2, zorder=4))
for a_ in np.linspace(0.4, 2*np.pi + 0.4, 5, endpoint=False):
    r = rng.uniform(25, 29); fish(c[0] + r*np.cos(a_), c[1] + r*np.sin(a_), ang=np.degrees(a_) + 90, s=5.8, color='k', z=6)
fish(c[0], c[1], ang=90, s=9.2, color=RED, z=7)
for a_ in np.linspace(0.8, 2*np.pi + 0.8, 4, endpoint=False):
    q = c + 12.0*np.array([np.cos(a_), np.sin(a_)]); fish(q[0], q[1], ang=np.degrees(a_) + 180, s=4.8, color='k', z=7)
# ---- counts list (right): symbol, name, value + status pill; rows evenly spaced
rows = [(284, r'$N$', 'shoal size', r'$\sim10^{5}$', 36, 'estimated', '-', BLUE),
        (234, r'$M$', 'independent detectors', r'$\approx14$', 30, 'inferred', '-', GREY),
        (184, r'$K$', 'neighbors watched', r'$\leq M$', 28, 'not identified', (0, (3, 2)), GREEN)]
for y, sym, name, val, vw, tag, ls, col in rows:
    ax.text(112, y + 6, sym, color=col, fontsize=22.6, ha='left', va='center')
    ax.text(140, y + 9, name, color=col, fontsize=17.4, ha='left', **lab)
    ax.text(140, y - 15, val, color=col, fontsize=15.4, ha='left', va='center')
    px = 140 + vw + 8; pw = 5.7*len(tag) + 14
    ax.add_patch(FancyBboxPatch((px, y - 24), pw, 18, boxstyle='round,pad=0,rounding_size=9', fc=col + (0.12,), ec=col, lw=1.2, ls=ls, zorder=2))
    ax.text(px + pw/2, y - 15, tag, color=col, fontsize=11.4, ha='center', va='center', zorder=3)
# ---- timeline strip (bottom)
y0 = 96
ax.plot([6, 322], [y0, y0], color='k', lw=2.0, zorder=1)
ax.add_patch(FancyArrowPatch((300, y0), (328, y0), arrowstyle='-|>', mutation_scale=13, lw=2.0, color='k', zorder=2))
ax.text(332, y0 - 15, r'$t$', fontsize=22, ha='right', va='center', style='italic')
for x, txt, sub, col in [(52, 'bird\napproaches', None, GREY), (158, 'reaction\ndive', 'detection', RED), (272, 'repeat\nwaves', 'decision', RED)]:
    ax.plot([x], [y0], 'o', color=col, ms=9, zorder=3)
    ax.text(x, y0 + 32, txt, color=col, fontsize=17.4, ha='center', linespacing=1.0, **lab)
    if sub: ax.text(x, y0 - 16, sub, color=col, fontsize=14.6, ha='center', va='center')
# evidence bracket: from the approach to the decision, replacing the full-width banner
by = 50
for x in (52, 272): ax.plot([x, x], [y0 - 32 if x == 272 else y0 - 8, by + 5], color=GREEN, lw=1.2, ls=(0, (2, 2)), zorder=1)
ax.add_patch(FancyArrowPatch((52, by), (272, by), arrowstyle='-|>', mutation_scale=13, lw=2.4, color=GREEN, zorder=2))
ax.text(162, by + 11, 'evidence accumulates', color=GREEN, fontsize=15.4, ha='center', va='center', style='italic')
fig.savefig('fig1_panelD.pdf'); fig.savefig('fig1_panelD.png', dpi=140)
print('ok')
