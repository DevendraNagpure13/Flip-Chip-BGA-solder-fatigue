"""Draw the W1 geometry straight from params.json (no Abaqus needed).

    python tools/preview_geometry.py                 # model/params.json, bare die
    python tools/preview_geometry.py --lid           # same with the lid switched on
    python tools/preview_geometry.py my.json

Writes figures/w1_geometry_preview[_lid].png: the full half model on top, and
zooms on the die corner (C4 bumps, underfill fillet) and on the die-shadow
and corner balls underneath. Dashed lines are the Abaqus column partitions.
"""
import os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'model'))
import fc_geometry as fg

args = [a for a in sys.argv[1:] if not a.startswith('--')]
P = fg.load_params(args[0] if args else None)
lid = '--lid' in sys.argv
if lid:
    P['geometry']['lid']['enabled'] = True
G = fg.build(P, 'full')

# one fixed colour per material (categorical order of the default palette)
COL = {'FR4': '#00b894', 'Substrate': '#f2a600', 'SAC305': '#257de0', 'Cu': '#f47230',
       'Si': '#6a4ce2', 'Underfill': '#ee7fac', 'C4_HOMOG': '#84b9f3', 'Cu_lid': '#ec4647',
       'TIM_polymer': '#008a17', 'Adhesive_silicone': '#666666', 'Adhesive_epoxy': '#666666'}
INK, INK2 = '#191919', '#666666'


def draw(ax, xlim=None, ylim=None, cols=False):
    for r in reversed(G['regions']):            # layers first, joints on top
        ax.add_patch(Polygon([(x * 1e3, y * 1e3) for x, y in fg.outline(r)], closed=True,
                             facecolor=COL.get(r['material'], '#cccccc'), edgecolor='white', lw=0.6))
        if cols and r['shape'] == 'rect':
            for c in r['cols'][1:-1]:
                ax.plot([c * 1e3] * 2, [r['y0'] * 1e3, r['y1'] * 1e3], color='white', lw=0.4, ls=(0, (2, 2)))
    if xlim:
        ax.set_xlim(*xlim)
    if ylim:
        ax.set_ylim(*ylim)
    ax.set_aspect('equal')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.set_xlabel('x along the %s cut [mm]' % P['geometry']['cut'].replace('_', ' '), color=INK2, fontsize=8)
    ax.set_ylabel('y [mm]', color=INK2, fontsize=8)


X, Y = G['x'], G['y']
ytop = Y.get('lid_top', Y['die_top'])
fig = plt.figure(figsize=(11, 8.2))
ax0 = fig.add_axes([0.06, 0.60, 0.90, 0.33])
draw(ax0, (0, X['pcb_edge'] * 1e3), (0, ytop * 1e3 + 0.3))
ax0.set_aspect('auto')
ax0.set_title('Flip-chip BGA W1 model: half section (x = 0 is the symmetry plane), %d balls, %d explicit C4 bumps%s'
              % (len(G['balls']), len(G['bumps']), ', lid on' if lid else ', bare die'),
              loc='left', fontsize=10, color=INK)

xd = X['die_edge'] * 1e3
ax1 = fig.add_axes([0.06, 0.07, 0.42, 0.40])
draw(ax1, (xd - 1.0, xd + 1.2), (Y['sub_top'] * 1e3 - 0.25, Y['die_top'] * 1e3 + 0.1), cols=True)
ax1.set_title('Die corner: explicit C4 bumps, underfill, fillet', loc='left', fontsize=9, color=INK)
for b in G['bumps']:
    ax1.annotate(b['name'], (b['xc'] * 1e3, Y['gap_top'] * 1e3), (b['xc'] * 1e3, Y['gap_top'] * 1e3 + 0.12),
                 ha='center', fontsize=7, color=INK, arrowprops=dict(arrowstyle='-', color=INK2, lw=0.5))

bs = [b for b in G['balls'] if b['name'] == G['die_shadow_ball']][0]
ax2 = fig.add_axes([0.54, 0.07, 0.42, 0.40])
draw(ax2, (bs['xc'] * 1e3 - 1.0, bs['xc'] * 1e3 + 2.0), (Y['pcb_top'] * 1e3 - 0.35, Y['sub_top'] * 1e3 + 0.5), cols=True)
ax2.set_title('Die-shadow ball %s (under the die edge, dotted)' % bs['name'], loc='left', fontsize=9, color=INK)
ax2.axvline(xd, color=INK, lw=0.8, ls=':')

names = {'FR4': 'PCB (FR-4)', 'Substrate': 'Substrate', 'SAC305': 'SAC305 solder', 'Cu': 'Cu pads',
         'Si': 'Si die', 'Underfill': 'Underfill', 'C4_HOMOG': 'C4 + underfill (homogenised)',
         'Cu_lid': 'Lid', 'TIM_polymer': 'TIM1', 'Adhesive_silicone': 'Lid adhesive'}
used = []
for r in G['regions']:
    if r['material'] not in used:
        used.append(r['material'])
handles = [plt.Rectangle((0, 0), 1, 1, facecolor=COL.get(m, '#ccc'), edgecolor='none') for m in used]
fig.legend(handles, [names.get(m, m) for m in used], loc='upper center', ncol=len(used), fontsize=8,
           frameon=False, bbox_to_anchor=(0.5, 0.555), labelcolor=INK)
out = os.path.join(ROOT, 'figures', 'w1_geometry_preview%s.png' % ('_lid' if lid else ''))
fig.savefig(out, dpi=200)
print('Wrote ' + out)
