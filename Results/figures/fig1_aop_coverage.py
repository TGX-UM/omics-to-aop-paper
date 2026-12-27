"""Figure 1 - AOP 472 and the molecular coverage of its Key Events.

The chain, the per-resource mapping ticks, and the measured gene count per Key
Event as a plain row of numbers (no bar chart - Marvin's call, 2026-07-29; the
numbers are the point and the axis was doing no extra work). What stays out is
the commentary: the 'tested' flag under every box and the molecular-to-organ
arrow, both of which belong in the caption.
"""
import json
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import _common as C

C.style()
R = C.R


def _freeze(kind, ke, key):
    path = f'{R}/reference-freeze/{kind}_{ke.replace("KE:", "KE")}.json'
    return [rec[key] for rec in json.load(open(path))['data']]


MAP = {ke: dict(go=_freeze('go', ke, 'go_term_id'),
                re=_freeze('reactome', ke, 'reactome_id'),
                wp=_freeze('wp', ke, 'pathway_id'))
       for ke in C.KE_ORDER}

ora = C.load_ora()
NGENE = ora[ora.run == 'B1'].drop_duplicates('ke').set_index('ke').kegenes.to_dict()

WRAP = {'KE:373': 'DNA\nadducts', 'KE:1194': 'DNA\ndamage',
        'KE:177': 'Mitochondrial\ndysfunction', 'KE:1115': 'Reactive\noxygen\nspecies',
        'KE:1392': 'Oxidative\nstress', 'KE:149': 'Inflammation',
        'KE:1825': 'Cell\ndeath', 'KE:1097': 'Tubular\nnecrosis',
        'KE:759': 'Kidney\nfailure'}

RES_C = {'wp': '#0072B2', 'go': '#009E73', 're': '#D55E00'}
RES_N = {'wp': 'WikiPathways', 'go': 'GO BP', 're': 'Reactome'}
ROW_Y = {'wp': -0.66, 'go': -0.87, 're': -1.08}
NUM_Y = -1.42

n = len(C.KE_ORDER)
fig, ax = plt.subplots(figsize=(7.1, 2.35))
ax.set_axis_off()
ax.set_xlim(-1.55, n - 0.40)
ax.set_ylim(-1.62, 0.72)

for i, ke in enumerate(C.KE_ORDER):
    mapped = ke in C.TESTED
    ax.add_patch(FancyBboxPatch(
        (i - 0.43, -0.38), 0.86, 0.76,
        boxstyle='round,pad=0.01,rounding_size=0.07',
        fc='#e4eff7' if mapped else '#ffffff',
        ec='#0072B2' if mapped else C.MUTED,
        lw=0.8, ls='-' if mapped else (0, (2.2, 1.6)), zorder=3))
    ax.text(i, 0.22, ke.replace('KE:', 'KE '), ha='center', va='center',
            fontsize=6.2, color=C.INK, zorder=4)
    ax.text(i, -0.12, WRAP[ke], ha='center', va='center', fontsize=5.2,
            color=C.INK2, linespacing=1.25, zorder=4)
    if i < n - 1:
        ax.add_patch(FancyArrowPatch((i + 0.45, 0), (i + 0.55, 0),
                                     arrowstyle='-|>', mutation_scale=5,
                                     lw=0.6, color=C.MUTED, zorder=2))
    # per-resource mapping ticks; count shown when more than one was curated
    for res in ['wp', 'go', 're']:
        nmap = len(MAP[ke][res])
        y = ROW_Y[res]
        if nmap:
            ax.plot([i - 0.10], [y], marker='s', ms=3.6, color=RES_C[res], zorder=4)
            if nmap > 1:
                ax.text(i + 0.04, y, str(nmap), fontsize=5.4, color=C.INK2, va='center')
        else:
            ax.plot([i - 0.10], [y], marker='s', ms=2.8, color='#e4e4e2', zorder=3)
    # measured gene count
    if ke in C.TESTED:
        ax.text(i, NUM_Y, str(NGENE[ke]), ha='center', va='center',
                fontsize=7.2, color='#0072B2', zorder=4)
    else:
        ax.text(i, NUM_Y, '–', ha='center', va='center', fontsize=7.2,
                color=C.MUTED, zorder=4)

ax.text(0, 0.56, 'MIE', ha='center', fontsize=6.0, color=C.MUTED, style='italic')
ax.text(n - 1, 0.56, 'AO', ha='center', fontsize=6.0, color=C.MUTED, style='italic')

for res in ['wp', 'go', 're']:
    ax.text(-0.60, ROW_Y[res], RES_N[res], ha='right', va='center',
            fontsize=6.0, color=RES_C[res])
ax.text(-0.60, NUM_Y, 'Genes measured', ha='right', va='center',
        fontsize=6.1, color=C.INK2)

C.save(fig, 'fig1_aop472_coverage')
