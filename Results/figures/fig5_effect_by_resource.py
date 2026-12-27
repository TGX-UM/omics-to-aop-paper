"""Figure 5 - Effect size per Key Event under each resource selection.

Replaces the old single-Key-Event FDR plot. Two things were wrong with that figure:
it put the FDR on a continuous log axis, which invites reading significance as if it
were an effect size, and it singled out KE 177 without justifying the focus.

Here every tested Key Event gets a panel, the y axis is the odds ratio (the actual
effect size, log scale, with the no-effect line at 1), and significance is binary -
filled marker for FDR <= 0.05 in either tail, hollow otherwise. Each panel shows all
nine conditions under all four resource selections, so the reader can see how much of
a Key Event's apparent effect depends on which resource defines its gene set.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import _common as C

C.style()
ora = C.load_ora()

RUNS = ['B1', 'B2', 'B3', 'B4']
SHORT = ['all 3', 'WP', 'GO', 'RE']
kes = [k for k in C.KE_ORDER if k in C.TESTED]
# jitter the three timepoints inside each resource slot, keep compounds distinguishable
TOFF = {'24h': -0.22, '48h': 0.0, '72h': 0.22}

fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.0), sharey=True)
axes = axes.ravel()

for idx, ke in enumerate(kes):
    ax = axes[idx]
    ax.axhline(1.0, color=C.INK2, lw=0.7, ls=(0, (3, 2)), zorder=2)
    for ri, run in enumerate(RUNS):
        s = ora[(ora.run == run) & (ora.ke == ke)]
        for _, r in s.iterrows():
            comp, t = r.cond.split()
            if r.odds <= 0:                      # no overlap: odds ratio undefined
                continue
            sig = (r.fdr <= 0.05) or (r.fdr_dep <= 0.05)
            ax.plot(ri + TOFF[t], r.odds, marker='o', ms=3.0,
                    mfc=C.CAT3[comp] if sig else 'none',
                    mec=C.CAT3[comp], mew=0.8, ls='none', zorder=3)
    ax.set_title(C.KE_LABEL[ke].replace('  ', '\n'), fontsize=6.4, color=C.INK,
                 pad=3, linespacing=1.25)
    ax.set_xticks(range(len(RUNS)))
    ax.set_xticklabels(SHORT, fontsize=5.8)
    ax.set_xlim(-0.55, len(RUNS) - 0.45)
    ax.grid(axis='y')
    ax.set_axisbelow(True)
    ax.tick_params(axis='x', length=0)

axes[0].set_yscale('log')
axes[0].set_ylim(0.08, 9)
axes[0].set_yticks([0.1, 0.25, 0.5, 1, 2, 4, 8])
axes[0].set_yticklabels(['0.1', '0.25', '0.5', '1', '2', '4', '8'])
for a in (axes[0], axes[4]):
    a.set_ylabel('Odds ratio', fontsize=7.0)

axes[-1].axis('off')            # 8th cell: legend
handles = [Line2D([], [], marker='o', ls='none', ms=3.6, mfc=C.CAT3[c], mec=C.CAT3[c],
                  label=c) for c in ['Carboplatin', 'Cisplatin', 'Oxaliplatin']]
handles += [Line2D([], [], marker='o', ls='none', ms=3.6, mfc=C.INK2, mec=C.INK2,
                   label='FDR ≤ 0.05'),
            Line2D([], [], marker='o', ls='none', ms=3.6, mfc='none', mec=C.INK2,
                   label='not significant')]
axes[-1].legend(handles=handles, frameon=False, fontsize=6.2, loc='center',
                handletextpad=0.5, labelspacing=0.7, borderpad=0.2)
axes[-1].text(0.5, 0.94, 'Three points per resource:\n24, 48 and 72 h',
              transform=axes[-1].transAxes, ha='center', va='top',
              fontsize=5.8, color=C.MUTED, linespacing=1.3)

fig.subplots_adjust(hspace=0.62, wspace=0.18)
C.save(fig, 'fig5_effect_by_resource')
