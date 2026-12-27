"""Figure 3 - Key Event over-representation by individual source (runs B2/B3/B4).

Three panels, one per mapping resource, in the same encoding as Figure 2. Paper-ready
version: no figure title and no baked-in footnote; per-cell overlap counts kept.
"""
import numpy as np, matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle
import _common as C

C.style()
ora = C.load_ora()

PANELS = [('B2', 'WikiPathways'), ('B3', 'GO biological process'), ('B4', 'Reactome')]
VMAX = 2.0   # log2 odds ratio, matching Figure 2

fig, axes = plt.subplots(3, 1, figsize=(6.6, 6.9))

for panel, (run, label) in enumerate(PANELS):
    ax = axes[panel]
    d = ora[ora.run == run]
    kes = [k for k in C.KE_ORDER if k in set(d.ke)]
    M = np.full((len(kes), len(C.CONDS)), np.nan)
    SIG = np.zeros((len(kes), len(C.CONDS)), dtype=bool)
    OV = np.zeros((len(kes), len(C.CONDS)), dtype=int)
    for i, ke in enumerate(kes):
        for j, cnd in enumerate(C.CONDS):
            r = d[(d.ke == ke) & (d.cond == cnd)].iloc[0]
            up, dn = r.fdr, r.fdr_dep
            M[i, j] = np.clip(np.log2(r.odds), -VMAX, VMAX) if r.odds > 0 else -VMAX
            SIG[i, j] = up <= 0.05 or dn <= 0.05
            OV[i, j] = r.overlap

    im = ax.imshow(M, cmap=C.DIVERGING, norm=TwoSlopeNorm(vmin=-VMAX, vcenter=0, vmax=VMAX),
                   aspect='auto')
    for i in range(len(kes)):
        for j in range(len(C.CONDS)):
            ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                   ec='white', lw=1.3, zorder=3))
            if SIG[i, j]:
                ax.add_patch(Rectangle((j - .43, i - .43), .86, .86, fill=False,
                                       ec=C.INK, lw=0.9, zorder=4))
            ax.text(j, i, f'{OV[i, j]}', ha='center', va='center', fontsize=5.8,
                    color='white' if abs(M[i, j]) > 1.35 else C.INK,
                    fontweight='bold' if SIG[i, j] else 'normal', zorder=6)

    ax.set_xticks(range(9))
    ax.set_xticklabels(['24', '48', '72'] * 3 if panel == 2 else [''] * 9)
    ax.set_yticks(range(len(kes)))
    ax.set_yticklabels([C.KE_LABEL[k] for k in kes])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    for xb in (2.5, 5.5):
        ax.axvline(xb, color='white', lw=3.0, zorder=5)
    if panel == 0:
        for comp, x0, x1 in [('Carboplatin', 0, 2), ('Cisplatin', 3, 5),
                             ('Oxaliplatin', 6, 8)]:
            ax.text((x0 + x1) / 2, -0.85, comp, ha='center', fontsize=7.0, color=C.INK)
    if panel == 2:
        ax.set_xlabel('Exposure (h)', fontsize=7.0, labelpad=2)
    ax.set_title(f'{"abc"[panel]}   {label}', fontsize=7.4, loc='left',
                 color=C.INK, pad=24 if panel == 0 else 4)

cb = fig.colorbar(im, ax=axes, fraction=0.022, pad=0.02, ticks=[-2, -1, 0, 1, 2])
cb.set_label('depleted    odds ratio    enriched', fontsize=6.6)
cb.ax.set_yticklabels(['0.25', '0.5', '1', '2', '4'])
cb.outline.set_visible(False)
cb.ax.tick_params(length=2, labelsize=6.2)

C.save(fig, 'fig3_ora_by_source')
