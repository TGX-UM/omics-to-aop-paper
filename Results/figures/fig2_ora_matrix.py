"""Figure 2 - Key Event over-representation across the nine conditions (run B1).

Paper-ready version: no figure title and no footnote paragraph baked into the canvas
(both belong in the caption). The per-cell values are kept - overlap count and odds
ratio - since those are data, not decoration.
"""
import numpy as np, matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle
import _common as C

C.style()
ora = C.load_ora()
d = ora[ora.run == 'B1']
kes = [k for k in C.KE_ORDER if k in set(d.ke)]

# colour is the effect size (odds ratio, log2), significance is the binary outline
VMAX = 2.0   # log2 odds ratio: the ramp saturates at a fourfold effect either way
M = np.full((len(kes), len(C.CONDS)), np.nan)
SIG = np.zeros((len(kes), len(C.CONDS)), dtype=bool)
LAB = np.empty((len(kes), len(C.CONDS)), dtype=object)
for i, ke in enumerate(kes):
    for j, cnd in enumerate(C.CONDS):
        r = d[(d.ke == ke) & (d.cond == cnd)].iloc[0]
        up, dn = r.fdr, r.fdr_dep
        # odds ratio 0 (no overlap at all) is clamped to the bottom of the ramp
        M[i, j] = np.clip(np.log2(r.odds), -VMAX, VMAX) if r.odds > 0 else -VMAX
        SIG[i, j] = up <= 0.05 or dn <= 0.05
        LAB[i, j] = (r.overlap, r.odds)

fig, ax = plt.subplots(figsize=(6.6, 2.8))
im = ax.imshow(M, cmap=C.DIVERGING, norm=TwoSlopeNorm(vmin=-VMAX, vcenter=0, vmax=VMAX),
               aspect='auto')
for i in range(len(kes)):
    for j in range(len(C.CONDS)):
        ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, fill=False,
                               ec='white', lw=1.3, zorder=3))
        if SIG[i, j]:
            ax.add_patch(Rectangle((j - .43, i - .43), .86, .86, fill=False,
                                   ec=C.INK, lw=0.9, zorder=4))
        ov, odds = LAB[i, j]
        col = 'white' if abs(M[i, j]) > 1.35 else C.INK
        ax.text(j, i - 0.11, f'{ov}', ha='center', va='center', fontsize=6.0,
                color=col, fontweight='bold' if SIG[i, j] else 'normal', zorder=6)
        ax.text(j, i + 0.24, f'{odds:.2f}', ha='center', va='center', fontsize=5.0,
                color=col, zorder=6)

ax.set_xticks(range(9))
ax.set_xticklabels(['24', '48', '72'] * 3)
ax.set_xlabel('Exposure (h)', fontsize=7.0, labelpad=2)
ax.set_yticks(range(len(kes)))
ax.set_yticklabels([C.KE_LABEL[k] for k in kes])
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)

for xb in (2.5, 5.5):
    ax.axvline(xb, color='white', lw=3.0, zorder=5)

for comp, x0, x1 in [('Carboplatin', 0, 2), ('Cisplatin', 3, 5), ('Oxaliplatin', 6, 8)]:
    ax.text((x0 + x1) / 2, -0.82, comp, ha='center', fontsize=7.0, color=C.INK)

cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, ticks=[-2, -1, 0, 1, 2])
cb.set_label('depleted    odds ratio    enriched', fontsize=6.6)
cb.ax.set_yticklabels(['0.25', '0.5', '1', '2', '4'])
cb.outline.set_visible(False)
cb.ax.tick_params(length=2, labelsize=6.2)

C.save(fig, 'fig2_ora_matrix')
