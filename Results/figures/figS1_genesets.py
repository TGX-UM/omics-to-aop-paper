"""Figure S1 - Measured gene-set size per Key Event under each resource selection.

Paper-ready version: a dot plot on a log axis rather than five labelled bars per
Key Event. The log axis carries the near-two-orders-of-magnitude spread that the
linear bars flattened, and each marker carries its value.
"""
import matplotlib.pyplot as plt
import _common as C

C.style()
ora = C.load_ora()
RUNS = ['B1', 'B2', 'B3', 'B4']
SHORT = ['All three', 'WikiPathways', 'GO BP', 'Reactome']
kes = [k for k in C.KE_ORDER if k in C.TESTED]

fig, ax = plt.subplots(figsize=(6.0, 2.9))
# faint alternating bands, so the four offset markers read as one Key Event row
for i in range(0, len(kes), 2):
    ax.axhspan(i - 0.48, i + 0.48, color='#f4f4f2', lw=0, zorder=0)
for ri, run in enumerate(RUNS):
    s = ora[ora.run == run].drop_duplicates('ke').set_index('ke').kegenes
    xs = [s[k] for k in kes if k in s.index]
    ys = [i + (ri - 1.5) * 0.15 for i, k in enumerate(kes) if k in s.index]
    ax.plot(xs, ys, ls='none', marker=C.MARK5[ri], ms=4.2, color=C.CAT5[ri],
            mec='white', mew=0.5, label=SHORT[ri], zorder=3)
    for x, y in zip(xs, ys):
        ax.text(x * 1.10, y, str(x), fontsize=5.0, color=C.INK2,
                va='center', ha='left', zorder=4)

ax.set_yticks(range(len(kes)))
ax.set_yticklabels([C.KE_LABEL[k] for k in kes])
ax.invert_yaxis()
ax.set_xscale('log')
ax.set_xlim(8, 2600)
ax.set_xticks([10, 30, 100, 300, 1000])
ax.set_xticklabels(['10', '30', '100', '300', '1000'])
ax.set_xlabel('Genes in the Key Event set also measured (of 12 545)', fontsize=7.0)
ax.grid(axis='x')
ax.set_axisbelow(True)
ax.tick_params(axis='y', length=0)
ax.spines['left'].set_visible(False)
ax.legend(frameon=False, fontsize=6.2, ncol=4, loc='lower center',
          bbox_to_anchor=(0.5, 1.00), columnspacing=1.2, handlelength=1.0,
          handletextpad=0.4)

C.save(fig, 'figS1_geneset_sizes')
