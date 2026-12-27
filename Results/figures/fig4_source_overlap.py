"""Figure 4 - Gene-set overlap between the three sources, per Key Event.

Venn per tested Key Event, with the circles AREA-SCALED to the gene-set sizes
(Marvin's call, 2026-07-29). An earlier version forced equal circles via
`fixed_subset_sizes`, which kept every region label legible but threw away the
most informative thing on the figure: that the three resources contribute wildly
unequal numbers of genes to the same Key Event, and that the shared core is tiny.

Scaling is per panel, so circle sizes are comparable within a Key Event but not
between them. The union is therefore printed in each panel title, which is what
makes the panels comparable.
"""
import re
import matplotlib.pyplot as plt
from matplotlib_venn import venn3, venn3_circles
import _common as C

C.style()
FREEZE = f'{C.R}/reference-freeze'


def sets(path):
    out = {}
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if len(f) < 3 or not f[0].startswith('KE'):
            continue
        m = re.match(r'KE(\d+)_', f[0])
        if m:
            out.setdefault(m.group(1), set()).update(g for g in f[2:] if g.strip())
    return out


# medium == medium+high for this AOP; use the medium exports for provenance
WP = sets(f'{FREEZE}/ke-wp.gmt')
GO = sets(f'{FREEZE}/ke-go_medium.gmt')
RE = sets(f'{FREEZE}/ke-reactome_medium.gmt')

KES = [k.split(':')[1] for k in C.KE_ORDER if k in C.TESTED]
COLORS = (C.CAT3['Carboplatin'], C.CAT3['Oxaliplatin'], C.CAT3['Cisplatin'])  # WP, GO, RE

fig, axes = plt.subplots(2, 4, figsize=(7.4, 4.4))
axes = axes.ravel()

for idx, ke in enumerate(KES):
    ax = axes[idx]
    w, g, r = WP.get(ke, set()), GO.get(ke, set()), RE.get(ke, set())
    # default layout = circles scaled by set size
    v = venn3([w, g, r], set_labels=('WP', 'GO', 'RE'), ax=ax,
              set_colors=COLORS, alpha=0.45)
    venn3_circles([w, g, r], ax=ax, lw=0.5, color='white')
    for t in (v.set_labels or []):
        if t:
            t.set_fontsize(6.0)
            t.set_color(C.INK2)
    for t in (v.subset_labels or []):
        if t:
            t.set_fontsize(5.4)
            t.set_color(C.INK)
            if t.get_text() == '0':      # empty regions add noise, not information
                t.set_visible(False)
    lab = C.KE_LABEL[f"KE:{ke}"].replace('  ', '\n')
    ax.set_title(f'{lab}\n{len(w | g | r)} genes', fontsize=6.0, color=C.INK,
                 pad=2, linespacing=1.4)

# Blank whatever the tested-KE count leaves over. This was `axes[-1]`, which is
# the same cell while seven Key Events are tested but silently deletes a real
# panel the moment an eighth becomes testable — as happened on 2026-08-03 when
# the MIE was briefly mapped.
for ax in axes[len(KES):]:
    ax.axis('off')

fig.subplots_adjust(top=0.88, bottom=0.02, hspace=0.42, wspace=0.22)
C.save(fig, 'fig4_source_overlap')
