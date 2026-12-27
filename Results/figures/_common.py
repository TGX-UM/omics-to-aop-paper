"""Shared loaders and style for the AOP 472 result figures (build sha-c01b610)."""
import json, os
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = f'{R}/figures'

CONDS = ['Carboplatin 24h', 'Carboplatin 48h', 'Carboplatin 72h',
         'Cisplatin 24h', 'Cisplatin 48h', 'Cisplatin 72h',
         'Oxaliplatin 24h', 'Oxaliplatin 48h', 'Oxaliplatin 72h']
COMPOUND_OF = {c: c.split()[0] for c in CONDS}

# AOP 472 order as in Barnes et al. 2025 (cell death before inflammation), MIE first
KE_ORDER = ['KE:373', 'KE:1194', 'KE:177', 'KE:1115', 'KE:1392',
            'KE:1825', 'KE:149', 'KE:1097', 'KE:759']
KE_LABEL = {
    'KE:373':  'KE 373  DNA adducts (MIE)',
    'KE:1194': 'KE 1194  DNA damage',
    'KE:177':  'KE 177  Mitochondrial dysfunction',
    'KE:1115': 'KE 1115  Reactive oxygen species',
    'KE:1392': 'KE 1392  Oxidative stress',
    'KE:149':  'KE 149  Inflammation',
    'KE:1825': 'KE 1825  Cell death',
    'KE:1097': 'KE 1097  Tubular necrosis',
    'KE:759':  'KE 759  Kidney failure (AO)',
}
KE_SHORT = {
    'KE:373': 'DNA adducts', 'KE:1194': 'DNA damage',
    'KE:177': 'Mitochondrial dysfunction', 'KE:1115': 'Reactive oxygen species',
    'KE:1392': 'Oxidative stress', 'KE:149': 'Inflammation',
    'KE:1825': 'Cell death', 'KE:1097': 'Tubular necrosis',
    'KE:759': 'Kidney failure',
}
def _tested_from_run(tag='B1'):
    """Key Events the tool actually tested in a run — read, not hardcoded.

    This was a hardcoded list and went stale the moment KE 1097 became testable,
    so it is derived from the run output instead.
    """
    d = json.load(open(f'{R}/batches/{tag}/per_condition_tables.json'))
    tested = {r['KE ID'] for tbl in d.values() for r in tbl['rows']}
    return [k for k in KE_ORDER if k in tested]


TESTED = _tested_from_run()

RUN_LABEL = {
    'B1': 'All three resources', 'B2': 'WikiPathways only', 'B3': 'GO BP only',
    'B4': 'Reactome only',
    'G1': 'All three resources', 'G2': 'WikiPathways only', 'G3': 'GO BP only',
    'G4': 'Reactome only',
}
# Okabe-Ito subset. Validated with the dataviz palette checker on the light
# surface: adjacent pairs all PASS; the all-pairs worst case (#CC79A7 vs #009E73,
# deutan dE 7.6) sits in the 6-8 floor band, which is legal only with a secondary
# encoding — hence the distinct marker per series in every multi-series figure.
CAT5 = ['#0072B2', '#009E73', '#D55E00', '#CC79A7', '#E69F00']
CAT3 = {'Carboplatin': '#0072B2', 'Cisplatin': '#D55E00', 'Oxaliplatin': '#009E73'}
MARK5 = ['o', 's', '^', 'D', 'v']
INK, INK2, MUTED, GRID = '#1a1a1a', '#4d4d4d', '#8c8c8c', '#dcdcdc'
SURFACE = '#ffffff'

# Sequential 3-step, single hue, light->dark. Validated --ordinal: monotone
# lightness, adjacent dL >= 0.06, light end clears the 2:1 surface floor.
SEQ3 = ['#86b7d7', '#3a87bb', '#005180']

# Diverging ramp: Okabe-Ito blue (down / depleted) - neutral - vermillion (up / enriched)
DIVERGING = LinearSegmentedColormap.from_list(
    'ke_div', ['#04437a', '#0072B2', '#7fb8d8', '#f2f2f0', '#e8a06b', '#D55E00', '#8a3d00'])


def style():
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'],
        'font.size': 7.5, 'axes.labelsize': 8, 'axes.titlesize': 8.5,
        'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
        'axes.edgecolor': INK2, 'axes.linewidth': 0.6,
        'xtick.color': INK2, 'ytick.color': INK2,
        'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
        'text.color': INK, 'axes.labelcolor': INK,
        'figure.facecolor': SURFACE, 'axes.facecolor': SURFACE,
        'savefig.facecolor': SURFACE,
        'axes.spines.top': False, 'axes.spines.right': False,
        'grid.color': GRID, 'grid.linewidth': 0.5,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
    })


def _num(x):
    try:
        return float(str(x).replace('%', ''))
    except Exception:
        return None


def load_ora():
    rows = []
    for t in ['B1', 'B2', 'B3', 'B4']:
        d = json.load(open(f'{R}/batches/{t}/per_condition_tables.json'))
        for c, tbl in d.items():
            for r in tbl['rows']:
                rows.append(dict(
                    run=t, cond=c, ke=r['KE ID'], title=r['Key Event Title'].strip(),
                    p=_num(r['P-value']), fdr=_num(r['FDR']), rep=r['Representation'],
                    overlap=int(r['# Overlap']), pct=_num(r['% Enrichment']),
                    kegenes=int(r['KE Gene Count']), odds=_num(r['Odds Ratio']),
                    p_dep=_num(r['P-value (depletion)']), fdr_dep=_num(r['FDR (depletion)']),
                    genes=r['Overlapping Genes']))
    return pd.DataFrame(rows)


def load_gsea():
    rows = []
    for t in ['G1', 'G2', 'G3', 'G4']:
        d = json.load(open(f'{R}/batches/{t}/per_condition_tables.json'))
        for c, tbl in d.items():
            for r in tbl['rows']:
                rows.append(dict(
                    run=t, cond=c, ke=r['KE ID'], title=r['Key Event Title'].strip(),
                    nes=_num(r['NES']), p=_num(r['P-value']), fdr=_num(r['FDR']),
                    # Issue #117: nes_status distinguishes a normal cell ('ok'),
                    # one normalised against a tiny same-signed tail
                    # ('unstable_normalisation'), one that beat every permutation
                    # of a one-signed null ('beyond_permutation_resolution', NES
                    # undefined but maximally significant, direction in ES), and
                    # one the null could not be inspected for ('undiagnosed').
                    nes_status=r.get('nes_status'), es=_num(r.get('ES')),
                    kegenes=int(r['KE Gene Count']), lead=r['Lead Edge Genes']))
    df = pd.DataFrame(rows)
    # exact NES / FDR from the batch compare exports (the tables round to 2 dp)
    for t in ['G1', 'G2', 'G3', 'G4']:
        for f, col in [('compare_export_nes.csv', 'nes'), ('compare_export.csv', 'fdr')]:
            w = pd.read_csv(f'{R}/batches/{t}/{f}').melt(
                id_vars=['Key Event ID', 'Key Event Title'], var_name='cond', value_name='v')
            w['run'] = t
            df = df.merge(w[['run', 'Key Event ID', 'cond', 'v']],
                          left_on=['run', 'ke', 'cond'],
                          right_on=['run', 'Key Event ID', 'cond'], how='left')
            df[col] = df['v'].where(df['v'].notna(), df[col])
            df = df.drop(columns=['Key Event ID', 'v'])
    return df


def save(fig, name):
    for ext, kw in [('png', dict(dpi=600)), ('pdf', {}), ('svg', {})]:
        fig.savefig(f'{FIG}/{name}.{ext}', bbox_inches='tight', **kw)
    plt.close(fig)
    print('wrote', name)
