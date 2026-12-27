"""Independent recomputation of the molAOP Analyser ORA batch runs B1-B4.

Rebuilds everything from source: the nine FULL DESeq2 tables, the frozen
KE->resource mappings, and WikiPathways gene membership resolved directly
from the Builder GMT export. Nothing here calls the Analyser.
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, combine_pvalues
from statsmodels.stats.multitest import multipletests

PAPER = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = f'{PAPER}/Data/SendDataMarvin_PostUpdate'
FREEZE = f'{PAPER}/Results/reference-freeze'
VER = f'{PAPER}/Results/verification'

# --- condition -> FULL file, in the order the batch used ------------------
CONDITIONS = [
    ('Carboplatin 24h', 'Carboplatin/Carboplatin_24/DS1_Carboplatin_24_FULL_DESeq2_results_FDR0.01_20260718_162308.txt'),
    ('Carboplatin 48h', 'Carboplatin/Carboplatin_48/DS2_Carboplatin_48_FULL_DESeq2_results_FDR0.01_20260718_162308.txt'),
    ('Carboplatin 72h', 'Carboplatin/Carboplatin_72/DS3_Carboplatin_72_FULL_DESeq2_results_FDR0.01_20260718_162308.txt'),
    ('Cisplatin 24h', 'Cisplatin/Cisplatin_24/DS1_Cisplatin_24_FULL_DESeq2_results_FDR0.01_20260718_165529.txt'),
    ('Cisplatin 48h', 'Cisplatin/Cisplatin_48/DS2_Cisplatin_48_FULL_DESeq2_results_FDR0.01_20260718_165529.txt'),
    ('Cisplatin 72h', 'Cisplatin/Cisplatin_72/DS3_Cisplatin_72_FULL_DESeq2_results_FDR0.01_20260718_165529.txt'),
    ('Oxaliplatin 24h', 'Oxaliplatin/Oxaliplatin_24/DS1_Oxaliplatin_24_FULL_DESeq2_results_FDR0.01_20260718_155922.txt'),
    ('Oxaliplatin 48h', 'Oxaliplatin/Oxaliplatin_48/DS1_Oxaliplatin_48_FULL_DESeq2_results_FDR0.01_20260718_155243.txt'),
    ('Oxaliplatin 72h', 'Oxaliplatin/Oxaliplatin_72/DS1_Oxaliplatin_72_FULL_DESeq2_results_FDR0.01_20260718_154117.txt'),
]

ID_COL, FC_COL, P_COL = 'GeneSymbol', 'log2FoldChange', 'padj'
PVAL_THRESHOLD = 0.01
LOGFC_THRESHOLD = 0.0
MIN_KE_GENES = 5

AOP472_KES = ['KE:373', 'KE:1194', 'KE:177', 'KE:1115', 'KE:1392',
              'KE:149', 'KE:1825', 'KE:1097', 'KE:759']

# pandas' own NA vocabulary + the punctuation placeholders data_service adds
from pandas._libs.parsers import STR_NA_VALUES as _NA
MISSING = {t.strip().upper() for t in _NA if t.strip()} | {
    '-', '--', '---', '.', '..', '...', '?', '??', 'N.A.'}


# ---------------------------------------------------------------- gene sets
def wp_pathway_genes(path=f'{VER}/ke-wp-fetched.gmt'):
    wpre = re.compile(r'_(WP\d+)$', re.I)
    out = {}
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if len(f) < 3:
            continue
        m = wpre.search(f[0])
        if not m:
            continue
        genes = {g.strip().upper() for g in f[2:] if g.strip()}
        if genes:
            out.setdefault(m.group(1).upper(), set()).update(genes)
    return out


def gmt_ke_sets(path):
    kere = re.compile(r'^KE\s?(\d+)_')
    out = {}
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if len(f) < 3:
            continue
        m = kere.match(f[0])
        if not m:
            continue
        genes = {g.strip().upper() for g in f[2:] if g.strip()}
        if genes:
            out.setdefault(f'KE:{m.group(1)}', set()).update(genes)
    return out


def frozen_wp_mappings():
    """KE -> [(pathway_id, confidence)] straight from the frozen Builder pull."""
    out = {}
    for f in glob.glob(f'{FREEZE}/wp_KE*.json'):
        ke = 'KE:' + os.path.basename(f)[len('wp_KE'):-len('.json')]
        rows = json.load(open(f))['data']
        out[ke] = [(r['pathway_id'].upper(), (r.get('confidence_level') or '').lower())
                   for r in rows]
    return out


CONF_RANK = {'low': 1, 'medium': 2, 'high': 3}


def build_reference_sets(resources, min_confidence='all'):
    """KE -> gene set, unioned across the selected resources.

    Mirrors app.load_cached_reference_sets. Since analyser #71 (`df05860`) the
    confidence threshold is applied to **all three** resources: WikiPathways
    via its KE->pathway mappings, and GO/Reactome by forwarding
    ``min_confidence`` to the Builder's GMT export, which has been a true
    threshold rather than a tier selector since builder #206.

    Before that fix GO and Reactome passed through unfiltered whatever was
    selected, so a "high confidence" run was a WikiPathways-only filter. The
    archived runs under ``Results/_archive-*`` were produced under the old
    behaviour and must not be compared against these on any high-confidence run.

    ``all`` selects the unfiltered export, matching
    ``api_service.gmt_min_confidence_param``, which omits the parameter.
    """
    suffix = '' if min_confidence in (None, 'all') else f'_{min_confidence}'
    pw = wp_pathway_genes()
    merged, per_resource = {}, {}
    if 'WikiPathways' in resources:
        thr = CONF_RANK.get(min_confidence)
        wp = {}
        for ke, rows in frozen_wp_mappings().items():
            keep = [p for p, c in rows
                    if thr is None or CONF_RANK.get(c, thr) >= thr]
            genes = set()
            for p in keep:
                genes |= pw.get(p, set())
            if genes:
                wp[ke] = genes
        per_resource['WikiPathways'] = wp
    if 'GO_BP' in resources:
        per_resource['GO_BP'] = gmt_ke_sets(f'{FREEZE}/ke-go{suffix}.gmt')
    if 'Reactome' in resources:
        per_resource['Reactome'] = gmt_ke_sets(f'{FREEZE}/ke-reactome{suffix}.gmt')
    for sets_ in per_resource.values():
        for ke, genes in sets_.items():
            merged.setdefault(ke, set()).update(genes)
    return merged, per_resource


# ------------------------------------------------------------------- data
def load_condition(relpath):
    raw = pd.read_csv(os.path.join(DATA, relpath), sep=None, engine='python')
    rows = []
    dropped = 0
    for _, r in raw.iterrows():
        genes = [g.strip().upper() for g in str(r[ID_COL]).split('///')]
        genes = [g for g in genes if g and g not in MISSING]
        if not genes:
            dropped += 1
            continue
        for g in genes:
            rows.append({'ID': g, 'log2FC': r[FC_COL], 'pval': r[P_COL]})
    df = pd.DataFrame(rows, columns=['ID', 'log2FC', 'pval']).dropna()
    return df, dropped, len(raw)


def collapse(df):
    """Duplicate-symbol handling exactly as data_service.process_gene_expression."""
    out = []
    ndup = 0
    for gene, grp in df.groupby('ID'):
        if len(grp) == 1:
            out.append(grp.iloc[0].to_dict())
        else:
            ndup += 1
            _, cp = combine_pvalues(grp['pval'].astype(float), method='fisher')
            out.append({'ID': gene,
                        'log2FC': grp['log2FC'].astype(float).mean(),
                        'pval': cp})
    p = pd.DataFrame(out)
    p['ID'] = p['ID'].astype(str).str.strip().str.upper()
    p['significant'] = (p['log2FC'].abs() >= LOGFC_THRESHOLD) & (p['pval'] <= PVAL_THRESHOLD)
    return p, ndup


# --------------------------------------------------------------------- ORA
def ora(df, refsets, ke_list, min_ke_genes=MIN_KE_GENES):
    all_genes = set(df['ID'])
    status = dict(zip(df['ID'], df['significant']))
    n_sig = int(df['significant'].sum())
    n_nsig = len(df) - n_sig

    rows = []
    for ke in ke_list:
        ref = refsets.get(ke)
        if not ref:
            continue
        measured = ref & all_genes
        if len(measured) < max(min_ke_genes, 1):
            continue
        a = sum(1 for g in measured if status.get(g, False))
        b = n_sig - a
        c = len(measured) - a
        d = n_nsig - c
        _, p_up = fisher_exact([[a, b], [c, d]], alternative='greater')
        _, p_dn = fisher_exact([[a, b], [c, d]], alternative='less')
        rows.append({'KE': ke, 'measured': len(measured), 'overlap': a,
                     'p': p_up, 'p_dep': p_dn})
    res = pd.DataFrame(rows)
    res['FDR'] = multipletests(res['p'], method='fdr_bh')[1]
    res['FDR_dep'] = multipletests(res['p_dep'], method='fdr_bh')[1]
    return res


def main():
    # per-file universes + harmonised background
    universes, processed, meta = {}, {}, {}
    for label, rel in CONDITIONS:
        df, dropped, nraw = load_condition(rel)
        universes[label] = set(df['ID'].str.upper())
        proc, ndup = collapse(df)
        processed[label] = proc
        meta[label] = {'rows_in_file': nraw, 'dropped_no_symbol': dropped,
                       'distinct_symbols': len(universes[label]),
                       'duplicated_symbols': ndup}
    harmonised = set.intersection(*universes.values())
    print(f'harmonised background = {len(harmonised)}')
    for k, v in meta.items():
        v['harmonised_kept'] = len(set(processed[k]['ID']) & harmonised)
        print(k, v)

    # Paper matrix: ORA at the medium (medium+high) threshold, per resource.
    runs = {
        'B1': (('WikiPathways', 'GO_BP', 'Reactome'), 'medium'),
        'B2': (('WikiPathways',), 'medium'),
        'B3': (('GO_BP',), 'medium'),
        'B4': (('Reactome',), 'medium'),
    }

    out_all = {}
    for tag, (resources, conf) in runs.items():
        refsets, per_res = build_reference_sets(resources, conf)
        print(f'\n=== {tag} {resources} conf={conf} ===')
        for ke in AOP472_KES:
            if ke in refsets:
                print(f'  {ke}: {len(refsets[ke])} gene-set members')
        per_cond = {}
        for label, _ in CONDITIONS:
            df = processed[label][processed[label]['ID'].isin(harmonised)].copy()
            per_cond[label] = ora(df, refsets, AOP472_KES)
        out_all[tag] = per_cond

    with open(f'{VER}/recomputed_ora.json', 'w') as fh:
        json.dump(
            {tag: {c: r.to_dict(orient='records') for c, r in cond.items()}
             for tag, cond in out_all.items()}, fh, indent=1)
    with open(f'{VER}/recomputed_meta.json', 'w') as fh:
        json.dump({'harmonised_background': len(harmonised),
                   'per_condition': meta,
                   'harmonised_genes': sorted(harmonised)}, fh, indent=1)
    print('\nwritten recomputed_ora.json / recomputed_meta.json')


if __name__ == '__main__':
    main()
