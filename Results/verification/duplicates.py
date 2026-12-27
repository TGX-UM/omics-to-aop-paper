"""Duplicated gene symbols: which they are, and whether their handling can move a KE call.

The deployed code (services/data_service.process_gene_expression) averages
log2FC and Fisher-combines the p-values across the probes sharing a symbol.
Fisher's method on two *adjusted* p-values is anti-conservative and assumes
independence, so this rebuilds B1 under three alternative rules and diffs the
KE-level calls.
"""
import json
import os
import sys

import pandas as pd
from scipy.stats import combine_pvalues

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from recompute_ora import (CONDITIONS, AOP472_KES, PVAL_THRESHOLD, LOGFC_THRESHOLD,
                           load_condition, build_reference_sets, ora)

VER = os.path.dirname(os.path.abspath(__file__))


def collapse_rule(df, rule):
    out = []
    for gene, grp in df.groupby('ID'):
        if len(grp) == 1:
            out.append(grp.iloc[0].to_dict())
            continue
        if rule == 'fisher':                      # deployed behaviour
            _, p = combine_pvalues(grp['pval'].astype(float), method='fisher')
            fc = grp['log2FC'].astype(float).mean()
        elif rule == 'min_p':                     # keep the most significant probe
            i = grp['pval'].astype(float).idxmin()
            p, fc = float(grp.loc[i, 'pval']), float(grp.loc[i, 'log2FC'])
        elif rule == 'max_p':                     # most conservative probe
            i = grp['pval'].astype(float).idxmax()
            p, fc = float(grp.loc[i, 'pval']), float(grp.loc[i, 'log2FC'])
        elif rule == 'median_p':
            p = float(grp['pval'].astype(float).median())
            fc = float(grp['log2FC'].astype(float).mean())
        out.append({'ID': gene, 'log2FC': fc, 'pval': p})
    p = pd.DataFrame(out)
    p['ID'] = p['ID'].astype(str).str.strip().str.upper()
    p['significant'] = (p['log2FC'].abs() >= LOGFC_THRESHOLD) & (p['pval'] <= PVAL_THRESHOLD)
    return p


def main():
    raw = {}
    dup_symbols = {}
    for label, rel in CONDITIONS:
        df, _, _ = load_condition(rel)
        raw[label] = df
        counts = df['ID'].value_counts()
        dup_symbols[label] = sorted(counts[counts > 1].index)

    universes = {k: set(v['ID']) for k, v in raw.items()}
    harmonised = set.intersection(*universes.values())

    refsets, _ = build_reference_sets(('WikiPathways', 'GO_BP', 'Reactome'), 'all')
    ke_universe = set().union(*(refsets[k] for k in AOP472_KES if k in refsets))

    print('=== duplicated symbols per condition ===')
    allsym = set()
    for label in dup_symbols:
        allsym |= set(dup_symbols[label])
        in_ke = [s for s in dup_symbols[label] if s in ke_universe]
        in_bg = [s for s in dup_symbols[label] if s in harmonised]
        print(f'{label}: {len(dup_symbols[label])} duplicated symbols, '
              f'{len(in_bg)} survive harmonisation, '
              f'{len(in_ke)} are in an AOP 472 gene set -> {in_ke}')
    print(f'\nunion across conditions: {len(allsym)} symbols')
    print(sorted(allsym))
    print(f'\nof which in an AOP 472 KE gene set: '
          f'{sorted(allsym & ke_universe)}')

    print('\n=== B1 sensitivity: KE FDRs under alternative duplicate rules ===')
    results = {}
    for rule in ['fisher', 'min_p', 'max_p', 'median_p']:
        results[rule] = {}
        for label, _ in CONDITIONS:
            proc = collapse_rule(raw[label], rule)
            df = proc[proc['ID'].isin(harmonised)]
            results[rule][label] = ora(df, refsets, AOP472_KES)

    base = results['fisher']
    for rule in ['min_p', 'max_p', 'median_p']:
        flips, maxdiff, sigdiff = [], 0.0, 0
        for label, _ in CONDITIONS:
            b = base[label].set_index('KE')
            o = results[rule][label].set_index('KE')
            for ke in b.index:
                for col in ['FDR', 'FDR_dep']:
                    d = abs(b.loc[ke, col] - o.loc[ke, col])
                    maxdiff = max(maxdiff, d)
                    if (b.loc[ke, col] < 0.05) != (o.loc[ke, col] < 0.05):
                        flips.append((label, ke, col, b.loc[ke, col], o.loc[ke, col]))
        print(f'{rule}: max |dFDR| = {maxdiff:.2e}, significance flips = {len(flips)}')
        for f in flips:
            print('   ', f)

    json.dump({'dup_symbols_per_condition': dup_symbols,
               'union': sorted(allsym),
               'in_aop472_gene_sets': sorted(allsym & ke_universe)},
              open(f'{VER}/duplicates.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
