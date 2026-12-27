#!/usr/bin/env python3
"""Parse each batch run's condition pages into per_condition_tables.json.

The runner saves the raw condition HTML; the verification harness wants the
enrichment table as {condition_label: {columns, rows}}. Kept separate from the
runner so it can be re-applied to saved HTML without re-hitting the service.

The results table is rendered client-side from a `const tableData = [...]`
block, so it is read from there rather than from the DOM — which also means
full-precision floats instead of the rounded strings the page displays.
"""
import glob
import json
import os
import re

ROOT = os.path.dirname(os.path.abspath(__file__))
BATCH = os.path.join(ROOT, "batches")

LABELS = [
    "Carboplatin 24h", "Carboplatin 48h", "Carboplatin 72h",
    "Cisplatin 24h", "Cisplatin 48h", "Cisplatin 72h",
    "Oxaliplatin 24h", "Oxaliplatin 48h", "Oxaliplatin 72h",
]

# tableData key -> the column name the verification harness expects.
RENAME = {
    "Title": "Key Event Title",
    "p_value": "P-value",
    "FDR": "FDR",
    "Representation": "Representation",
    "num_overlap": "# Overlap",
    "pct_sig_in_KE": "% Enrichment",
    "total_KE_genes_in_dataset": "KE Gene Count",
    "odds_ratio": "Odds Ratio",
    "overlap": "Overlapping Genes",
    "KE": "KE ID",
    "sig_in_KE": "Sig in KE",
    "sig_not_KE": "Sig not KE",
    "non_sig_in_KE": "Non-sig in KE",
    "non_sig_not_KE": "Non-sig not KE",
    "p_value_depleted": "P-value (depletion)",
    "FDR_depleted": "FDR (depletion)",
    # GSEA runs
    "lead_genes": "Lead Edge Genes",
}

_RE = re.compile(r"const tableData = (\[.*?\]);\s*\n", re.S)


def table_from(html):
    m = _RE.search(html)
    if not m:
        return None
    try:
        raw = json.loads(m.group(1))
    except json.JSONDecodeError:
        return None
    if not raw:
        return None
    rows = [{RENAME.get(k, k): v for k, v in r.items()} for r in raw]
    return {"columns": list(rows[0]), "rows": rows}


def main():
    for d in sorted(glob.glob(os.path.join(BATCH, "*"))):
        if not os.path.isdir(d):
            continue
        out = {}
        for path in glob.glob(os.path.join(d, "condition_*.html")):
            idx = int(re.search(r"condition_(\d+)", path).group(1))
            if idx >= len(LABELS):
                continue
            with open(path, encoding="utf-8", errors="replace") as f:
                tab = table_from(f.read())
            if tab:
                out[LABELS[idx]] = tab
        out = {k: out[k] for k in LABELS if k in out}
        if out:
            with open(os.path.join(d, "per_condition_tables.json"), "w") as f:
                json.dump(out, f, indent=1)
        n_ke = {len(t["rows"]) for t in out.values()}
        print(f"{os.path.basename(d)}: {len(out)} conditions, KEs/condition={sorted(n_ke)}"
              f"{'' if len(out) == 9 else '  <-- INCOMPLETE'}")


if __name__ == "__main__":
    main()
