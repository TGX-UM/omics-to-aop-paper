#!/usr/bin/env python3
"""Drive the eighteen single-dataset runs (nine conditions x ORA/GSEA) over HTTP.

Each condition is uploaded once via /preview and then analysed twice via /analyze,
so the ORA and GSEA runs for a condition share one upload. All-resource,
all-confidence, matching batch run B1/G1 except for the per-file background.
"""
import json
import os
import re
import time

import requests

from extract_condition_tables import table_from

BASE = "https://molaop-analyser.vhp4safety.nl"
ROOT = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(ROOT)
OUT = os.path.join(ROOT, "singles")
DATA = os.path.join(PROJ, "Data", "SendDataMarvin_PostUpdate")

FILES = [
    ("Carboplatin/Carboplatin_24/DS1_Carboplatin_24_FULL_DESeq2_results_FDR0.01_20260718_162308.txt", "Carboplatin_24h"),
    ("Carboplatin/Carboplatin_48/DS2_Carboplatin_48_FULL_DESeq2_results_FDR0.01_20260718_162308.txt", "Carboplatin_48h"),
    ("Carboplatin/Carboplatin_72/DS3_Carboplatin_72_FULL_DESeq2_results_FDR0.01_20260718_162308.txt", "Carboplatin_72h"),
    ("Cisplatin/Cisplatin_24/DS1_Cisplatin_24_FULL_DESeq2_results_FDR0.01_20260718_165529.txt", "Cisplatin_24h"),
    ("Cisplatin/Cisplatin_48/DS2_Cisplatin_48_FULL_DESeq2_results_FDR0.01_20260718_165529.txt", "Cisplatin_48h"),
    ("Cisplatin/Cisplatin_72/DS3_Cisplatin_72_FULL_DESeq2_results_FDR0.01_20260718_165529.txt", "Cisplatin_72h"),
    ("Oxaliplatin/Oxaliplatin_24/DS1_Oxaliplatin_24_FULL_DESeq2_results_FDR0.01_20260718_155922.txt", "Oxaliplatin_24h"),
    ("Oxaliplatin/Oxaliplatin_48/DS1_Oxaliplatin_48_FULL_DESeq2_results_FDR0.01_20260718_155243.txt", "Oxaliplatin_48h"),
    ("Oxaliplatin/Oxaliplatin_72/DS1_Oxaliplatin_72_FULL_DESeq2_results_FDR0.01_20260718_154117.txt", "Oxaliplatin_72h"),
]
RESOURCES = ["WikiPathways", "GO_BP", "Reactome"]


def csrf_from(text):
    return text.split('name="csrf_token"', 1)[1].split('value="', 1)[1].split('"', 1)[0]


def tables_from_html(html):
    """Extract the enrichment table.

    The results table is rendered client-side from a `const tableData = [...]`
    block, so there is no <table> in the served HTML to parse — read the block
    instead, which also gives full-precision floats rather than the rounded
    strings the page displays.
    """
    return table_from(html)


def run_condition(rel, label, log):
    s = requests.Session()
    home = s.get(BASE + "/", timeout=60)
    tok = csrf_from(home.text)
    path = os.path.join(DATA, rel)
    fname = os.path.basename(rel)

    # upload once
    with open(path, "rb") as fh:
        pv = s.post(BASE + "/preview",
                    files=[("gene_file", (fname, fh, "text/plain"))],
                    data={"csrf_token": tok}, timeout=600)
    pv.raise_for_status()
    tok = csrf_from(pv.text)
    log[label] = {"preview_status": pv.status_code, "filename": fname}

    d = os.path.join(OUT, label)
    os.makedirs(d, exist_ok=True)

    for method in ("ora", "gsea"):
        form = [
            ("csrf_token", tok),
            ("filename", fname),
            ("id_column", "GeneSymbol"),
            ("fc_column", "log2FoldChange"),
            ("pval_column", "padj"),
            ("aop_selection", "AOP:472"),
            ("logfc_threshold", "0.0"),
            ("pval_threshold", "0.01"),
            ("method", method),
            ("min_confidence", "all"),
        ]
        for r in RESOURCES:
            form.append(("resources", r))
        t0 = time.time()
        an = s.post(BASE + "/analyze", data=form, timeout=1200)
        el = round(time.time() - t0, 1)
        with open(os.path.join(d, f"{method}.html"), "wb") as f:
            f.write(an.content)
        tab = tables_from_html(an.text) if an.status_code == 200 else None
        if tab:
            # Each single run uses its own per-file background (genes measured in
            # that condition), unlike the harmonised batch background. Figure S2
            # contrasts the two, so capture it from the served page.
            mbg = re.search(r"Background gene set size:\s*</strong>\s*([\d,]+)",
                            an.text)
            if mbg:
                tab["background_size"] = int(mbg.group(1).replace(",", ""))
            with open(os.path.join(d, f"{method}_table.json"), "w") as f:
                json.dump(tab, f, indent=1)
        log[label][method] = {
            "status": an.status_code, "elapsed_s": el,
            "n_rows": len(tab["rows"]) if tab else 0,
        }
        print(f"  {label} {method}: {an.status_code} {el}s rows={len(tab['rows']) if tab else 0}")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    log = {}
    for rel, label in FILES:
        print(f"[{time.strftime('%H:%M:%S')}] {label}")
        try:
            run_condition(rel, label, log)
        except Exception as e:
            print(f"  !! {label} FAILED: {e}")
            log[label] = {"error": str(e)}
    log["_meta"] = {
        "analyser_image": "ghcr.io/marvinm2/molaop-analyser:sha-6193f2d",
        "builder_image": "ghcr.io/marvinm2/molaop-builder:main-2297b5d",
        "aop": "AOP:472", "resources": RESOURCES, "min_confidence": "all",
        "logfc_threshold": 0.0, "pval_threshold": 0.01,
    }
    with open(os.path.join(OUT, "_upload_reuse_log.json"), "w") as f:
        json.dump(log, f, indent=1)
