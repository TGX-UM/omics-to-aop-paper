#!/usr/bin/env python3
"""Drive the ten batch runs of the AOP 472 grid over HTTP against the deployed Analyser.

Replicates the wizard's own POSTs (/batch/upload -> /batch/analyze), polls to completion
and saves the artefact set per run. Sequential by design: one run at a time against a
shared service.
"""
import json
import os
import sys
import time

import requests

BASE = "https://molaop-analyser.vhp4safety.nl"
ROOT = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(ROOT)
OUT = os.path.join(ROOT, "batches")

FILES = [
    ("Carboplatin/Carboplatin_24/DS1_Carboplatin_24_FULL_DESeq2_results_FDR0.01_20260718_162308.txt", "Carboplatin 24h", "60uM", "24h"),
    ("Carboplatin/Carboplatin_48/DS2_Carboplatin_48_FULL_DESeq2_results_FDR0.01_20260718_162308.txt", "Carboplatin 48h", "60uM", "48h"),
    ("Carboplatin/Carboplatin_72/DS3_Carboplatin_72_FULL_DESeq2_results_FDR0.01_20260718_162308.txt", "Carboplatin 72h", "60uM", "72h"),
    ("Cisplatin/Cisplatin_24/DS1_Cisplatin_24_FULL_DESeq2_results_FDR0.01_20260718_165529.txt", "Cisplatin 24h", "5uM", "24h"),
    ("Cisplatin/Cisplatin_48/DS2_Cisplatin_48_FULL_DESeq2_results_FDR0.01_20260718_165529.txt", "Cisplatin 48h", "5uM", "48h"),
    ("Cisplatin/Cisplatin_72/DS3_Cisplatin_72_FULL_DESeq2_results_FDR0.01_20260718_165529.txt", "Cisplatin 72h", "5uM", "72h"),
    ("Oxaliplatin/Oxaliplatin_24/DS1_Oxaliplatin_24_FULL_DESeq2_results_FDR0.01_20260718_155922.txt", "Oxaliplatin 24h", "15uM", "24h"),
    ("Oxaliplatin/Oxaliplatin_48/DS1_Oxaliplatin_48_FULL_DESeq2_results_FDR0.01_20260718_155243.txt", "Oxaliplatin 48h", "15uM", "48h"),
    ("Oxaliplatin/Oxaliplatin_72/DS1_Oxaliplatin_72_FULL_DESeq2_results_FDR0.01_20260718_154117.txt", "Oxaliplatin 72h", "15uM", "72h"),
]
DATA = os.path.join(PROJ, "Data", "SendDataMarvin_PostUpdate")

ALL3 = ["WikiPathways", "GO_BP", "Reactome"]
# Paper matrix: over-representation only, at the medium (medium+high) confidence
# threshold reported in the paper. B1 is the primary multi-source run; B2-B4 give
# the per-source breakdown for the individual-source ORA heatmap. GSEA, the
# all-confidence runs and the retired high-confidence run B5 live in the archives.
RUNS = [
    ("B1", "ora",  ALL3,             "medium", "B1 all-resources med+high ORA"),
    ("B2", "ora",  ["WikiPathways"], "medium", "B2 WikiPathways med+high ORA"),
    ("B3", "ora",  ["GO_BP"],        "medium", "B3 GO_BP med+high ORA"),
    ("B4", "ora",  ["Reactome"],     "medium", "B4 Reactome med+high ORA"),
]


def csrf(s):
    r = s.get(f"{BASE}/batch", timeout=60)
    r.raise_for_status()
    tok = r.text.split('name="csrf_token"', 1)[1].split('value="', 1)[1].split('"', 1)[0]
    return tok


def run_one(tag, method, resources, min_conf, name, det_suffix=""):
    s = requests.Session()
    tok = csrf(s)
    hdr = {"X-CSRFToken": tok}

    # 1. upload
    handles = []
    files_payload = []
    for rel, _, _, _ in FILES:
        p = os.path.join(DATA, rel)
        fh = open(p, "rb")
        handles.append(fh)
        files_payload.append(("files[]", (os.path.basename(rel), fh, "text/plain")))
    up = s.post(f"{BASE}/batch/upload", files=files_payload,
                data={"csrf_token": tok}, headers=hdr, timeout=600)
    for fh in handles:
        fh.close()
    up.raise_for_status()
    upj = up.json()
    buid = upj["batch_uuid"]
    row_counts = {f["filename"]: f.get("row_count") for f in upj.get("files", [])}

    # 2. analyze
    form = [
        ("csrf_token", tok),
        ("batch_uuid", buid),
        ("aop_selection", "AOP:472"),
        ("logfc_threshold", "0.0"),
        ("pval_threshold", "0.01"),
        ("batch_name", name),
        ("owner", ""),
        ("description", ""),
        ("id_col", "GeneSymbol"),
        ("fc_col", "log2FoldChange"),
        ("pval_col", "padj"),
        ("method", method),
        ("min_confidence", min_conf),
    ]
    for r in resources:
        form.append(("resources", r))
    for rel, label, dose, tp in FILES:
        form.append(("filenames[]", os.path.basename(rel)))
        form.append(("condition_labels[]", label))
        form.append(("doses[]", dose))
        form.append(("timepoints[]", tp))
    an = s.post(f"{BASE}/batch/analyze", data=form, headers=hdr, timeout=600)
    an.raise_for_status()

    # 3. poll. /batch/<uuid>/status returns an htmx HTML partial, not JSON;
    # completion is signalled by the HX-Redirect header, and terminal failure
    # states stop rendering the every-1s poll trigger.
    t0 = time.time()
    while True:
        rs = s.get(f"{BASE}/batch/{buid}/status", timeout=60)
        if rs.headers.get("HX-Redirect"):
            state = "complete"
            break
        body = rs.text
        if 'hx-trigger' not in body.lower():
            state = "failed" if "fail" in body.lower() else "stopped"
            break
        if time.time() - t0 > 1800:
            state = "timeout"
            break
        time.sleep(5)
    elapsed = round(time.time() - t0, 1)

    d = os.path.join(OUT, tag + det_suffix)
    os.makedirs(d, exist_ok=True)

    # 4. artefacts
    arte = {
        "compare_export.csv": f"/batch/{buid}/compare/export",
        "genes_export.csv": f"/batch/{buid}/genes/export",
        "summary.html": f"/batch/{buid}/summary",
        "report.html": f"/batch/{buid}/report",
        "compare.html": f"/batch/{buid}/compare",
    }
    if method == "gsea":
        arte["compare_export_nes.csv"] = f"/batch/{buid}/compare/export?matrix=nes"
    for fn, path in arte.items():
        try:
            rr = s.get(BASE + path, timeout=300)
            if rr.status_code == 200:
                with open(os.path.join(d, fn), "wb") as f:
                    f.write(rr.content)
        except Exception as e:
            print(f"   ! {fn}: {e}")

    # per-condition tables
    per = []
    for i in range(len(FILES)):  # condition positions are 0-indexed
        try:
            rr = s.get(f"{BASE}/batch/{buid}/condition/{i}", timeout=300)
            per.append({"position": i, "status": rr.status_code, "html_len": len(rr.text)})
            with open(os.path.join(d, f"condition_{i}.html"), "wb") as f:
                f.write(rr.content)
        except Exception as e:
            per.append({"position": i, "error": str(e)})

    meta = {
        "tag": tag, "batch_uuid": buid, "batch_name": name,
        "resources": resources, "min_confidence": min_conf, "method": method,
        "status": state, "elapsed_s": elapsed,
        "upload_row_counts": row_counts,
        "aop": "AOP:472", "logfc_threshold": 0.0, "pval_threshold": 0.01,
        "id_col": "GeneSymbol", "fc_col": "log2FoldChange", "pval_col": "padj",
        "analyser_image": "ghcr.io/marvinm2/molaop-analyser:sha-6193f2d",
        "builder_image": "ghcr.io/marvinm2/molaop-builder:main-2297b5d",
        "per_condition": per,
    }
    with open(os.path.join(d, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(f"  {tag}{det_suffix}: {state} in {elapsed}s  uuid={buid}")
    return meta


if __name__ == "__main__":
    only = sys.argv[1:] if len(sys.argv) > 1 else None
    os.makedirs(OUT, exist_ok=True)
    for tag, method, res, mc, name in RUNS:
        if only and tag not in only:
            continue
        print(f"[{time.strftime('%H:%M:%S')}] {tag} {method} {res} conf={mc}")
        try:
            run_one(tag, method, res, mc, name)
        except Exception as e:
            print(f"  !! {tag} FAILED: {e}")
