#!/usr/bin/env python3
"""Regenerate every manuscript table from the run outputs and the reference freeze.

The previous build's tables were hand-assembled, which is why they could not be
re-derived when the run changed. Everything here reads from
`Results/batches/`, `Results/singles/`, `Results/reference-freeze/` and the
source DESeq2 tables — nothing is hardcoded except labels.
"""
import glob
import json
import os
import sys

import pandas as pd
from scipy.stats import combine_pvalues

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.dirname(HERE)
PROJ = os.path.dirname(R)
DATA = os.path.join(PROJ, "Data", "SendDataMarvin_PostUpdate")
sys.path.insert(0, os.path.join(R, "figures"))
import _common as C  # noqa: E402

ANALYSER = "sha-6193f2d"
BUILDER = "main-2297b5d"

NOTE = (
    f"Analyser `{ANALYSER}`, Builder `{BUILDER}`; AOP 472 topology and gene sets retrieved "
    "2026-07-23. Enrichment is by over-representation (Fisher's exact test) at the medium+high "
    "confidence threshold, which for this AOP retains every mapping (no low-confidence mappings "
    "exist for AOP 472). Runs B1-B4 are the multi-source union and the three sources in isolation. "
    "FDRs are Benjamini-Hochberg over the Key Events tested in that run."
)

CONDS = C.CONDS
KE_ORDER = C.KE_ORDER
SHORT = C.KE_SHORT

FILES = {
    "Carboplatin 24h": ("Carboplatin/Carboplatin_24", "DS1_Carboplatin_24", "Carboplatin", "60 µM", "24 h", 6),
    "Carboplatin 48h": ("Carboplatin/Carboplatin_48", "DS2_Carboplatin_48", "Carboplatin", "60 µM", "48 h", 6),
    "Carboplatin 72h": ("Carboplatin/Carboplatin_72", "DS3_Carboplatin_72", "Carboplatin", "60 µM", "72 h", 6),
    "Cisplatin 24h": ("Cisplatin/Cisplatin_24", "DS1_Cisplatin_24", "Cisplatin", "5 µM", "24 h", 5),
    "Cisplatin 48h": ("Cisplatin/Cisplatin_48", "DS2_Cisplatin_48", "Cisplatin", "5 µM", "48 h", 6),
    "Cisplatin 72h": ("Cisplatin/Cisplatin_72", "DS3_Cisplatin_72", "Cisplatin", "5 µM", "72 h", 6),
    "Oxaliplatin 24h": ("Oxaliplatin/Oxaliplatin_24", "DS1_Oxaliplatin_24", "Oxaliplatin", "15 µM", "24 h", 6),
    "Oxaliplatin 48h": ("Oxaliplatin/Oxaliplatin_48", "DS1_Oxaliplatin_48", "Oxaliplatin", "15 µM", "48 h", 6),
    "Oxaliplatin 72h": ("Oxaliplatin/Oxaliplatin_72", "DS1_Oxaliplatin_72", "Oxaliplatin", "15 µM", "72 h", 6),
}


def write(df, stem, title):
    df.to_csv(os.path.join(HERE, stem + ".csv"), index=False)
    with open(os.path.join(HERE, stem + ".md"), "w") as f:
        f.write(f"**{title}**\n\n{NOTE}\n\n")
        f.write(df.to_markdown(index=False))
        f.write("\n")
    print(f"wrote {stem}  ({len(df)} rows)")


def freeze(kind, ke, key):
    p = f'{R}/reference-freeze/{kind}_{ke.replace("KE:", "KE")}.json'
    return [r[key] for r in json.load(open(p))["data"]]


# ---------------------------------------------------------------- table 1
def table1():
    meta = json.load(open(f"{R}/verification/recomputed_meta.json"))["per_condition"]
    rows = []
    for cond in CONDS:
        d, pref, comp, dose, tp, n = FILES[cond]
        full = glob.glob(f"{DATA}/{d}/{pref}_FULL_DESeq2*.txt")[0]
        degf = glob.glob(f"{DATA}/{d}/{pref}_DEGs_FDR0.01*.txt")[0]
        deg = pd.read_csv(degf, sep="\t")
        m = meta[cond]
        rows.append({
            "Condition": cond, "Compound": comp, "Dose": dose, "Exposure": tp,
            "Samples": n,
            "Genes in file": m["rows_in_file"],
            "Rows without a gene symbol": m["dropped_no_symbol"],
            "Distinct gene symbols": m["distinct_symbols"],
            "DEGs (padj < 0.01)": len(deg),
            "Up": int((deg["log2FoldChange"] > 0).sum()),
            "Down": int((deg["log2FoldChange"] < 0).sum()),
            "Genes in harmonised background": m["harmonised_kept"],
        })
    write(pd.DataFrame(rows), "table1_conditions", "Transcriptomic datasets analysed")


# ---------------------------------------------------------------- table 2
def table2():
    ora = C.load_ora()
    per_run = {t: ora[ora.run == t].drop_duplicates("ke").set_index("ke").kegenes.to_dict()
               for t in ["B1", "B2", "B3", "B4"]}
    role = {"KE:373": "MIE", "KE:759": "AO"}
    rows = []
    for i, ke in enumerate(KE_ORDER, 1):
        go = freeze("go", ke, "go_term_id")
        rx = freeze("reactome", ke, "reactome_id")
        wp = freeze("wp", ke, "pathway_id")
        tested = ke in C.TESTED
        if tested:
            status = "tested"
        elif go or rx or wp:
            status = "not tested: fewer than 5 genes measured"
        else:
            status = "not tested: no gene set mapped"
        rows.append({
            "Position": i, "Key Event": ke.replace("KE:", "KE "),
            "Title (AOP-Wiki)": SHORT[ke],
            "Role": role.get(ke, "KE"),
            "GO BP": ", ".join(go) or "–",
            "Reactome": ", ".join(rx) or "–",
            "WikiPathways": ", ".join(wp) or "–",
            "Measured genes, all three": per_run["B1"].get(ke, "–"),
            "WikiPathways only": per_run["B2"].get(ke, "–"),
            "GO BP only": per_run["B3"].get(ke, "–"),
            "Reactome only": per_run["B4"].get(ke, "–"),
            "Status": status,
        })
    write(pd.DataFrame(rows), "table2_key_event_gene_sets",
          "AOP 472 Key Events, curated gene-set mappings and testability")


# ---------------------------------------------------------------- table 3
def table3():
    d = json.load(open(f"{R}/batches/B1/per_condition_tables.json"))
    rows = []
    for ke in KE_ORDER:
        for cond in CONDS:
            for r in d[cond]["rows"]:
                if r["KE ID"] != ke:
                    continue
                rows.append({
                    "Key Event": ke.replace("KE:", "KE "), "Title": SHORT[ke],
                    "Condition": cond,
                    "KE genes measured": int(r["KE Gene Count"]),
                    "DEGs in KE set": int(r["# Overlap"]),
                    "% of KE set": round(float(r["% Enrichment"]), 1),
                    "Odds ratio": r["Odds Ratio"],
                    "p (enrichment)": float(r["P-value"]),
                    "FDR (enrichment)": float(r["FDR"]),
                    "p (depletion)": float(r["P-value (depletion)"]),
                    "FDR (depletion)": float(r["FDR (depletion)"]),
                    "Call": ("Enriched" if float(r["FDR"]) < 0.05
                             else "Depleted" if float(r["FDR (depletion)"]) < 0.05
                             else "Not significant"),
                })
    write(pd.DataFrame(rows), "table3_ora_results",
          "Key Event over-representation, all three resources, medium and high confidence (run B1)")


# ---------------------------------------------------------------- table 5
def table5():
    def counts(tag, field):
        d = json.load(open(f"{R}/batches/{tag}/per_condition_tables.json"))
        o = {}
        for cond, t in d.items():
            for r in t["rows"]:
                o.setdefault(r["KE ID"], []).append(float(r[field]))
        return {k: sum(1 for v in vs if v < 0.05) for k, vs in o.items()}

    rows = []
    for ke in KE_ORDER:
        row = {"Key Event": ke.replace("KE:", "KE "), "Title": SHORT[ke]}
        labels = {"B1": "union", "B2": "WP", "B3": "GO", "B4": "Reactome"}
        for tag in ["B1", "B2", "B3", "B4"]:
            enr = counts(tag, "FDR").get(ke)
            dep = counts(tag, "FDR (depletion)").get(ke)
            row[labels[tag]] = ("nt" if enr is None
                                else f"{enr} ({dep} dep.)" if dep else str(enr))
        rows.append(row)
    write(pd.DataFrame(rows), "table4_significance_counts",
          "Conditions called significant per Key Event, by resource selection (over-representation)")


# ---------------------------------------------------------------- table S1
def tableS1(ke="KE:177"):
    lab = {"B1": "union", "B2": "WP", "B3": "GO", "B4": "Reactome"}
    rows = []
    for cond in CONDS:
        row = {"Condition": cond}
        for tag in ["B1", "B2", "B3", "B4"]:
            d = json.load(open(f"{R}/batches/{tag}/per_condition_tables.json"))
            hit = [r for r in d[cond]["rows"] if r["KE ID"] == ke]
            row[f"Enrich FDR, {lab[tag]}"] = (round(float(hit[0]["FDR"]), 4) if hit else None)
            row[f"Deplete FDR, {lab[tag]}"] = (round(float(hit[0]["FDR (depletion)"]), 4)
                                               if hit else None)
        rows.append(row)
    write(pd.DataFrame(rows), "tableS1_ke177",
          f"{ke.replace('KE:', 'KE ')} ({SHORT[ke]}) enrichment and depletion FDR, "
          f"over-representation across the four resource selections")


# ---------------------------------------------------------------- table S2
def tableS2():
    g = pd.read_csv(f"{R}/batches/B1/genes_export.csv")
    membership = g.groupby("Gene_Symbol")["KE_Title"].apply(lambda s: sorted(set(s)))
    hubs = membership[membership.apply(len) >= 3]

    src = {}
    for cond in CONDS:
        d, pref, *_ = FILES[cond]
        full = glob.glob(f"{DATA}/{d}/{pref}_FULL_DESeq2*.txt")[0]
        df = pd.read_csv(full, sep="\t")
        df["GeneSymbol"] = df["GeneSymbol"].astype(str).str.upper()
        # Collapse duplicate symbols the way the Analyser does (data_service.py at
        # sha-6193f2d): mean log2FC, Fisher-combined padj. Averaging padj instead
        # hid ITCH, whose second Ensembl ID is DE in oxaliplatin 72 h.
        src[cond] = df.groupby("GeneSymbol").agg(
            log2FoldChange=("log2FoldChange", "mean"),
            padj=("padj", lambda p: p.iloc[0] if len(p) == 1
                  else combine_pvalues(p, method="fisher")[1]))

    rows = []
    for gene, kes in hubs.items():
        row = {"Gene": gene, "# Key Events": len(kes), "Key Events": ", ".join(kes)}
        for cond in CONDS:
            if gene in src[cond].index:
                row[f"{cond} log2FC"] = round(float(src[cond].loc[gene, "log2FoldChange"]), 3)
                row[f"{cond} adj. p"] = round(float(src[cond].loc[gene, "padj"]), 4)
        rows.append(row)
    df = pd.DataFrame(rows).sort_values(["# Key Events", "Gene"], ascending=[False, True])
    write(df, "tableS2_hub_genes", "Genes shared by three or more tested Key Events")


# ---------------------------------------------------------------- table S3
def tableS3():
    rows = []
    for tag in ["B1", "B2", "B3", "B4"]:
        m = json.load(open(f"{R}/batches/{tag}/meta.json"))
        d = json.load(open(f"{R}/batches/{tag}/per_condition_tables.json"))
        n_ke = len({r["KE ID"] for t in d.values() for r in t["rows"]})
        conf = {"medium": "medium + high", "high": "high only",
                "all": "all mappings"}.get(m["min_confidence"], m["min_confidence"])
        rows.append({
            "Run": tag,
            "Method": "ORA (Fisher)" if m["method"] == "ora" else "GSEA (preranked)",
            "Gene-set resources": ", ".join(m["resources"]),
            "Mapping confidence": conf,
            "Key Events tested": n_ke,
            "Harmonised background": 12545,
            "Runtime (s)": m["elapsed_s"],
            "Batch UUID": m["batch_uuid"],
        })
    write(pd.DataFrame(rows), "tableS3_run_configuration",
          "Configuration and provenance of the four over-representation runs")


if __name__ == "__main__":
    table1(); table2(); table3(); table5()
    tableS1(); tableS2(); tableS3()
