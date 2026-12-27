# Independent verification: Analyser `sha-6193f2d`, Builder `main-2297b5d`, curation round 3

Everything here is recomputed **outside the tool**, from three sources: the nine DESeq2 result tables
(not included; see the top-level README), the frozen KE→resource mappings in `../reference-freeze/`,
and the WikiPathways gene membership from the Builder GMT (`ke-wp-fetched.gmt`). No script in this
directory calls the Analyser.

| Script | Output |
|---|---|
| `recompute_ora.py` | `recomputed_ora.json`, `recomputed_meta.json` |
| `compare_ora.py` | `ora_disagreements.json` (empty list = full agreement) |
| `duplicates.py` | `duplicates.json`, plus the sensitivity deltas printed to stdout |

## 1. Over-representation reproduces exactly

**252 Key Event × condition cells across B1–B4 (7 tested KEs × 9 conditions × 4 resource
selections). Zero disagreements.**

Each cell was recomputed with Fisher's exact test in both tails and Benjamini–Hochberg correction
over the Key Events tested in the run. It was then compared to full double precision on measured
gene count, overlap, both contingency-table margins, the enrichment FDR and the depletion FDR.
`ora_disagreements.json` is an empty list.

## 2. Duplicate gene symbols

There are 21–24 duplicated HGNC symbols per condition and 25 across the union. The extra two,
`CKMT1B` and `PRODH`, appear only in carboplatin 72 h. The Analyser collapses each duplicate by
averaging log2FC and combining the p-values with Fisher's method. That is anti-conservative: it
assumes independence and is applied to already-adjusted p-values.

Three duplicated symbols, `BOLA2`, `ITCH` and `PRODH`, fall inside an AOP 472 gene set. B1 was
recomputed under three alternative collapse rules (minimum p, maximum p, median p). The maximum
|ΔFDR| is 0.120, and no significance call changes. The independence assumption changes no Key
Event call. The symbol lists are in `duplicates.json`.

## 3. Background construction

The batch runs use a harmonised background of **12 545 genes**. The single-condition runs use
per-condition backgrounds of 12 914–13 237 genes, which match the tool's reported values in all
nine runs. Each background equals the number of distinct uppercase gene symbols after discarding
rows without a symbol (858–1027 rows per file, 6.2–7.2 %). Per-condition detail is in
`recomputed_meta.json`.
