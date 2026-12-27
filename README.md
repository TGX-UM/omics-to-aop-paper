# omics-to-aop-paper

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25690880.svg)](https://doi.org/10.5281/zenodo.25690880)

Analysis code, frozen inputs from the molAOP Builder, and derived results for the AOP 472 case study in:

> Lodhi S, Boereboom F, Barnes DA, Caiment F, de Kok T, Jennen D, Martens M. *A web-based workflow
> linking transcriptomics to adverse outcome pathways for mechanistic toxicology: a case study of
> platinum-induced kidney toxicity.* (in preparation)

The study maps per-condition differential expression from human proximal tubule cells (ciPTEC)
exposed to cisplatin, carboplatin or oxaliplatin (24, 48 and 72 h; nine contrasts) onto the Key
Events of [AOP 472](https://aopwiki.org/aops/472) ("DNA adduct formation leading to kidney
failure"). It does so with the [molAOP Builder](https://molaop-builder.vhp4safety.nl) (curated
KE-to-gene-set mappings) and the [molAOP Analyser](https://molaop-analyser.vhp4safety.nl)
(over-representation per Key Event).

All results use the KE mappings as they stood on **2026-07-23**. Tool versions, source releases,
parameters and run identifiers are in `PROVENANCE.md`. The live services have changed since, so
`run_batches.py` and `run_singles.py` will not return exactly the reported numbers. The tables and
figures are built from the saved outputs.

## Layout

| Path | Contents |
|---|---|
| `Results/reference-freeze/` | The KE mappings (JSON, per KE and resource) and GMT exports exactly as retrieved from the Builder on 2026-07-23 |
| `Results/batches/B1`–`B4` | Analyser batch runs over the nine conditions: B1 all three resources combined, B2 WikiPathways, B3 GO Biological Process, B4 Reactome. Result tables (`per_condition_tables.json`), CSV exports, and `meta.json` with run parameters and the batch UUID |
| `Results/singles/` | Result tables of the single-condition Analyser runs over all three resources. GSEA is included, but the paper reports over-representation only |
| `Results/tables/` | Manuscript Tables 1–4 and S1–S3 (`make_tables.py`) |
| `Results/figures/` | Scripts that draw Figures 1–5 and S1 from the saved results |
| `Results/verification/` | Independent re-computation of the Analyser's over-representation results from the raw tables and the frozen GMTs, and its comparison against the tool (`VERIFICATION.md`) |
| `Results/curation/` | Rationale for the KE mapping choices in curation rounds 1–3 |
| `Results/run_batches.py`, `run_singles.py`, `extract_condition_tables.py` | Scripts that ran the Analyser and extracted its result tables |

Supplementary Figures S3–S11 were exported from the molAOP Analyser's own network and heatmap views
and are not regenerated here.

## Input data (not included)

The differential-expression tables are not redistributed here. The Analyser's
`genes_export.csv` files do hold gene-level values for genes mapped to Key Events. The raw RNA-seq
data are in BioStudies under [S-ONTX72](https://www.ebi.ac.uk/biostudies/studies/S-ONTX72) (cisplatin),
[S-ONTX73](https://www.ebi.ac.uk/biostudies/studies/S-ONTX73) (carboplatin) and
[S-ONTX74](https://www.ebi.ac.uk/biostudies/studies/S-ONTX74) (oxaliplatin). They were processed
with R-ODAF/DESeq2 as described by Barnes et al. (2026), *Toxicology* 525, 154477,
doi:[10.1016/j.tox.2026.154477](https://doi.org/10.1016/j.tox.2026.154477).

Scripts that read the gene-level tables expect them at
`Data/SendDataMarvin_PostUpdate/<Compound>/<Compound>_<24|48|72>/`, with the file names listed
in `Results/batches/B1/meta.json` (`upload_row_counts`). Everything under `Data/` is ignored by
git.

## Reproducing

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

# needs only the frozen outputs in Results/
python Results/figures/fig1_aop_coverage.py     # likewise fig2–fig5, figS1_genesets.py
python Results/verification/compare_ora.py      # tool vs independent ORA: 252 cells

# additionally need the input tables under Data/
python Results/verification/recompute_ora.py    # independent ORA from the raw tables
python Results/tables/make_tables.py            # Tables 1–4, S1–S3
```

## Related records

- This repository: doi:[10.5281/zenodo.25690880](https://doi.org/10.5281/zenodo.25690880) (all versions), doi:[10.5281/zenodo.25690881](https://doi.org/10.5281/zenodo.25690881) (v1.0.0)
- molAOP Builder software: doi:[10.5281/zenodo.21914244](https://doi.org/10.5281/zenodo.21914244)
- molAOP Analyser software: doi:[10.5281/zenodo.21914317](https://doi.org/10.5281/zenodo.21914317)
- Curated KE → WikiPathways / GO / Reactome mappings: doi:[10.5281/zenodo.20184643](https://doi.org/10.5281/zenodo.20184643)
- AOP 472 development: Barnes et al. (2025), *Toxicology* 515, 154162, doi:[10.1016/j.tox.2025.154162](https://doi.org/10.1016/j.tox.2025.154162)

## Funding

This work was supported by the Virtual Human Platform for Safety Assessment project (VHP4Safety, NWA
1292.19.272), funded by the Netherlands Research Council (NWO), and by the ONTOX project, funded by
the European Union's Horizon 2020 programme (grant agreement No. 963845).

## Licence

Code is released under the MIT licence (`LICENSE`). Data, tables, figures and other results are
released under CC BY 4.0 (`LICENSE-DATA`).
