# Provenance

## Reference state

| Item | Value |
|---|---|
| Retrieval of AOP 472 topology and KE mappings | 2026-07-23T11:07:07+02:00 (`Results/reference-freeze/freeze-retrieved.txt`) |
| AOP 472 topology | Retrieved by the Analyser from the AOP-Wiki RDF endpoint at analysis time: 9 Key Events, 8 Key Event Relationships, linear |
| molAOP Analyser | `ghcr.io/marvinm2/molaop-analyser:sha-6193f2d` |
| molAOP Builder | `ghcr.io/marvinm2/molaop-builder:main-2297b5d` |
| WikiPathways | 2026-05-10 |
| Gene Ontology | 2026-01-23 |
| Reactome | v96 |
| Curation round | 3. MIE (KE 373) and AO (KE 759) unmapped by design; seven Key Events tested |

The source releases are the Builder instance's recorded versions at the time of the freeze. The
GMT headers in `Results/reference-freeze/` carry the export revision and a source-file
fingerprint for each resource.

## Analyser parameters (all runs)

| Parameter | Value |
|---|---|
| AOP | `AOP:472` |
| Method | Over-representation (Fisher's exact test, Benjamini–Hochberg over the Key Events tested in the run) |
| Minimum mapping confidence | medium (medium + high; AOP 472 has no low-confidence mappings) |
| Gene identifier column | `GeneSymbol` (HGNC symbols) |
| Fold-change column / threshold | `log2FoldChange`, \|log2FC\| ≥ 0 |
| p-value column / threshold | `padj`, ≤ 0.01 |
| Duplicate symbols | mean log2FC, Fisher-combined padj |
| Background | distinct gene symbols measured in the uploaded tables: harmonised across conditions in batch runs (12 545 genes), per condition in single runs (12 914–13 237) |

## Runs

| Run | Resources | Batch UUID |
|---|---|---|
| B1 | WikiPathways + GO BP + Reactome | `13db0449-80f8-42ef-be20-d010f7c7bf89` |
| B2 | WikiPathways | `6c5f8cea-f681-47a0-9c59-0833be656ced` |
| B3 | GO Biological Process | `05cfde01-90f9-4681-bc4e-20aaf60ca1c7` |
| B4 | Reactome | `aabf849a-2486-4372-8bfd-a3b013a4b6a8` |

`Results/singles/` holds the nine single-condition runs over all three resources, with the same
parameters except `min_confidence=all`. That is equivalent here, because AOP 472 has no
low-confidence mappings.

## Verification

`Results/verification/recompute_ora.py` re-derives every Key Event × condition result from the
DESeq2 tables and the frozen GMTs without calling the Analyser. `compare_ora.py` compares the two
across B1–B4: 7 Key Events × 9 conditions × 4 runs = 252 cells, with no disagreements. See
`Results/verification/VERIFICATION.md`.
