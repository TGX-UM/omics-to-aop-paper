**Configuration and provenance of the four over-representation runs**

Analyser `sha-6193f2d`, Builder `main-2297b5d`; AOP 472 topology and gene sets retrieved 2026-07-23. Enrichment is by over-representation (Fisher's exact test) at the medium+high confidence threshold, which for this AOP retains every mapping (no low-confidence mappings exist for AOP 472). Runs B1-B4 are the multi-source union and the three sources in isolation. FDRs are Benjamini-Hochberg over the Key Events tested in that run.

| Run   | Method       | Gene-set resources            | Mapping confidence   |   Key Events tested |   Harmonised background |   Runtime (s) | Batch UUID                           |
|:------|:-------------|:------------------------------|:---------------------|--------------------:|------------------------:|--------------:|:-------------------------------------|
| B1    | ORA (Fisher) | WikiPathways, GO_BP, Reactome | medium + high        |                   7 |                   12545 |          36   | 13db0449-80f8-42ef-be20-d010f7c7bf89 |
| B2    | ORA (Fisher) | WikiPathways                  | medium + high        |                   7 |                   12545 |          36.2 | 6c5f8cea-f681-47a0-9c59-0833be656ced |
| B3    | ORA (Fisher) | GO_BP                         | medium + high        |                   7 |                   12545 |          36   | 05cfde01-90f9-4681-bc4e-20aaf60ca1c7 |
| B4    | ORA (Fisher) | Reactome                      | medium + high        |                   7 |                   12545 |          36   | aabf849a-2486-4372-8bfd-a3b013a4b6a8 |
