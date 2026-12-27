**KE 177 (Mitochondrial dysfunction) enrichment and depletion FDR, over-representation across the four resource selections**

Analyser `sha-6193f2d`, Builder `main-2297b5d`; AOP 472 topology and gene sets retrieved 2026-07-23. Enrichment is by over-representation (Fisher's exact test) at the medium+high confidence threshold, which for this AOP retains every mapping (no low-confidence mappings exist for AOP 472). Runs B1-B4 are the multi-source union and the three sources in isolation. FDRs are Benjamini-Hochberg over the Key Events tested in that run.

| Condition       |   Enrich FDR, union |   Deplete FDR, union |   Enrich FDR, WP |   Deplete FDR, WP |   Enrich FDR, GO |   Deplete FDR, GO |   Enrich FDR, Reactome |   Deplete FDR, Reactome |
|:----------------|--------------------:|---------------------:|-----------------:|------------------:|-----------------:|------------------:|-----------------------:|------------------------:|
| Carboplatin 24h |              0.9931 |               0.1083 |           0.9928 |            0.307  |           0.9966 |            0.5415 |                 0.9944 |                  0.168  |
| Carboplatin 48h |              1      |               0.0001 |           0.9997 |            0.0069 |           0.9993 |            0.0097 |                 0.9998 |                  0.0036 |
| Carboplatin 72h |              0.9999 |               0.0009 |           1      |            0.0007 |           0.9946 |            0.0564 |                 0.9994 |                  0.0078 |
| Cisplatin 24h   |              0.9974 |               0.033  |           0.9951 |            0.11   |           0.9494 |            0.5548 |                 0.9989 |                  0.0235 |
| Cisplatin 48h   |              0.9714 |               0.32   |           0.9181 |            1      |           0.9127 |            0.7998 |                 0.9982 |                  0.1286 |
| Cisplatin 72h   |              0.9868 |               0.2026 |           1      |            0.5388 |           0.9469 |            0.7567 |                 1      |                  0.3596 |
| Oxaliplatin 24h |              0.9986 |               0.0162 |           0.9894 |            0.1694 |           0.98   |            0.2203 |                 0.9987 |                  0.0221 |
| Oxaliplatin 48h |              0.7887 |               0.9982 |           0.8917 |            0.8944 |           0.6689 |            0.9993 |                 0.9625 |                  0.9454 |
| Oxaliplatin 72h |              0.9643 |               0.517  |           0.895  |            0.7125 |           0.8286 |            0.9703 |                 0.9766 |                  0.2826 |
