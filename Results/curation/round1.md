# AOP 472 — KE mapping re-evaluation, all three resources

**Date: 2026-07-22.** Written **before** any re-run of the case study. Every verdict below is
argued from the Key Event's own definition and the resource's content only; no enrichment result
was consulted. This ordering is the evidence that curation was not tuned to the outcome.

Gene counts are the Builder's own resolved counts (image `main-6517522`). WikiPathways counts were resolved independently through
the WikiPathways SPARQL endpoint; the three already-mapped pathways cross-check exactly against
`Results/verification/` (WP254 87, WP453 32, WP530 26), which validates the route.

> **Mappings are KE-scoped, not AOP-scoped.** KE 1097 is used by 5 AOPs and KE 177 by 42. Every
> verdict below is argued from the KE's definition alone. Nothing here is chosen because it suits
> AOP 472.

---

## Finding that governs everything below: GO gene sets are not propagated

The Builder's GO annotation index holds **direct annotations only**, with no `is_a`/`part_of`
closure. Parent terms therefore resolve to *smaller* sets than their children, which cannot
happen under the GO true-path rule:

| Term | Genes |
|---|---|
| `GO:0006915` apoptotic process | 667 |
| `GO:0012501` programmed cell death — its parent | 35 |
| `GO:0008219` cell death — its grandparent | 7 |

Only 16 of the 667 apoptotic-process genes appear in the parent set. Filed as
[builder #208](https://github.com/marvinm2/molAOP-builder/issues/208), and fixed before round 2.

**Consequence for this curation:** the semantically correct general term is currently penalised.
For a Key Event titled "Increase, Cell death", the faithful GO term is `GO:0008219` — which
resolves to 7 genes and is effectively untestable. Two verdicts below (KE 1825 GO, and partly
KE 1097 GO) are therefore *provisional on #208* and flagged as such rather than quietly
resolved by picking an over-specific term.

Reactome shows the same pattern from a different cause: `R-HSA-168256` (Immune System) and
`R-HSA-1280215` (Cytokine Signaling) both resolve to 0 genes, because their genes sit in
sub-pathways that are not aggregated. Avoid top-level Reactome containers.

---

## Summary of proposed changes

**All decisions taken 2026-07-22, before any re-run.** Seven additions, no removals — so the
Propose-Change deletion flow is not needed.

| # | KE | Resource | Verdict | Mapping | Genes | Confidence |
|---|---|---|---|---|---|---|
| 1 | 149 | GO | **ADD** | `GO:0006954` inflammatory response | 406 | high |
| 2 | 149 | Reactome | **ADD** | `R-HSA-622312` Inflammasomes | 25 | medium |
| 3 | 149 | Reactome | **ADD** | `R-HSA-449147` Signaling by Interleukins | 451 | medium |
| 4 | 1194 | GO | **ADD** | `GO:0006974` DNA damage response | 578 | high |
| 5 | 1097 | Reactome | **ADD** | `R-HSA-5218859` Regulated Necrosis | 61 | high |
| 6 | 1115 | Reactome | **ADD** | `R-HSA-3299685` Detoxification of Reactive Oxygen Species | 37 | high |
| 7 | 1825 | GO | **ADD (provisional on #208)** | `GO:0012501` programmed cell death | 35 | medium |

Explicitly decided **against**, and why:

| KE | Resource | Candidate | Decision |
|---|---|---|---|
| 177 | GO | `GO:0007005` mitochondrion organization | **Keep.** The GO slot takes the neutral process; direction lives in PATO. |
| 177 | WikiPathways | `WP5507` (5 genes) | **Keep.** Resolves correctly since analyser #79; small but legitimate. |
| 1097 | WikiPathways | `WP4313` Ferroptosis (64) | **Declined.** A subtype standing in for the general event, and its appeal leans on platinum/AKI literature — i.e. on this case study rather than on the Key Event. The Reactome addition already makes the KE testable. |
| 149 | WikiPathways | `WP3929` Chemokine signaling (165) | **Not added.** KE 149 gains 882 genes from GO + Reactome; a third resource is unnecessary. |
| 373, 759 | all | — | **Remain unmapped**, searches on record. |

Net effect: both resource gaps on KE 149 close, KE 1194 gains GO, KE 1115 gains Reactome, and
**KE 1097 becomes testable for the first time**.

Note that no mapping was chosen to make a Key Event testable where the biology did not support
it — `R-HSA-109581` Apoptosis (168) would have rescued KE 1097 numerically and was rejected as
the wrong cell-death mode, and `WP4313` was declined despite being well-populated.

---

## KE 373 — Formation, Pro-mutagenic DNA Adducts (MIE) · KEEP UNMAPPED

AmiGO returned eight candidates, none of which is the event: `GO:0071919` G-quadruplex DNA
formation, `GO:0001325` formation of extrachromosomal circular DNA, `GO:0042138` meiotic DNA
double-strand break formation. The ranker matched on "formation … DNA", not on adduct chemistry.

GO does not model covalent chemical adduct formation as a biological process — it is a chemical
modification event, not something a gene set performs. There is no honest transcriptomic gene
set for the MIE.

**Verdict: remains unmapped across all three resources, now with the search on record** so it
reads as a tested decision rather than an untried one.

## KE 1194 — Increase, DNA damage · ADD GO

- **Keep** `R-HSA-5693565` (61) and `WP707` DNA damage response (69).
- **Add `GO:0006974` DNA damage response — 578 genes.**

Note honestly what this term is: the KE names a *state* (the amount of damage), while GO models
the cellular *response* to it. `GO:0006974` is a proxy. It is the right proxy — transcriptomics
cannot measure adduct burden, only the response it provokes — and it is the top neutral process
candidate from AmiGO. Rejected: `GO:0006281` DNA repair (430) is one arm of the response, not
the event; `GO:0000077` DNA damage checkpoint signaling (41) is narrower still.

Assessment: relationship `responsive`, basis `known`, specificity `includes`, coverage
`keysteps`, confidence `high`.

Caveat to carry forward: at 578 genes this is the largest single addition proposed, and it will
dominate KE 1194's union with WP707 and Reactome. Large sets lose specificity — worth watching,
not a reason to reject.

## KE 177 — Increase, Mitochondrial dysfunction · GO REMOVAL IS A JUDGEMENT CALL

Currently `GO:0007005` mitochondrion organization (87), `R-HSA-204174` (15), and five
WikiPathways: WP4324 Mitochondrial complex I assembly (56), WP78 TCA cycle (18), WP623
Oxidative phosphorylation (61), WP5241 and WP5507 (neither in the Builder's 803-pathway corpus).

`GO:0007005` is defined as *"the assembly, arrangement of constituent parts, or disassembly of a
mitochondrion; includes mitochondrial morphogenesis and distribution, and replication of the
mitochondrial genome"*. That is mitochondrial **biogenesis and dynamics** — a normal, healthy
process. It is not dysfunction, and a cell with elevated mitochondrion organization is not
thereby dysfunctional.

AmiGO's eight candidates confirm GO has no term for the phenotype: mitochondrial translation,
transcription, transport, fusion, fission, depolarization, protein quality control, ribosome
assembly — all specific normal processes. The closest to dysfunction, `GO:0051882` mitochondrial
depolarization, resolves to **2 genes**. The `amigo-ke-go-mapping` skill names mitochondrial
dysfunction explicitly as the archetype of a phenotype GO does not model, and prescribes leaving
the Process slot empty rather than forcing a term.

**Verdict: KEEP `GO:0007005`** (decided 2026-07-22).

The reasoning above mistakes what the GO slot is for. In the KE biological-event triple the GO
term fills the **Process** slot and is meant to be the *neutral process* — the thing whose
overlap with the expression data is measured. Direction and qualifier ("increase",
"dysfunction") belong to the **PATO Action** slot, not to the GO term. `GO:0007005` mitochondrion
organization is exactly the neutral process whose perturbation constitutes mitochondrial
dysfunction; selecting the process and letting the Action carry the rest is the intended
behaviour, not a loose approximation.

This is the same principle that resolves the state-versus-response proxies noted for KE 1194
(`GO:0006974`) and KE 1392 (`GO:0006979`): in each case the GO term names the process whose gene
overlap is being tested, and the KE's directional wording is carried outside GO.

It also distinguishes this mapping from the deleted `GO:0140053` (mitochondrial *gene
expression*), which was removed not for directionality but because it names a different process
— transcription and translation of the mitochondrial genome — rather than the organisation and
integrity of the organelle.

Recorded as specificity `includes`, confidence `medium`, so the rationale is in the mapping and
the next curator does not re-litigate it.

**Also review: `WP5507`** contributes 5 genes and is absent from the Builder's own pathway corpus.
Assess whether it earns its place; deferred pending its title, which the corpus cannot supply.

## KE 1115 — Increase, Reactive oxygen species · ADD Reactome

- **Keep** `GO:0072593` reactive oxygen species metabolic process (22). Correct and neutral.
  Rejected `GO:1903409` ROS biosynthetic process (5) — narrower and leans directional
  (production), and direction belongs in PATO. Note the 22 will grow substantially once #208
  lands, since children such as `GO:0034614` (36) are currently excluded.
- **Keep** `WP5477` Molecular pathway for oxidative stress (49).
- **Add `R-HSA-3299685` Detoxification of Reactive Oxygen Species — 37 genes.** Closes the
  Reactome gap with a precisely-named pathway.

Assessment: relationship `responsive`, basis `known`, specificity `specific`, coverage
`keysteps`, confidence `high`.

Redundancy note: `WP5477` already serves both KE 1115 and KE 1392, so those two KEs share genes
by construction. Not wrong — oxidative stress and ROS are adjacent — but their enrichment results
are not independent and should not be read as mutual corroboration.

## KE 1392 — Increase, Oxidative Stress · KEEP ALL

`GO:0006979` response to oxidative stress (150), `R-HSA-9818027` (20), `WP408` Oxidative stress
response (33), `WP5477` (49). The GO term is the standard neutral choice and AmiGO's top
non-directional candidate. Same state-versus-response proxy as KE 1194, equally defensible.

No change proposed.

## KE 1825 — Increase, Cell death · ADD GO, PROVISIONAL ON #208

- **Keep** `R-HSA-5633008` (44) and the four WikiPathways: WP1772 Apoptosis modulation and
  signaling (94), WP254 Apoptosis (87), WP4923 Autophagy (30), WP2513 Nanoparticle triggered
  regulated necrosis (12).
- **Add `GO:0012501` programmed cell death — 35 genes**, provisionally.

The KE title is generic, so the faithful term is `GO:0008219` cell death — AmiGO's top candidate
and an exact label match. It resolves to **7 genes** today purely because of #208, which makes it
useless in practice. `GO:0006915` apoptotic process (667) is well-populated but is *narrower than
the KE*: apoptosis is one mode of cell death, and this KE deliberately spans several — its
WikiPathways set already includes autophagy and regulated necrosis.

`GO:0012501` is the compromise: faithful to "programmed" cell death, broader than apoptosis
alone, and testable at 35 genes.

**Revisit once #208 lands** — at that point `GO:0008219` propagates properly and becomes the
correct answer, and this mapping should be replaced. Recorded here so that revisit is a scheduled
step rather than a rediscovery.

## KE 149 — Increase, Inflammation · ADD GO AND Reactome (biggest gain)

Currently the thinnest tested Key Event in the AOP: only WP453 Inflammatory response pathway (32)
and WP530 Cytokines and inflammatory response (26).

- **Add `GO:0006954` inflammatory response — 406 genes.** Exact label match, directionally
  neutral, AmiGO's top candidate with the highest object-anchored score in the whole batch.
  Assessment: relationship `responsive`,
  basis `known`, specificity `specific`, coverage `complete`, confidence `high`.
- **Add `R-HSA-622312` Inflammasomes — 25 genes.** Closes the Reactome gap with a specific,
  mechanistically apt pathway. Assessment: relationship `responsive`, basis `known`, specificity
  `specific`, coverage `keysteps`, confidence `medium` — inflammasome activation is one route into
  inflammation, not the whole event.
  - Considered and **not** recommended: `R-HSA-449147` Signaling by Interleukins (451). Large and
    broad; much of it is immune-cell signalling with limited meaning in a pure proximal-tubule
    epithelial culture. Available if you prefer breadth over specificity.
- **Optional: `WP3929` Chemokine signaling (165)** — a third WikiPathways set, well populated and
  clearly inflammation-adjacent. `WP4478` LTF danger signal response (19) is a weaker fit.

## KE 1097 — Occurrence, renal proximal tubular necrosis · THE RESCUE

The only Key Event that cannot currently be tested: `GO:0097300` programmed necrotic cell death
resolves to **5 genes**, of which 3 were measured — below `MIN_KE_GENES = 5`. No Reactome, no
WikiPathways.

- **Keep `GO:0097300`.** It is semantically precise — AmiGO's top candidate for "necrotic cell
  death" — and should not be swapped for something larger merely to clear the threshold. Its
  small size is a GO annotation fact, compounded by #208.
- **Add `R-HSA-5218859` Regulated Necrosis — 61 genes.** This is the decisive addition. It names
  the event directly, is well populated, and makes the KE testable without inflating it.
  Considered: `R-HSA-5213460` RIPK1-mediated regulated necrosis (34) is a subtype — narrower than
  the KE; `R-HSA-5620971` Pyroptosis (27) likewise. `R-HSA-109581` Apoptosis (168) is the **wrong
  cell-death mode** and must not be used here. Assessment: relationship `responsive`, basis
  `known`, specificity `specific`, coverage `keysteps`, confidence `high`.
- **Optional: `WP4313` Ferroptosis (64).** Ferroptosis is a regulated-necrosis subtype with a
  strong literature in acute kidney injury and platinum nephrotoxicity. Defensible at the KE
  level, but it is a *subtype* standing in for the general event — confidence `medium`, and
  arguably a case of AOP-472-flavoured reasoning creeping in. Recommend deciding this one
  explicitly rather than by default.

Deliberately **not** proposed: any kidney-development pathway. AmiGO's ranked candidates for this
KE were all renal development and transport terms (`GO:0097254` renal tubular secretion,
`GO:0061275` mesonephric proximal tubule development), because the ranker anchored on "renal
proximal tubular" rather than on "necrosis". They describe the tissue, not the event. `WP5052`
Nephrogenesis and `WP5236` Markers of kidney cell lineage fail for the same reason.

## KE 759 — Increased, Kidney Failure (AO) · KEEP UNMAPPED

All eight AmiGO candidates are kidney *development* terms: `GO:0060993` kidney morphogenesis,
`GO:0001822` kidney development, `GO:0061440` kidney vasculature development. None models organ
failure, which is a clinical outcome rather than a biological process.

**Verdict: remains unmapped, now with the search on record.** This and KE 373 are the concrete
instance of the Methods claim that Key Events without defensible gene-set coverage stay unmapped
rather than being attached to something merely adjacent.

---

## Review outcome (2026-07-22)

All five questions resolved. Decisions are recorded in the summary table above.

1. **KE 177 GO** — keep. The GO slot takes the neutral process, direction goes to PATO.
2. **KE 1825 GO** — `GO:0012501` now, revisit when #208 lands and `GO:0008219` becomes usable.
3. **KE 1097 WikiPathways** — declined; do not add Ferroptosis.
4. **KE 149 Reactome** — add both `R-HSA-622312` and `R-HSA-449147`.
5. **KE 177 `WP5507`** — keep as-is.
