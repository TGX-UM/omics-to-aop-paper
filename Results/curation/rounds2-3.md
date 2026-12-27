# Candidate re-curation, round 2 — KE 149, KE 1194, KE 1825

**Written 2026-07-22 (evening), before any re-run.** Nothing here has been submitted. As in round 1,
this record exists so that the decisions can be shown to precede the analysis that tests them.

---

> ## OUTCOME — two of the three proposals were WITHDRAWN as size-biased
>
> Reviewed the same evening by the curator (M. Martens), who asked whether the round was biased toward small gene sets
> and pointed out that inflammation is a general process, so a large gene set may be the most correct.
> Both challenges were upheld. **The test applied: would the swap still be proposed if the two
> candidates' sizes were reversed?**
>
> | Proposal | Verdict |
> |---|---|
> | KE 1194 `GO:0006974` → `GO:0042770` | **WITHDRAWN.** Fails the reversal test. `GO:0006281` DNA repair is a descendant of `GO:0006974` but **not** of `GO:0042770` (verified against QuickGO), so the swap would drop the entire DNA-repair branch — absent from the Builder corpus only because it exceeds the 500-gene ceiling, i.e. most of `GO:0006974`'s 791 genes. Repair is the most relevant transcriptional manifestation of increased DNA damage. This is the same "narrower term excludes part of the event" error rejected for the other two KEs, applied inconsistently because shrinking this one happened to be possible. |
> | KE 149 Reactome `R-HSA-449147` → `R-HSA-9020702` | **WITHDRAWN.** Internally inconsistent: this document argues KE 149 should keep `GO:0006954` (512) *because inflammation is a broad process*, then proposes replacing a broad Reactome pathway on the same Key Event for being broad. The compositional objection to "Signaling by Interleukins" (it spans IL-2/IL-7/IL-15 lymphocyte homeostasis) is real but argues for *supplementing*, not replacing. |
> | KE 1825 `GO:0012501` → `GO:0008219` | **STANDS.** Pure faithfulness, and it makes the set *larger* (885 → 891), so it cannot be size-driven. |
>
> **The audit eliminated every size-reducing proposal in the round.** The surviving conclusion is
> stronger than the one this document originally reached: the dilution seen for KE 149 and KE 1825
> cannot be fixed by re-curation, because the broad sets are the correct sets. Reduced GSEA
> significance for a broad Key Event is the genuine cost of asking a broad question — a Discussion
> finding, not a curation defect.
>
> Net remaining action: one six-gene change on KE 1825. **No re-run warranted.**

---

## Why this round exists

Not because the results got less significant. That reasoning would be circular, and it is explicitly
ruled out below.

The reason is that **molAOP-builder #208 changed what an already-approved mapping means, without
re-review**. Before the fix, a GO term resolved only to its directly-annotated genes; now it resolves
over the full `is_a`/`part_of` closure. `GO:0012501` was approved when the Builder displayed 35
genes and now denotes 885. That decision was not made — it was overwritten.

The bug also biased round-1 curation *systematically upward* in the ontology. Specific child terms
resolved to too few genes to clear `MIN_KE_GENES`, so the only testable choices were generic parents.
Terms that were unusable a week ago are now viable — `GO:0000077` (92), `GO:0042770` (136),
`GO:0097193` (143), `GO:0002526` (64). Round-1 picks are optimised for a regime that no longer exists.

Re-reviewing them is restoring a decision, not tuning one.

## Blinding protocol

- Candidates judged on **KE semantics and propagated set size only**. No candidate was evaluated
  against the expression data, and no per-candidate enrichment was computed.
- The trigger for looking at these three KEs was an outcome-dependent observation (their ORA odds
  ratios sit near 1.0). **That is recorded as the trigger, not as a criterion.** The selection among
  candidates below does not use it.
- **KE-scoped, not AOP-scoped.** KE 149 is used in 9 AOPs, KE 1194 in 14, KE 1825 in 12 — including
  forestomach tumours, lung fibrosis, cholestatic liver injury and breast cancer. Every mapping must
  stand on the Key Event's own definition.
  - *This immediately killed one idea of my own.* I had suggested a term like `GO:0071222` (cellular
    response to lipopolysaccharide) on the grounds that ciPTEC is a proximal-tubule epithelial line
    and epithelial "inflammation" is really cytokine production. That is AOP-472 reasoning applied to
    a Key Event shared by nine AOPs, and it is exactly the error the constraint forbids. Discarded.
- GO candidates cross-checked against **AmiGO2/GOlr**, not only the Builder's corpus, per project
  convention. Sizes are the Builder's propagated counts, since those are what the Analyser consumes.
- Reactome candidate sizes taken from the Reactome ContentService, validated against the Builder GMT
  on the two current mappings (`R-HSA-449147` 451, `R-HSA-622312` 25 — exact match both).

---

## The headline finding: breadth is intrinsic to two of these three Key Events

The premise worth testing was "shrink the gene sets". It only survives for one of the three.

| KE | Can the GO set be made smaller *without losing faithfulness*? |
|---|---|
| KE 1194 DNA damage | **Yes** — 791 → 136 or 92, on genuinely co-equal terms |
| KE 149 Inflammation | **No** — every narrower term adds a qualifier the KE does not have |
| KE 1825 Cell death | **No** — the faithful term is 891; the concept itself is broad |

A generically-titled Key Event has a broad gene set because the *event* is broad. For KE 149 and
KE 1825 the honest conclusion is that the large set is correct and the dilution is a real cost of
asking a broad question, not a curation defect to be engineered away. That is a Discussion point, not
a curation action.

---

## KE 149 — "Increase, Inflammation" (9 AOPs)

### GO — recommendation: **KEEP `GO:0006954`, no change**

Current: `GO:0006954` inflammatory response, 512 genes, high confidence.

AmiGO2 independently returns `GO:0006954` as its suggested term — exact label match, `process`
relationship, object-anchored. The round-1 pick is the right one and is confirmed by a second source.

Narrower co-equal terms exist but each fails on faithfulness:

| Candidate | Genes | Why rejected |
|---|---|---|
| `GO:0002526` acute inflammatory response | 64 | Adds a temporal qualifier the KE does not state. KE 149 serves AOPs on lung fibrosis and cholestatic liver injury, which are chronic. Restricting to acute would be wrong for most of its AOPs. |
| `GO:0002544` chronic inflammatory response | 10 | Mirror-image problem, and below a sensible testability margin. |
| `GO:0070269` pyroptotic inflammatory response | 32 | A specific death-linked mechanism, not inflammation generally. |
| `GO:0019221` cytokine-mediated signaling pathway | 388 | A *different process* — signalling, not the inflammatory response. Barely smaller anyway. |
| `GO:0050727` regulation of inflammatory response | 380 | `regulation` proxy, not the event. |

**There is no smaller faithful term.** Choosing one to reduce the gene set would be selecting a less
correct term to obtain a better statistic. Keep as is.

### Reactome — recommendation: **replace `R-HSA-449147`, keep `R-HSA-622312`**

Current: `R-HSA-449147` Signaling by Interleukins (451) + `R-HSA-622312` Inflammasomes (25).

`R-HSA-622312` **Inflammasomes (25)** — keep. Precisely on-target and small.

`R-HSA-449147` **Signaling by Interleukins (451)** — replace. This is the semantic objection, made
without reference to its performance: it is a *signalling superfamily*, a direct child of "Cytokine
Signaling in Immune system" (841), and it spans IL-2 / IL-7 / IL-15 lymphocyte growth and survival
signalling that is not inflammation in any sense the Key Event means. It is a taxonomic bucket, not a
biological event.

Proposed replacements, both specific and canonical for the inflammatory axis:

| Candidate | Genes | Rationale |
|---|---|---|
| `R-HSA-9020702` Interleukin-1 signaling | 102 | IL-1 is the defining inflammatory cytokine axis and the one coupled to the inflammasome mapping already held. Primary proposal. |
| `R-HSA-168898` Toll-like Receptor Cascades | 174 | Canonical innate inflammatory signalling; complements IL-1 rather than duplicating it. Secondary — add only if a second pathway is wanted. |

Considered and rejected: `R-HSA-1280215` Cytokine Signaling in Immune system (841) — strictly worse,
broader than the term being replaced. `R-HSA-448424` Interleukin-17 signaling (72) — IL-17 is
lymphocyte-driven and narrower than the KE. `R-HSA-380108` Chemokine receptors bind chemokines (57) —
leukocyte recruitment, one facet only.

Proposed assessment for `R-HSA-9020702`: step1 `causative`, step2 `known`, step3 `specific`,
step4 `keysteps`, confidence `high`.

---

## KE 1194 — "Increase, DNA damage" (14 AOPs)

### GO — recommendation: **replace `GO:0006974` with `GO:0042770`**

Current: `GO:0006974` DNA damage response, 791 genes, high confidence.

This is the one Key Event where a smaller *and* more faithful term genuinely exists.

`GO:0006974`'s own definition is the problem: *"Any process that results in a change in state or
activity of a cell (in terms of movement, secretion, enzyme production, gene expression, etc.) as a
result of a stimulus indicating damage to its DNA."* That is "anything downstream of DNA damage",
which is why it closes over 791 genes. It is faithful in the sense of being about DNA damage, but it
is not a description of an event — it is a description of a category.

| Candidate | Genes | AmiGO relationship | Assessment |
|---|---|---|---|
| `GO:0042770` signal transduction in response to DNA damage | **136** | `response`, object-anchored | **Primary.** "A cascade of processes induced by the detection of DNA damage within a cell" — the transcriptionally-measurable consequence of damage having occurred, which is what an omics readout of this KE can actually observe. |
| `GO:0000077` DNA damage checkpoint signaling | 92 | `process`, co-equal | **Alternative.** More specific still, and a `process` rather than a `response` proxy. Slightly narrower than the KE: checkpoint signalling is one branch of the damage response. |
| `GO:0000075` cell cycle checkpoint signaling | 148 | — | Rejected: not object-anchored to DNA damage; includes spindle checkpoints. |
| `GO:0006301` DNA damage tolerance | 36 | `process`, AmiGO's top suggestion | Rejected: lesion *bypass* during replication is a specific coping mechanism, not the damage event. AmiGO ranks it first on string similarity; it is the wrong biology. |
| `GO:0044773` mitotic DNA damage checkpoint signaling | 64 | — | Rejected: mitosis-restricted. |

Per the standing rule that the GO slot takes the neutral process and PATO carries direction, a
`response`-tagged term is acceptable in the Process slot — this is the same basis on which
`GO:0006979` (response to oxidative stress) serves KE 1392.

**Judgement call to review:** `GO:0042770` (136) versus `GO:0000077` (92). I lean to `GO:0042770`
because checkpoint signalling is a proper subset of the damage response and the KE is not
checkpoint-specific. Worth your view — this is the least clear-cut decision in the round.

Proposed assessment for `GO:0042770`: connection_type `describes`, step1 `responsive`, step2 `known`,
step3 `specific`, step4 `keysteps`, confidence `high`.

### Reactome and WikiPathways — no change

`R-HSA-5693565` (61) and `WP707` (69) are both specific and appropriately sized.

---

## KE 1825 — "Increase, Cell death" (12 AOPs)

### GO — recommendation: **replace `GO:0012501` with `GO:0008219`, accepting no size reduction**

Current: `GO:0012501` programmed cell death, 885 genes, medium confidence.

AmiGO2 returns `GO:0008219` **cell death** as its suggested term — exact label match to a
generically-titled Key Event. `GO:0012501` "programmed cell death" is a *child* that excludes
non-programmed death, an exclusion the Key Event does not make. KE 1825 sits immediately upstream of
KE 1097 (tubular *necrosis*) in AOP 472, so excluding non-programmed death is actively wrong here,
and KE 1825 serves 12 AOPs covering apoptosis, necrosis and autophagic death alike.

`GO:0012501` was never chosen on its merits: it was picked in round 1 as a testable compromise
because `GO:0008219` resolved to 7 genes under the propagation bug. With that fixed the terms are
**885 and 891 genes** — the compromise costs nothing and the faithful term is available.

**This does not make the set smaller, and no faithful option does.** Narrower candidates all restrict
the mode of death:

| Candidate | Genes | Why rejected |
|---|---|---|
| `GO:0097193` intrinsic apoptotic signaling pathway | 143 | Excludes necrosis, pyroptosis, autophagic death. Attractive on size alone, which is precisely the wrong reason. |
| `GO:0006915` apoptotic process | 842 | Same exclusion, no size benefit. |
| `GO:0097300` programmed necrotic cell death | 19 | This is **KE 1097's** term. Using it here would conflate two adjacent Key Events. |

So KE 1825 is intrinsically broad, and its specific complement is already present: four curated
WikiPathways pathways totalling 139 measured genes. Reporting per-resource, which the workflow
already does, is the mitigation — not a narrower GO term.

Proposed assessment for `GO:0008219`: connection_type `describes`, step1 `causative`, step2 `known`,
step3 `specific`, step4 `complete`, confidence `high`.

Requires deleting `GO:0012501` via the Propose-Change flow, then adding `GO:0008219`.

---

## Summary of proposed changes

| # | KE | Resource | Action | From | To | Genes |
|---|---|---|---|---|---|---|
| 1 | 149 | Reactome | replace | `R-HSA-449147` (451) | `R-HSA-9020702` Interleukin-1 signaling | 102 |
| 2 | 149 | Reactome | *optional add* | – | `R-HSA-168898` Toll-like Receptor Cascades | 174 |
| 3 | 1194 | GO | replace | `GO:0006974` (791) | `GO:0042770` signal transduction in response to DNA damage | 136 |
| 4 | 1825 | GO | replace | `GO:0012501` (885) | `GO:0008219` cell death | 891 |

**No change proposed** to KE 149's GO mapping, to KE 1194's Reactome or WikiPathways mappings, or to
any of KE 1825's WikiPathways mappings.

Net effect on measured gene sets, predicted from the propagated counts alone: KE 1194 falls sharply,
KE 149 falls modestly, KE 1825 is unchanged in size but becomes semantically correct.

---

# Round 3 — additive proposals (2026-07-22, after the withdrawal above)

The curator approved the KE 1825 switch and asked whether other mappings should be **added** (not
replaced) to any Key Event. Same blinding protocol: semantics and set size only, no candidate
evaluated against the data.

Reactome is hierarchical, so every candidate was checked for a subset relationship with what is
already mapped — an addition that is a subset of an existing mapping changes nothing.

| Candidate | vs current mapping | Genes added to the union |
|---|---|---|
| `R-HSA-9020702` IL-1 signalling → KE 149 | **complete subset** of `R-HSA-449147` | **0** |
| `R-HSA-73894` DNA Repair → KE 1194 | current `R-HSA-5693565` is a **complete subset** of it | +285 within Reactome |
| `R-HSA-611105` Respiratory electron transport → KE 177 | **disjoint** from `R-HSA-204174` (overlap 0) | +159 |

## Ranked proposals

**1. KE 1194 — add `R-HSA-73894` "DNA Repair" (346 genes).** Strongest case. The current Reactome
mapping, `R-HSA-5693565`, covers only *recruitment and ATM-mediated phosphorylation at double-strand
breaks* (61 genes) — one step of one repair branch. Nucleotide excision, base excision and mismatch
repair are entirely absent. For a Key Event titled "Increase, DNA damage" and used in 14 AOPs, the
Reactome representation should not be DSB-restricted. The existing mapping is a complete subset, so
this subsumes rather than conflicts with it.

*Nuance worth stating:* `GO:0006281` DNA repair is already a descendant of `GO:0006974`, so most of
these genes are probably in the union already. The gain is mainly to the **Reactome-only** view,
which is what makes per-resource comparison meaningful. That is a legitimate reason to add.

**2. KE 177 — add `R-HSA-611105` "Respiratory electron transport" (159 genes).** The current Reactome
mapping is `R-HSA-204174`, regulation of the PDH complex (15 genes) — a metabolic control step, not
mitochondrial dysfunction. The electron transport chain is the canonical locus of the event. Verified
disjoint from the current mapping, and not a descendant of `GO:0007005` (mitochondrion *organization*
is assembly and distribution, not respiration), so these are genuinely new genes to the union.

Optional second: `R-HSA-1592230` Mitochondrial biogenesis (95), which complements `GO:0007005`.

**3. KE 1097 — add `WP4313` "Ferroptosis".** The only tested Key Event with no WikiPathways mapping,
so this closes the last resource gap in the AOP. Ferroptosis is iron-dependent regulated necrosis and
sits within "programmed necrotic cell death". Confidence `medium` rather than `high`: ferroptosis is
one mode among several, and KE 1097 is tissue-level.

*Gene count unconfirmed* — neither the Builder nor the WikiPathways endpoints I tried return a size
for an unmapped candidate. Check before submitting.

Also considered: `WP2513` "Nanoparticle triggered regulated necrosis", already mapped to KE 1825.
Mechanistically it fits KE 1097 at least as well. **Not proposed**, because mapping one pathway to two
adjacent Key Events directly couples them, and the Results already note that 82 genes belong to three
or more tested KEs — Key Event calls in a linear AOP are not statistically independent, and
deliberately adding a shared pathway makes that worse.

**4. KE 149 — add `R-HSA-9020702` "Interleukin-1 signalling" (102).** Approved, but **numerically a
no-op**: it is a complete subset of `R-HSA-449147`, so the gene set does not change by one gene. Worth
doing only as an explicit record of which interleukin axis carries the Key Event. It will not move any
result and should not be described as improving coverage.

## Not proposed, and why

- **KE 1115 and KE 1392** — well covered in all three resources. `WP5477` already serves both, so
  further additions would deepen the shared-gene coupling between adjacent Key Events for no coverage
  gain.
- **KE 373 (MIE) and KE 759 (AO)** — unmapped by design; unchanged.
- **More WikiPathways for KE 177 (5) or KE 1825 (4)** — already the best-covered KEs.
- **`R-HSA-1280215` Cytokine Signaling in Immune system (841)** for KE 149 — strictly broader than
  what is already mapped, adds a large immune-cell-centric block for no gain.

## The cost, stated up front

These additions grow KE 177 substantially and KE 1194 modestly. By the principle established above
that is acceptable *if the mappings are correct*, and reduced GSEA sensitivity is not an argument
against them. But two consequences should be anticipated rather than discovered:

1. **KE 1194's union may approach the Analyser's `max_size=1000` GSEA ceiling** (currently 753). A
   gene set crossing it is dropped from GSEA silently. Check the resulting size before re-running.
2. GSEA significance for KE 177 and KE 1194 will probably fall further. That is the expected cost of
   breadth and should be reported as such.

---

## What has to be true afterwards

If these changes are made, the honest framing in the manuscript is **not** "we tuned the mappings
until the results improved". It is that the propagation fix invalidated the size information the
round-1 decisions were made on, and the decisions were re-taken against corrected information, blind,
and recorded before the run. If the re-run makes any of these Key Events *less* significant, that
stands as the result.

Two decisions to confirm before anything is submitted:

1. `GO:0042770` (136) or `GO:0000077` (92) for KE 1194.
2. Whether to add `R-HSA-168898` alongside `R-HSA-9020702` for KE 149, or keep a single Reactome
   pathway plus the inflammasome mapping.
