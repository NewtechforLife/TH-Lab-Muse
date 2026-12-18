# Experimental Proposal: Testing Two Computational Hypotheses

## Ozanimod as a candidate AMPK activator and netarsudil as a candidate BCL-xL inhibitor

**Date:** 2026-12-18
**Status:** Hypothesis-stage proposal. Neither compound is a validated
activator/inhibitor of the proposed target, and neither is a drug
candidate for aging. This document is written so that a laboratory can
run a small, decisive first test and stop cheaply if the answer is no.

---

## 한국어 요약

계산으로 찾은 가설 두 개를 실험실이 바로 시험할 수 있게 정리한
제안서입니다.

- **오자니모드 → AMPK 활성화 가설:** 정제 AMPK 효소 활성 측정부터
  합니다. 양성 대조군은 화합물 991과 A-769662입니다. 통과 기준은
  재현 가능한 농도-반응, EC50 10 µM 이하, 최대 활성화 2배 이상으로
  잡았습니다. 다만 승인 용량에서 혈중 농도가 매우 낮아(총농도 약
  0.6 nM), µM 수준에서만 작용하면 승인 약물 그대로의 재활용은
  어렵고, 가치는 골격 정보에 그친다는 점을 명시했습니다.
- **네타르수딜 → BCL-xL 저해 가설:** BH3 결합 경쟁 측정(TR-FRET
  키트)으로 시작합니다. 양성 대조군은 A-1155463과 나비토클락스입니다.
  통과 기준은 Ki/IC50 1 µM 이하, 이후 노화세포 선택성 3배 이상,
  혈소판 독성 창 확인 순입니다. 점안 제형이라 전신 도달이 안 되므로,
  양성이 나와도 신규 전신 제형 없이는 치료로 이어지지 않습니다.
- **부록 대안** 랄테그라비르(AMPK)와 독사조신(BCL-xL)은 같은 판에
  저비용으로 함께 넣을 것을 권합니다. 장벽이 없는 경구 약물이라,
  모체가 탈락해도 대안이 남을 수 있기 때문입니다.
- **비용:** 1단계(두 표적 생화학 시험)는 공개 가격 기준 시약비 약
  3,000–5,000달러 수준으로 추정합니다(인건비·장비 제외, 일부 항목은
  추정 표시). 음성이면 가설을 폐기하는 조건을 단계마다 적었습니다.

---

## 1. Background and hypotheses

### 1.1 Where these hypotheses come from

We docked ~1,195 approved drugs against five aging-related targets
(NAMPT, mTOR, AMPK, BCL-xL, SIRT1), then applied seed robustness,
conformer consistency, MM-GBSA rescoring, decoy enrichment,
cross-structure docking, property-residual ranking (removing the
molecular-weight/logP component of the score), protonation-state
re-docking at pH 7.4, and interaction-fingerprint comparison against
known ligands. A critical audit then demoted one former headline
candidate (SRT1720) and weakened the evidence for the two that remain.
Full reports are in this repository (`reports/`).

The two headline hypotheses are:

1. **Ozanimod activates AMPK** via the ADaM allosteric site
   (the site bound by compound 991 and A-769662).
2. **Netarsudil inhibits BCL-xL** by occupying the BH3-binding groove.

Appendix alternatives from a scaffold-hopping search (different
skeleton, no barrier activity known): **raltegravir** (AMPK) and
**doxazosin** (BCL-xL). We recommend including both in the first
assay plates; the marginal cost is one compound each, and they are
oral drugs without the headline compounds' barriers.

### 1.2 Computational evidence, honestly stated

**Ozanimod / AMPK**

- Expansion screen rank 8 of 1,242; property-residual rank 7.
- Seed robustness 5/5 single binding mode; conformer dominant mode
  7/10; cross-structure docking (6C9H, 6B1U) preserved ordering
  991 > ozanimod > SRT1720.
- Decoy comparison: stronger than all 78 property-matched decoys
  (top ~1.3%).
- Interaction fingerprint: reproduces 10/13 core contacts shared by
  991 and A-769662; missing some β-subunit carbohydrate-binding-module
  contacts, so the pose is ADaM-like but not identical to 991.
- MM-GBSA ordering ozanimod > SRT1720 held across repeats, but
  absolute MM-GBSA values in this project vary by up to
  5.3 kcal/mol on identical inputs, so only the ordering is usable.
- Weakening evidence: at the pH 7.4 protonation state the docking
  score weakens by ~0.8 kcal/mol (−9.21 vs −10.01 neutral), widening
  the gap to 991. An independent ligand-based model (ChEMBL activity
  fingerprint random forest) does **not** support ozanimod
  (probability 0.11, max similarity to known activators 0.21, decoy
  level) — although that model also misses known novel-scaffold
  activators (PF-739 scored 0.00), so it is absence of support, not
  refutation.
- No literature report of ozanimod activating AMPK was found.

**Netarsudil / BCL-xL**

- Expansion screen rank 4 of 1,241; property-residual rank 3.
- Seed and conformer tests both single-mode (contact Jaccard 1.00);
  protonation-state pose essentially identical, score −12.35 to
  −12.40; cross-structure docking (4TUH) preserved ordering.
- Interaction fingerprint: 19/22 core BH3-groove contacts, but no
  Arg139 hydrogen-bond-like contact (the polar anchor used by
  A-1155463), so groove occupancy is plausible while the anchoring
  chemistry differs.
- Weakening evidence: netarsudil also ranks high on AMPK (residual
  rank 16, full 13/13 activator fingerprint), so target specificity
  is in doubt — it may be a generally "sticky" docking compound.
  The independent ligand-based model gives no support (probability
  0.05, ~46th percentile of approved drugs), the largest
  docking-vs-independent disagreement among our candidates.
- No literature report of netarsudil binding BCL-xL was found.

**Shared limitations.** Docking predicts binding poses, not function:
ADaM-site binding does not guarantee AMPK activation, and BH3-groove
binding does not guarantee senolytic activity. Most "validation" steps
reuse the same scoring function family, so they are robustness checks,
not independent evidence. Scores correlate across targets
(ρ 0.57–0.90), i.e. part of every ranking reflects molecule size and
lipophilicity rather than target specificity. Molecular dynamics was
not run (CPU limit). All candidates are hypothesis-stage.

### 1.3 Exposure reality check (why pass criteria are tiered)

**Ozanimod** is approved at 0.92 mg once daily. Steady-state plasma
Cmax of parent ozanimod is 0.244 ng/mL (≈0.6 nM total; ~98.2% protein
bound, so free concentration is on the order of 10 pM), and of the
major active metabolite CC112273 is 6.98 ng/mL (FDA label). Its known
pharmacology is potent: S1P1 EC50 ≈ 0.16 nM. Therefore:

- If AMPK activation appears only at µM concentrations, it cannot be
  engaged at the approved dose. The result would still be useful as
  scaffold information, but not as drug repurposing.
- A translationally interesting result requires potency in the
  low-nM range or below, or activity of the metabolite CC112273.
  We recommend testing CC112273 as well if it can be obtained.

**Netarsudil** is an eye drop (0.02%). After bilateral dosing for
8 days, plasma netarsudil was below the 0.100 ng/mL quantification
limit in all 18 healthy subjects (FDA label). Systemic BCL-xL
inhibition is therefore impossible with the approved formulation;
a positive result would require a new systemic formulation and would
still face on-target platelet toxicity (platelet lifespan is set by
BCL-xL). The value of a positive result is a new BH3-groove chemotype
with known human ocular safety, not a ready senolytic.

---

## 2. Experimental design

General rules for both arms: 10-point half-log dose–response,
technical triplicates, two independent runs on different days,
DMSO ≤0.5% (biochemical) / ≤0.1% (cellular) matched vehicle,
pre-registered pass/fail criteria below, and reporting of negative
results. Compounds: research-grade material, identity/purity by
supplier CoA (≥98%), single lot per compound where possible.

### 2.1 Ozanimod (and raltegravir) → AMPK

**Stage A1 — purified enzyme activity (decisive, low cost).**

- Enzyme: recombinant human AMPK α1β1γ1 heterotrimer, Thr172
  phosphorylated (the docking receptor 4CFE lacks pThr172; ADaM
  activator effects interact with phosphorylation state, so state it
  and, if feasible, run ± AMP to separate allosteric activation from
  protection against dephosphorylation).
- Readout: phosphorylation of a peptide substrate (e.g. AMARA/SAMS)
  via ADP-Glo, Kinase-Glo, or radiometric assay — laboratory's
  standard format.
- Compounds: ozanimod, raltegravir, CC112273 if obtainable.
  Range 1 nM–100 µM (covers both the exposure-relevant nM zone and
  the falsification µM zone). Check solubility/aggregation at the
  top concentrations (e.g. ±0.01% Triton X-100 counter-screen;
  steep Hill slopes >2 suggest aggregation).
- Positive controls: compound 991 (reported biochemical EC50 in the
  low-nM range; Kd ~0.06 µM for β1 complexes) and A-769662
  (EC50 ~0.8 µM, β1-selective). AMP as mechanistic reference.
- Negative controls: vehicle; a structurally unrelated approved drug
  from our screen that ranked low on AMPK (laboratory's choice);
  heat-inactivated enzyme or no-ATP blank.
- **Pass:** reproducible dose–response in both runs with
  EC50 ≤10 µM and maximal activation ≥2-fold over vehicle, not
  abolished by detergent.
- **Strong pass (translationally relevant):** EC50 ≤100 nM, or
  CC112273 active at ≤100 nM.
- **Fail / stop:** no activation up to 100 µM, or activation only
  with aggregation signatures. The hypothesis is then retired.

**Stage A2 — cellular target engagement (only if A1 passes).**

- Cells: a line with measurable AMPK signaling (e.g. HepG2 or
  HEK293; primary hepatocytes if available).
- Readouts: p-ACC (Ser79) and p-AMPK Thr172 by immunoblot or
  plate-based immunoassay, 0.5–4 h exposure, range bracketing the
  A1 EC50 (and including 0.1–10 nM to test exposure relevance).
- Controls: 991 and A-769662 positive; AICAR optional mechanistic
  reference; AMPK α1/α2 knockdown or knockout line to test
  on-target dependence; cytotoxicity counter-readout (ATP content).
- **Pass:** dose-dependent p-ACC increase ≥2-fold at non-cytotoxic
  concentrations, abolished or strongly reduced by AMPK loss.
- **Fail / stop:** p-ACC changes only at cytotoxic concentrations,
  or unchanged by AMPK loss (off-target/stress response).

**Stage A3 — separating AMPK activity from S1P activity.**

Ozanimod's S1P1 potency (EC50 ≈0.16 nM) is ~4–5 orders of magnitude
below any plausible AMPK EC50, so in any lymphocyte-containing system
S1P effects will dominate. Separation strategies:

- Use S1P1-low/negative cells for A2, and confirm S1P1 expression.
- Include a structurally distinct S1P modulator (e.g. fingolimod-P)
  as a control: if it reproduces the p-ACC signal, the signal is
  S1P-driven, not AMPK-direct.
- If A1 is positive but potency is µM, do not pursue ozanimod itself;
  the follow-up is medicinal chemistry (remove S1P pharmacophore) or
  the raltegravir arm, which has no known S1P activity.
- Raltegravir note: its enol ionization means the actual dominant
  species at pH 7.4 may differ from the docked form; a negative A1
  result for raltegravir should be interpreted with that caveat.

### 2.2 Netarsudil (and doxazosin) → BCL-xL

**Stage B1 — BH3 displacement binding (decisive, low cost).**

- Assay: fluorescence-polarization or TR-FRET competition between
  recombinant human BCL-xL and a labeled BH3 peptide (BIM/Bak).
  A commercial BCL-XL TR-FRET kit exists (BPS Bioscience #50223,
  listed from $630 for 96 reactions at time of writing).
- Compounds: netarsudil, doxazosin. Range 1 nM–100 µM.
  Aggregation counter-screen as in A1 (BH3-groove assays are
  aggregation-prone).
- Positive controls: A-1155463 (Ki <0.01 nM reported; expect
  assay-floor potency) and navitoclax (Ki ≤1 nM for BCL-xL/BCL-2).
  Venetoclax as BCL-2-selective comparator.
- Counter-screen (same plate layout): BCL-2 (and MCL-1 if available)
  to measure selectivity, since our docking did not reproduce
  BCL-2/BCL-xL selectivity for venetoclax.
- **Pass:** reproducible competition with Ki/IC50 ≤1 µM for BCL-xL,
  detergent-insensitive.
- **Fail / stop:** no displacement up to 100 µM, or
  detergent-sensitive signal. Hypothesis retired.

**Stage B2 — senescent-cell selectivity (only if B1 passes).**

- Model: human fibroblasts (IMR-90 or WI-38), senescence induced by
  irradiation or replicative exhaustion, with proliferating
  same-line controls; confirm senescence (SA-β-gal, p16/p21).
  A second cell type (e.g. HUVEC) if the first is positive, since
  navitoclax senolysis is cell-type restricted.
- Treatment: 24–72 h, range bracketing B1 potency
  (published navitoclax senolytic protocols cluster ~0.5–2.5 µM).
- Readouts: viability (ATP), apoptosis (caspase-3/7, Annexin V),
  senescent-cell fraction before/after.
- Controls: navitoclax and A-1155463 positive; venetoclax comparator;
  vehicle.
- **Pass:** senescent-cell killing with selectivity index
  (EC50 non-senescent / EC50 senescent) ≥3, apoptosis-confirmed.
- **Fail / stop:** equal killing of proliferating cells (general
  cytotoxicity), or no killing at ≤10× B1 Ki.

**Stage B3 — platelet liability window (only if B2 passes).**

- Human platelets (or platelet-rich plasma): viability/apoptosis
  markers after compound exposure vs navitoclax/A-1155463.
- **Pass:** platelet EC50 at least ~10× the senescent-cell EC50
  (a window navitoclax does not have).
- **Fail:** platelet toxicity at or below senolytic concentrations —
  expected for a true BCL-xL inhibitor; this does not refute binding,
  but it ends any systemic-senolytic rationale without targeted
  delivery (e.g. PROTAC/galactose-conjugation strategies in the
  literature).
- Doxazosin note: α1-blockade (hypotension/fall risk) is its known
  barrier; a B1/B2 pass would still need that weighed. Its reported
  Bcl-xL down-regulation in prostate cells (25 µM, expression-level,
  not direct binding) means cellular effects without B1 binding
  should not be read as BH3-mimetic activity.

---

## 3. Staged plan, cost and time estimates

Costs are reagent list prices found in public catalogs in
December 2026, excluding labor, equipment, shipping, and taxes.
Items marked *(estimate)* were not verified against a live catalog
page and must be quoted before budgeting.

| Stage | Content | Key reagents (public list price) | Est. reagent cost | Est. duration |
|---|---|---|---|---|
| A1 | AMPK enzyme dose–response, 2–3 compounds + controls | Ozanimod 5 mg $197 (Selleck); raltegravir 5 mg ~$147–169 (Selleck/Fisher); recombinant AMPK α1β1γ1 ~$1,065–1,744 (Abcam/Thermo); 991, A-769662 *(estimate $150–300 each)*; ADP/Kinase-Glo kit *(estimate $300–600)* | ~$2,000–3,200 | 1–2 weeks incl. procurement |
| B1 | BCL-xL (+BCL-2) BH3 displacement | Netarsudil 2HCl from $197 (Selleck); doxazosin *(estimate <$100)*; BCL-XL TR-FRET kit $630/96 rxn (BPS #50223); BCL-2 kit from $670 (BPS #50222); A-1155463, navitoclax, venetoclax *(estimate $150–300 each)* | ~$1,800–2,600 | 1–2 weeks |
| A2 | Cellular p-ACC ± AMPK loss | Antibodies/immunoassay, cell culture *(estimate $1,500–4,000)* | — | 3–6 weeks |
| B2 | Senescent vs proliferating selectivity | Cell culture, senescence induction, viability/apoptosis kits *(estimate $2,000–5,000)* | — | 4–8 weeks (senescence induction is rate-limiting) |
| B3 | Platelet window | Donor platelets, flow cytometry *(estimate $1,000–3,000)* | — | 2–4 weeks |

**Stage 1 total (A1+B1): roughly $3,800–5,800 in reagents** and can
run in parallel. If outsourced to a CRO, expect assay setup plus
per-compound dose–response fees on top *(estimate: several thousand
USD per assay; obtain quotes)*.

**Stop rules.** Each stage gates the next: A2 only on A1 pass, B2
only on B1 pass, B3 only on B2 pass. A Stage-1 failure in both arms
ends the project at Stage-1 cost. Do not proceed to animal work on
the basis of these hypotheses without, at minimum, A1+A2 or B1+B2
passes and a formulation/exposure plan addressing §1.3.

---

## 4. Safety and regulatory notes

- All compounds are for laboratory research use only; this proposal
  does not suggest human use. Ozanimod and netarsudil are approved
  drugs for other indications; off-label or aging use is not
  supported by any evidence here.
- Ozanimod: S1P modulator — lymphocyte sequestration, infection and
  PML risk, bradycardia, liver injury in clinical use. In vitro,
  treat as a potent immunomodulator; standard chemical hygiene.
- Netarsudil: ROCK inhibitor; ocular formulation only. Systemic
  safety of netarsudil itself is essentially uncharacterized because
  plasma exposure from eye drops is below quantification.
- Raltegravir: HIV integrase inhibitor, generally well tolerated
  clinically; doxazosin: α1 blocker, hypotension risk in vivo.
- A-1155463/navitoclax: BCL-xL inhibition causes platelet apoptosis;
  handle as cytotoxic BH3 mimetics. Navitoclax clinical development
  was limited by thrombocytopenia.
- Cell work: standard BSL-1/2 practice per institution; human
  platelets require donor consent/ethics approval per local rules.
- No animal experiments are proposed in Stages A1–B3.

---

## 5. Interpretation guide

**If A1 passes at µM potency:** ozanimod can activate AMPK in vitro
but not at approved-dose exposure. Value = a new ADaM-site chemotype
whose S1P activity must be engineered out; do not claim repurposing.
**If A1 passes at ≤100 nM (or CC112273 does):** genuinely surprising
and worth A2 plus exposure modeling. **If A1 fails:** the AMPK
hypothesis for ozanimod is retired; raltegravir's result stands or
falls on its own. A negative result also calibrates our docking
pipeline's false-positive rate and should be published with the
positive controls' data.

**If B1 passes:** netarsudil is a real BH3-groove ligand; B2 decides
whether that means senolysis, B3 whether any systemic window exists.
Given the formulation barrier, the realistic value is chemotype
information for BCL-xL inhibitor design. **If B1 fails:** hypothesis
retired, consistent with the independent model's lack of support and
the cross-target "stickiness" concern.

**Either way**, Stage 1 converts two computational hypotheses into
measured facts for a few thousand dollars. That conversion — including
clean negative results that stop further spending — is the value of
this proposal. Nothing here should be read as evidence that either
compound slows aging.

---

## References (verified during preparation)

1. FDA ZEPOSIA (ozanimod) prescribing information — dose 0.92 mg/day;
   steady-state Cmax ozanimod 0.244 ng/mL, CC112273 6.98 ng/mL;
   protein binding 98.2%/99.8%.
   https://www.accessdata.fda.gov/drugsatfda_docs/nda/2020/209899Orig1s000lbl.pdf
2. FDA RHOPRESSA (netarsudil 0.02%) prescribing information — plasma
   netarsudil below 0.100 ng/mL LLOQ after 8 days bilateral dosing.
   https://www.accessdata.fda.gov/drugsatfda_docs/label/2017/208254lbl.pdf
3. Ozanimod S1P1 potency EC50 ≈0.16 nM (cAMP), 0.41 nM (GTPγS);
   review: https://pmc.ncbi.nlm.nih.gov/articles/PMC6430570/
4. Compound 991 / A-769662 ADaM-site pharmacology: 991 Kd ~0.06 µM
   (β1 complexes), activation folds and A-769662 Kd ~0.4–0.5 µM,
   EC50 ~0.8 µM (α1β1γ1) as compiled in
   https://spj-science-org.aaas-stag.literatumonline.com/doi/10.1016/j.csbj.2021.05.056
   and Hardie, Science 2017,
   https://discovery.dundee.ac.uk/ws/files/17980776/Hardie_Science_2017_AAM.pdf
5. A-1155463 BCL-xL Ki <0.01 nM, BCL-2 Ki 80 nM, BCL-W 19 nM,
   MCL-1 >440 nM (vendor-compiled from primary literature):
   https://www.selleckchem.com/products/netarsudil-ar-13324.html
   (netarsudil ROCK Ki 0.2–10.3 nM, same source family);
   A-1155463 values via https://Selleck.Uk/subunits/Bcl-xL_Bcl-2_selpan.html
6. Navitoclax senolytic concentration range (~0.5–2.5 µM in vitro
   protocols) and on-target platelet toxicity:
   https://www.adooq.com/knowledge-base/navitoclax-abt-263-bcl-2-inhibitor-guide
7. Reagent list prices (December 2026 catalogs): ozanimod 5 mg $197,
   netarsudil from $197 — https://www.selleckchem.com/products/ozanimod-rpc1063.html ,
   https://www.selleckchem.com/products/netarsudil-ar-13324.html ;
   raltegravir 5 mg $169.05 —
   https://www.fishersci.com/shop/products/raltegravir-mk-0518-99/506150 ;
   BCL-XL TR-FRET kit $630, BCL-2 kit from $670 —
   https://bpsbioscience.com/bcl-xl-tr-fret-assay-kit-50223 ,
   https://bpsbioscience.com/product-types/biochemical-assay-kits-by-format-type/tr-fret ;
   recombinant AMPK α1β1γ1 $1,065 (Abcam) to $1,744 (Thermo) —
   https://www.abcam.com/en-us/products/proteins-peptides/recombinant-human-ampk-alpha1-ampk-beta1-ampk-gamma1-protein-tagged-ab271362 ,
   https://www.thermofisher.com/proteins/product/Human-AMPK-A1-B1-G1-GST-Tag-His-Tag-Recombinant-Protein/PV4673

Project-internal evidence: `five_target_synthesis_20261216.md`,
`ampk_new_candidates_validation_20261214.md`,
`bclxl_mtor_new_candidates_validation_20261215.md`,
`audit_remediation_20261216.md`, `scaffold_hopping_20261217.md`,
`independent_scoring_20261217.md` (this repository, `reports/`).
