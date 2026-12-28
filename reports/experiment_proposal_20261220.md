# Experimental Proposal: Testing Computational Hypotheses

## Ozanimod as a candidate AMPK activator, netarsudil as a candidate BCL-xL inhibitor, and appendix DOT1L inhibitor candidates palonosetron and bictegravir

**Date:** 2026-12-28 (updated from 2026-12-20 version; metabolite test compounds and localization/bypass audit checks added, pass criteria unchanged)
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
  한편 사람에서 노화세포 부담을 측정할 도구가 생기기 시작했습니다.
  튀빙겐대 연구진(Cotton 등, Cell, 2026-12-18 온라인 발표, DOI 10.1016/j.cell.2026.11.032, PMID 43211633)은
  노화 관련 β-갈락토시다아제 기질 기반 PET 추적자 [18F]FPyGal을
  보고했고, 암 환자 1/2상 중간 분석에서 PET 신호가 조직학적
  노화 표지자와 유의하게 상관했습니다. 다만 확인된 것은 종양 내
  빽빽한 치료 유도 노화세포이며, 나이 들며 몸 곳곳에 드문드문
  쌓이는 노화세포 촬영은 미증명이고, 네타르수딜 가설의 검증과는
  무관합니다.
- **부록 대안** 랄테그라비르(AMPK)와 독사조신(BCL-xL)은 같은 판에
  저비용으로 함께 넣을 것을 권합니다. 장벽이 없는 경구 약물이라,
  모체가 탈락해도 대안이 남을 수 있기 때문입니다.
- **DOT1L 부록 후보 팔로노세트론·빅테그라비르 → DOT1L 저해 가설:**
  노화 되돌림(리프로그래밍) 관련 표적 DOT1L의 부록 후보입니다.
  정제 DOT1L 효소 활성 측정(H3K79 메틸화)으로 시작하고, 양성
  대조군은 피노메토스타트와 EPZ004777입니다. 통과 기준은 재현
  가능한 농도-반응과 IC50 10 µM 이하로 잡았고, 이후 세포
  H3K79me2 감소, 선택성·조혈 독성 창 확인 순입니다. 판별력
  전체 AUC 0.672(강한 저해제 기준 0.990)라 근거는 본문 가설보다
  약하며, 결합이 저해를, 저해가 되돌림을 증명하지 않습니다.
- **비용:** 1단계(세 표적 생화학 시험)는 공개 가격 기준 시약비 약
  4,900–7,500달러 수준으로 추정합니다(인건비·장비 제외, 일부 항목은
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

A later aging-reversal (rejuvenation) target round (2026-12-19)
screened DOT1L, an H3K79 methyltransferase whose inhibition was
reported to accelerate cellular reprogramming (Onder et al.,
*Nature* 2012). Two appendix-level candidates came out of that
screen: **palonosetron** and **bictegravir** as candidate DOT1L
inhibitors. They are appendix hypotheses, weaker than the two
headline ones, and are included here because a single enzyme assay
can settle them cheaply. SIRT6 and HDAC1/2 were also examined in
that round and produced no candidates (see
`five_target_synthesis_20261220.md` §7).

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
- Translational measurement context (added 2026-12-22): a tool to
  measure senescent-cell burden in humans is beginning to exist.
  Cotton et al. (University of Tübingen, *Cell*, online 2026-12-18, DOI 10.1016/j.cell.2026.11.032, PMID 43211633)
  reported [18F]FPyGal, a first-in-class PET tracer based on a
  radiofluorinated substrate of senescence-associated
  β-galactosidase; in an interim analysis of a phase I/II trial in
  cancer patients (EudraCT 2019-002846-19), PET signals correlated
  significantly with histological senescence markers and revealed
  marked intratumoral senescence heterogeneity after therapy. If
  this approach matures, a future senolytic program could in
  principle check whether senescent-cell burden actually falls in
  humans, rather than relying on indirect markers. Limits: what was
  imaged is dense, therapy-induced intratumoral senescence; imaging
  of sparse senescent cells accumulating with age across tissues is
  not demonstrated, and this is not evidence for or against
  netarsudil — it only means the eventual human readout for a
  BCL-xL senolytic hypothesis may become measurable.

**Palonosetron and bictegravir / DOT1L (appendix)**

- Protocol quality: DOT1L was the best-behaved reversal target.
  Redocking of the co-crystal inhibitor EPZ004777 (4ER3) passed the
  strict gate on 5/5 seeds (top-pose RMSD 1.06–1.21 Å). Discrimination
  of known inhibitors from property-matched decoys: overall AUC 0.672
  [0.426–0.894] when weak actives (µM–100 µM) are included, but
  0.990 [0.960–1.000] for strong inhibitors (<10 nM), 0.717 for
  intermediate, 0.083 for weak — the score tracks potency. Caveat:
  strong actives mostly share an adenosine scaffold, so discrimination
  for non-nucleoside approved drugs like these candidates is probably
  lower than 0.990.
- Screen: 1,195 of 1,200 approved drugs docked. Controls
  pinometostat (−10.374) and EPZ004777 (−10.298) would sit at the
  top ~0.17% of the library, so library compounds scoring ahead of
  them (kinase inhibitors, ergot alkaloids — excluded as sticky
  cross-target signals) are not evidence of stronger binding.
- Palonosetron: raw rank 39, property-residual rank 5, Vina −8.942,
  Vinardo −6.808, MM-GBSA −27.38; pose consistency only 3/9 (weak),
  cross-target ranks 118–805 (relatively DOT1L-specific).
- Bictegravir: raw rank 22, residual rank 17, Vina −9.264,
  Vinardo −6.053, MM-GBSA −25.47 (weakest of the candidates);
  pose consistency 8/9 (stable), cross-target ranks 14–156
  (relatively front-ranked elsewhere, a specificity concern).
- The strongest computational signal, dicoumarol (raw 15, residual 3,
  pose 9/9), is **not** proposed for testing as a repurposing
  candidate: it is a vitamin K antagonist anticoagulant with major
  bleeding risk, withdrawn from the US market. It remains an
  appendix record for scaffold information only.
- Neither palonosetron nor bictegravir has ChEMBL DOT1L activity
  data (unmeasured, not evidence of inactivity), and no literature
  report of either inhibiting DOT1L was found.
- Target barriers: DOT1L is required for hematopoiesis (conditional
  knockout mice develop pancytopenia; pinometostat's phase 1 trial
  showed frequent anemia, thrombocytopenia and neutropenia). The SAM
  pocket is shared across methyltransferases, so selectivity claims
  must be conservative; pinometostat's >37,000-fold selectivity is a
  property of its nucleoside scaffold and does not transfer to these
  candidates.

**Shared limitations.** Docking predicts binding poses, not function:
ADaM-site binding does not guarantee AMPK activation, and BH3-groove
binding does not guarantee senolytic activity. Most "validation" steps
reuse the same scoring function family, so they are robustness checks,
not independent evidence. Scores correlate across targets
(ρ 0.57–0.90), i.e. part of every ranking reflects molecule size and
lipophilicity rather than target specificity. Molecular dynamics was
not run (CPU limit). All candidates are hypothesis-stage. For DOT1L specifically: SAM-pocket binding does not prove inhibition, and DOT1L inhibition in an enzyme or cell assay does not prove aging reversal — the reprogramming link is a literature rationale, not something this proposal tests directly until Stage C3 at the earliest.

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
  CC112273 is a required test compound, not an optional extra:
  it accounts for 73% of circulating active exposure (CC1084037
  15%, parent ozanimod only 6%), and in same-batch redocking it
  scored stronger than the parent (median of 5 seeds, -9.68 vs
  -9.18 kcal/mol; headline deep validation, 2026-12-24). Testing
  the parent alone would miss the species that actually
  circulates. Caveat: CC112273 free concentration is only about
  0.039 nM, so even the strong-pass criterion EC50 <=100 nM is
  roughly 2,500x free Cmax; an approved-dose repurposing
  interpretation is therefore difficult to sustain. Tissue
  distribution is large and intracellular free concentration is
  unmeasured, so this is a caveat, not a proof of absence.

**Netarsudil** is an eye drop (0.02%). After bilateral dosing for
8 days, plasma netarsudil was below the 0.100 ng/mL quantification
limit in all 18 healthy subjects (FDA label). Systemic BCL-xL
inhibition is therefore impossible with the approved formulation;
a positive result would require a new systemic formulation and would
still face on-target platelet toxicity (platelet lifespan is set by
BCL-xL). The value of a positive result is a new BH3-groove chemotype
with known human ocular safety, not a ready senolytic.

The active metabolite AR-13503 must be tested alongside as a
metabolite control. In same-batch redocking it scored about
2.7 kcal/mol weaker than the parent (-9.73 vs -12.40 kcal/mol;
headline deep validation, 2026-12-24), suggesting a substantial
part of the docking signal comes from the ester portion that is
removed in vivo. Only a parent-vs-metabolite comparison can
decide whether the binding feature survives metabolism.

**Palonosetron** is a 5-HT3 antagonist antiemetic, approved as a
single 0.25 mg intravenous dose (and 0.5 mg oral capsules in some
markets). After a single IV dose of ~0.21 mg/70 kg, mean Cmax was
5,630 ng/L ≈ 5.6 ng/mL (≈19 nM total; ~62% protein bound, FDA
label), and dosing is intermittent, not chronic. **Bictegravir** is
an HIV integrase inhibitor taken daily as a fixed-dose combination
(50 mg); steady-state Cmax is 6.15 µg/mL (≈14 µM total) but >99% is
protein bound (FDA label), so free concentration is below ~0.14 µM.
Therefore:

- For palonosetron, any DOT1L IC50 in the µM range is far above
  approved-dose exposure; a positive result would be scaffold
  information only, and chronic dosing for aging is not supported by
  its approved use (QT prolongation and serotonin-syndrome cautions).
- For bictegravir, total plasma levels reach µM but free levels do
  not; an IC50 ≤1 µM would still need free-fraction correction
  before any exposure claim, and use outside HIV treatment is not
  proposed.

Two further checks apply to every arm before any cellular or
in-vivo interpretation (added 2026-12-28; they change no pass
criterion and no hypothesis status). **Localization / access:**
can the compound, or its active metabolite, actually reach the
tissue, cell type and subcellular compartment where the target
acts? A correct binding pose is irrelevant if the two never meet
(formulation, distribution and compartment mismatches are the
usual failure mode; netarsudil's eye-drop formulation above is
the standing example). **Bypass signaling:** if the target is
engaged, can a parallel or compensatory pathway restore the
downstream output and nullify the effect? Where a known bypass
exists, the cellular readouts in §2 should include the bypass
node itself, so a negative cellular result can be attributed
rather than merely recorded.

---

## 2. Experimental design

General rules for all arms: 10-point half-log dose–response,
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
- Compounds: ozanimod, CC112273 (required), raltegravir.
  If CC112273 cannot be obtained, that fact must be stated as a
  limitation of the result interpretation, since it is the
  dominant circulating species.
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
- Compounds: netarsudil, AR-13503 (metabolite control),
  doxazosin. Range 1 nM–100 µM.
- Metabolite decision rule: if only the parent binds and
  AR-13503 does not, record that the ester portion is required
  for binding as scaffold information, and treat the systemic
  administration hypothesis as weakened.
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

### 2.3 Palonosetron and bictegravir → DOT1L (appendix arm)

**Stage C1 — purified enzyme activity (decisive, low cost).**

- Enzyme/assay: recombinant human DOT1L with nucleosome or histone
  H3 substrate and SAM; readout of H3K79 methylation. A commercial
  chemiluminescent kit exists (BPS Bioscience #52202, listed $790 for
  96 reactions at time of writing, including purified DOT1L,
  substrate, SAM and detection antibodies). A radiometric or
  SAH-detection format is equally acceptable — laboratory's standard.
  State the SAM concentration relative to Km, since SAM-competitive
  inhibitors (the docking pocket) shift IC50 with SAM.
- Compounds: palonosetron, bictegravir. Range 1 nM–100 µM.
  Aggregation/solubility counter-screen as in A1 (±0.01% Triton
  X-100; steep Hill slopes >2 suggest aggregation). Bictegravir
  chelates divalent metals (integrase mechanism) — include a
  Mg2+-variation control to exclude assay-format artifacts.
- Positive controls: pinometostat (EPZ-5676; reported Ki ~0.08 nM,
  SAM-competitive) and EPZ004777 (reported IC50 ~0.4 nM, the
  co-crystal ligand used for docking). Expect assay-floor potency;
  their role is to prove the assay can see DOT1L inhibition.
- Negative controls: vehicle; a low-ranked approved drug from our
  DOT1L screen (laboratory's choice); no-enzyme and no-SAM blanks.
- **Pass:** reproducible dose–response in both runs with
  IC50 ≤10 µM, detergent-insensitive, maximal inhibition ≥80%.
- **Strong pass:** IC50 ≤1 µM (still above palonosetron exposure and
  above bictegravir free levels; see §1.3 — "strong" here means
  worth cellular follow-up, not repurposing-ready).
- **Fail / stop:** no inhibition up to 100 µM, or
  detergent-sensitive signal. The DOT1L appendix hypotheses are then
  retired; this also calibrates the screen's false-positive rate.

**Stage C2 — cellular H3K79 methylation and selectivity
(only if C1 passes).**

- Cells: a line with measurable H3K79me2 (e.g. MOLM-13 or another
  MLL-rearranged leukemia line, the classic DOT1L-sensitive context;
  a non-leukemia line in parallel to check generality).
- Readouts: H3K79me2 (and H3K79me1) by immunoblot or plate
  immunoassay after 3–7 days of exposure (H3K79 methylation turns
  over slowly; short exposures will miss real inhibition), range
  bracketing the C1 IC50; viability counter-readout.
- Controls: pinometostat/EPZ004777 positive; DOT1L knockdown as
  on-target reference; a methyltransferase selectivity counter-panel
  in the biochemical format (e.g. EZH2, G9a/GLP, PRMT1, DNMT1 —
  laboratory's available panel), since SAM-pocket binders are
  selectivity-suspect.
- **Pass:** dose-dependent H3K79me2 reduction ≥50% at
  non-cytotoxic concentrations, with biochemical selectivity
  ≥10-fold over the counter-panel enzymes.
- **Fail / stop:** H3K79me2 unchanged at ≤10× C1 IC50, reduction
  only at cytotoxic concentrations, or pan-methyltransferase
  inhibition (non-selective SAM-pocket binding).

**Stage C3 — hematopoietic liability window and reprogramming
relevance (only if C2 passes).**

- Hematopoietic check: human CD34+ progenitor colony-forming assay
  (or a simpler hematopoietic cell-line viability panel) comparing
  candidate vs pinometostat, because on-target hematopoietic
  toxicity is DOT1L's known barrier (pancytopenia in conditional
  knockout; cytopenias in pinometostat's trial).
- **Pass:** progenitor toxicity EC50 at least ~10× the cellular
  H3K79me2 EC50. **Fail:** toxicity at or below effective
  concentrations — expected if inhibition is strong and sustained;
  this ends any chronic systemic rationale and leaves scaffold
  information only.
- Reprogramming relevance (optional, only with C2 pass and a
  hematopoietic window): test whether the candidate accelerates
  OSKM reprogramming in a standard reporter system, with
  pinometostat as comparator. This is the first stage that touches
  the aging-reversal rationale at all; a negative here does not
  refute DOT1L inhibition, and a positive does not prove rejuvenation
  in any organism.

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
| C1 | DOT1L enzyme dose–response, 2 compounds + controls | DOT1L chemiluminescent kit $790/96 rxn (BPS #52202); pinometostat 5 mg $70 (MedChemExpress); EPZ004777 5 mg $95–197 (MedChemExpress/Selleck); palonosetron, bictegravir *(estimate $100–300 each)* | ~$1,100–1,700 | 1–2 weeks incl. procurement |
| C2 | Cellular H3K79me2 + selectivity panel | Antibodies/immunoassay, cell culture, counter-panel enzymes *(estimate $2,000–5,000)* | — | 3–6 weeks (slow H3K79 turnover) |
| C3 | Hematopoietic window (± reprogramming assay) | CD34+ progenitors, colony assays *(estimate $2,000–6,000)* | — | 4–8 weeks |

**Stage 1 total (A1+B1+C1): roughly $4,900–7,500 in reagents** and can
run in parallel. If outsourced to a CRO, expect assay setup plus
per-compound dose–response fees on top *(estimate: several thousand
USD per assay; obtain quotes)*.

**Stop rules.** Each stage gates the next: A2 only on A1 pass, B2
only on B1 pass, B3 only on B2 pass, C2 only on C1 pass, C3 only
on C2 pass. A Stage-1 failure in all arms
ends the project at Stage-1 cost. Do not proceed to animal work on
the basis of these hypotheses without, at minimum, A1+A2, B1+B2 or C1+C2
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
- Palonosetron: 5-HT3 antagonist; QT prolongation and serotonin
  syndrome cautions in clinical use, intermittent dosing only.
  Bictegravir: HIV integrase inhibitor, approved only in fixed-dose
  combination; resistance considerations make any non-HIV human use
  inappropriate to propose. Pinometostat/EPZ004777: potent DOT1L
  inhibitors; hematopoietic toxicity is on-target — handle as
  cytotoxic epigenetic agents.
- No animal experiments are proposed in Stages A1–C3.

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

**If C1 passes:** palonosetron and/or bictegravir really inhibit
DOT1L in vitro. Given the exposure analysis (§1.3), the value is a
non-nucleoside DOT1L chemotype, not repurposing; C2 decides cellular
activity and selectivity, C3 whether any hematopoietic window
exists. **If C1 fails:** the DOT1L appendix hypotheses are retired,
consistent with the modest overall discrimination (AUC 0.672) and
the candidates' mixed pose/MM-GBSA evidence.

**Either way**, Stage 1 converts these computational hypotheses into
measured facts for a few thousand dollars. That conversion — including
clean negative results that stop further spending — is the value of
this proposal. Nothing here should be read as evidence that any of these
compounds slows or reverses aging.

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

8. DOT1L and reprogramming: Onder et al., *Nature* 2012;483:598–602
   (DOT1L inhibition accelerates reprogramming). DOT1L structure
   4ER3 (human DOT1L–EPZ004777, 2.40 Å), RCSB record.
9. DOT1L hematopoietic liability: Jo et al., *Blood*
   2011;117:4759–4768 (conditional Dot1l knockout, pancytopenia);
   Stein et al., *Blood* 2018;131:2661–2669 (pinometostat phase 1,
   hematologic adverse events).
10. Palonosetron exposure: FDA ALOXI prescribing information —
    single IV dose ~0.21 mg/70 kg, mean Cmax 5,630 ng/L, ~62%
    protein bound.
    https://www.accessdata.fda.gov/drugsatfda_docs/label/2020/021372s021lbl.pdf
11. Bictegravir exposure: FDA BIKTARVY prescribing information —
    steady-state Cmax 6.15 µg/mL, >99% protein bound.
    https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/210251Orig1s020lbl.pdf
12. DOT1L reagent list prices (December 2026 catalogs): DOT1L
    chemiluminescent assay kit $790/96 rxn —
    https://bpsbioscience.com/dot1l-chemiluminescent-assay-kit-52202 ;
    pinometostat 5 mg $70 and EPZ004777 5 mg $95 (MedChemExpress) —
    https://www.medchemexpress.com/Targets/Histone%20Methyltransferase/dot1l/inhibitor.html?locale=ko-KR ;
    EPZ004777 5 mg $197 (Selleck) —
    https://www.selleckchem.com/products/epz004777.html

Project-internal evidence: `five_target_synthesis_20261216.md`,
`ampk_new_candidates_validation_20261214.md`,
`bclxl_mtor_new_candidates_validation_20261215.md`,
`audit_remediation_20261216.md`, `scaffold_hopping_20261217.md`,
`independent_scoring_20261217.md`, `rejuvenation_targets_20261219.md`,
`dot1l_screening_20261219.md`, `five_target_synthesis_20261220.md`
(this repository, `reports/`).
