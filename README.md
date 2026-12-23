# Computational screening for longevity-associated targets

> **⚠️ This is a prioritized hypothesis list, not validated drugs.**
> Nothing in this repository is a validated anti-aging drug or drug candidate.
> All results are in-silico docking hypotheses. Binding predictions do not
> establish activation or inhibition; function can only be confirmed by
> enzyme/cell experiments, which have not been performed.

An individual computational drug-discovery project screening known compounds
against five longevity-associated targets, with layered computational
validation and a critical self-audit. The goal is to produce a short,
honestly-qualified list of predicted target–activity pairs for researchers
who can test them experimentally.

**🧪 For experimentalists:** a lab-ready experiment proposal with staged
assays, controls, concentration ranges, pass/fail criteria, and cost
estimates is in
[`reports/experiment_proposal_20261220.md`](reports/experiment_proposal_20261220.md).
Headline hypotheses: ozanimod as a predicted AMPK activator and
netarsudil as a predicted BCL-xL inhibitor, each with stated barriers.

## 한국어 요약

다섯 개 노화 관련 타깃(NAMPT·mTOR·AMPK·BCL-xL·SIRT1)에 대해 알려진
화합물을 도킹 스크리닝하고, 디코이·재평가·시드/컨포머 강건성·교차 도킹·
감사 보완까지 거친 개인 연구 기록입니다. **검증된 약물이 아니라 우선순위가
매겨진 가설 목록**이며, 결합 예측은 활성화/저해를 증명하지 않습니다.
본문 가설은 AMPK 오자니모드 활성화제 후보와 BCL-xL 네타르수딜 저해제
후보 2개이고, 각각 면역억제 독성과 점안 제형이라는 장벽이 명시돼 있습니다.
상세 보고서(한국어)는 `reports/`에 있습니다.

## Targets

| Target | Site / structure | Direction | Protocol discrimination (decoy AUC) | Reliability |
|---|---|---|---|---|
| AMPK | ADaM site, 4CFE | activation | 0.994 [0.971–1.000] | highest of the five |
| BCL-xL | BH3 groove, 4QVX (26 Å box) | inhibition (senolytic) | 0.879 [0.741–1.000] | numeric ranking high, interpretation medium |
| mTOR | ATP site, 4JT5 | inhibition | 0.855 [0.781–0.919] | medium; gate pose reproduction failed across seeds |
| NAMPT | rear channel, 8DSC | activation (unresolved) | 0.631 [0.333–0.947] | low; activator/inhibitor cannot be separated by docking |
| SIRT1 | allosteric site, 4ZZJ | activation (disputed premise) | 0.908 [0.801–0.987] | lowest; direct-activation premise itself is contested |

## Methods

1. **Gate validation** — redocking of co-crystal ligands (RMSD ≤ 2.0 Å)
   before any screening; failures diagnosed, not silently relaxed
   (NAMPT relaxed gate and BCL-xL 26 Å box were explicit, documented
   decisions).
2. **Initial screens** — 46–55 longevity-associated compounds per target
   (known modulators + NAD⁺-pathway + DrugAge compounds).
3. **Approved-drug expansion** — ~1,195 ChEMBL approved drugs
   (`max_phase=4`, Lipinski-filtered) docked per target
   (AutoDock Vina 1.2.7, exhaustiveness 8).
4. **Validation layers** — Vinardo rescoring, property-matched decoy
   enrichment (DUD-E style), MM-GBSA rescoring (OpenMM + OpenFF),
   seed robustness (5 seeds), conformer consistency, cross-docking to
   alternative structures, property-residual ranking, protonation-state
   redocking at pH 7.4, interaction fingerprints, exhaustiveness-32 checks,
   bootstrap AUC confidence intervals.
5. **Critical audit** — an adversarial self-audit
   (`reports/audit_20261216.md`) and remediation
   (`reports/audit_remediation_20261216.md`) that demoted one headline
   hypothesis.

GNINA CNN rescoring was attempted but **produced no usable results**
(returned numbers repeatedly failed verification against the input manifest
and were discarded); it is not part of the evidence base. Molecular dynamics
was not performed (CPU cost measured at ~37 h for 2 ns of the smallest
complex); pose dynamic stability is unverified.

## Headline hypotheses (2)

1. **Ozanimod as an AMPK activator candidate.**
   Expansion rank 8, property-residual rank 7, decoy percentile top 1.3%,
   core-contact fingerprint 10/13, cross-docking order preserved,
   MM-GBSA stronger than SRT1720 across repeats.
   **Barriers:** score weakens by 0.8 kcal/mol in the pH 7.4 protonation
   state; no literature evidence for direct AMPK activation; ozanimod is an
   S1P modulator with immunosuppression (lymphopenia, infection, PML risk) —
   a major barrier in an aging context.
2. **Netarsudil as a BCL-xL inhibitor candidate.**
   Expansion rank 4, residual rank 3, pose/score stable across protonation
   state and exhaustiveness, BH3-groove core contacts 19/22.
   **Barriers:** netarsudil is an eye-drop formulation, so systemic exposure
   is a decisive barrier; it also reproduces AMPK core contacts (13/13),
   raising specificity doubts; BCL-xL inhibition carries thrombocytopenia
   risk; BCL-2/BCL-xL selectivity was not reproduced by the protocol
   (venetoclax ranked 6th).

### Appendix hypotheses

SRT1720 (AMPK, demoted after audit remediation), canagliflozin (mTOR,
close to rediscovery), CB30865 (NAMPT, weak protocol), finasteride
(SIRT1, disputed premise), apigenin/genistein (AMPK, MM-GBSA unconfirmed).

### Excluded after validation

Eltrombopag (MM-GBSA failure + opposite-direction literature),
pranlukast and abiraterone (repeated top ranks judged sticky-docking
signal, not multi-target evidence), aprepitant (MM-GBSA unconfirmed).

## Key limitations

- **Binding ≠ function.** Docking cannot distinguish activators from
  inhibitors (demonstrated explicitly for NAMPT); enzyme assays are required.
- **Property bias.** Cross-target score correlations are ρ = 0.57–0.90;
  large, lipophilic molecules score well everywhere. Residual ranking
  mitigates but does not remove this (residual correlations 0.47–0.83).
- **Protonation.** Initial screens used neutral forms; charged species at
  pH 7.4 change scores, and Vina has no electrostatics term, so
  charged-form comparisons are unreliable.
- **Non-independent validation.** Seed/conformer/cross-docking/decoy checks
  all repeat the same scoring function; MM-GBSA is the only independent
  axis, and its same-input repeat variability reaches 5.3 kcal/mol.
- **Rigid receptor, limited waters, single/few conformers**, approximate
  scoring functions throughout.
- Candidates are mostly known compounds; any novelty is in the predicted
  target–activity pairs, not in the molecules.

## Repository layout

- `reports/` — dated brief reports (Korean), including the canonical
  synthesis (`synthesis.md`, current; dated `five_target_synthesis_*.md`
  files are frozen snapshots kept for history), audit and remediation,
  follow-up studies
  (analog search, scaffold hopping, independent scoring, new-target and
  GLS1/CD38 work), the experiment proposal, and the aging-reversal
  (rejuvenation) studies: target survey, SIRT6 tool search and screening,
  DOT1L screening, and HDAC1/2 feasibility.
- `scripts/` — docking, decoy, MM-GBSA, expansion, validation and audit
  scripts, grouped by target/stage.
- `data/` — key result JSON/CSV: expansion rankings, decoy enrichment,
  MM-GBSA and Vinardo rescoring, validation and audit outputs, and top
  poses for the two headline candidates (`data/poses/`).
  Bulk per-compound pose files are not included.

## Reproducing

```bash
python3 -m venv venv && source venv/bin/activate
pip install -r requirements.txt
```

Scripts were run from the original working tree layout
(`ampk/`, `bcl2/`, `mtor/`, `phase3/`, `sirt1/`, `decoy/`, …) and expect
receptor/ligand preparation inputs (PDB structures from RCSB, compound
libraries from ChEMBL/PubChem) that are not redistributed here; see the
per-target reports for structure IDs, box centers/sizes, and library
construction. Exact bit-for-bit reproduction is not guaranteed
(MM-GBSA nondeterminism is documented in the audit remediation report).

## License

Code (`scripts/`) is MIT-licensed; reports and data (`reports/`, `data/`)
are CC BY 4.0. See `LICENSE`.

## Author

Taehyeon Kim — individual research project, December 2026.
