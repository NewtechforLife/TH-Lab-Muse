# 프리프린트 초안 비판적 감사 (2026-12-11)

**감사 대상:** `~/workspace/goals/goal-5/files/preprint-draft.md` (약 7,900단어, 336행)
**감사 방법:** 초안의 모든 핵심 수치를 근거 파일(`results/nampt_rear_channel/nampt_rear_channel_summary.md`,
`results/mtor_4JT5_summary.md`, `results/target_survey_20261211.md`,
`phase3/results/supplementary/supplementary_summary.md`, `results/validation_summary.md`,
`results/nampt_pilot/nampt_pilot_summary.md`, `phase3/results/screen_8DSC/summary_full.json`,
`mtor/results/screen_4JT5/summary_full.json`, `mtor/results/seed_robustness/analysis.json`,
`results/phase3_admet.csv`, `results/phase3_admet_extra.csv`, `mtor/results/mtor_admet.csv`)과
하나씩 대조하고, 인용 문헌 15건 전부를 외부(PubMed/RCSB PDB/PMC/Nature)로 직접 확인함.
초안은 수정하지 않았음.

## 종합 판정 — 지금 상태로는 게시 불가, 수정 후 게시 가능

**결론부터 말하면, 지금 초안은 bioRxiv/chemRxiv에 올릴 수준이 아니다.**
단, 이유는 결과가 가짜이거나 근본적으로 틀렸기 때문이 아니다. 계산은 실제로 수행됐고,
수치는 (아래 1건을 제외하고) 전부 근거 파일과 일치하며, 실패를 이례적으로 솔직하게 밝혔다.
이 초안의 가장 큰 강점은 정직함이다. 문제는 세 가지다.

1. **참고문헌이 틀렸다.** 15건 중 8건에 오류가 있다. 핵심 검증 구조 2GVJ의 인용(문헌 2)은
   저자·저널·제목이 전부 틀렸고, 문헌 3의 DOI도 틀렸다. 제목을 지어낸(paraphrase) 인용이
   6건이다. 프리프린트에 이런 참고문헌을 올리면 신뢰도가 바로 무너진다.
2. **분류기가 고장 난 채로 결과가 만들어졌다.** NAMPT 분류기가 기준 활성화제 NAT를
   체계적으로 오분류한다는 사실을 밝혀놓고도, 분류기를 고치지 않고 그 분류기로 만든
   28/24 분류와 상위 3개를 그대로 제시했다. 고장 난 줄 알면서 고장 난 도구로 낸 결과를
   발표하는 셈이다. 다행히 수정은 싸다 — 저장된 포즈를 새 규칙으로 다시 분석하면 된다.
3. **초안 안에 [TO VERIFY] 표시가 12개 그대로 남아 있다.** 제출할 원고에
   검증 안 된 표시가 남아 있는 상태로는 게시할 수 없다. 게다가 초안 머리말 주석은
   "참고문헌에 [TO VERIFY] 항목이 남아 있지 않다"고 주장하는데, 실제로는 9건이 남아 있다.
   초안 자체의 검증 추적이 틀렸다는 뜻이다.

이 세 가지는 모두 **새 실험 없이 1~2일 안에 고칠 수 있는 것**이다. 고치고 나면 이 초안은
정당한 가설 생성형(hypothesis-generating) 프리프린트로서 게시할 수준이 된다.
과학적 치명상(데이터 위조, 근본적 방법 오류, 과장된 중심 주장)은 없다.

---

## 1. 수치 대조 — 불일치 1건 (경미), 나머지 전부 일치

도킹 점수, RMSD, 거리, ADMET 값, 순위, 재현율, 시드 통계를 JSON/CSV/요약문과 대조했다.
**불일치는 1건뿐이다.** 나머지는 반올림(소수 둘째 자리)까지 일치한다.

| 초안 주장 | 근거 파일 값 | 판정 |
|---|---|---|
| "11 of 12 known inhibitors scoring −8.30 or better" (mTOR 절) | 12개 모두 −8.30 이하. GDC-0980 −8.305로, 12/12가 −8.30 이상(더 강함) | **불일치 (경미).** 원본 요약문(`mtor_4JT5_summary.md` §3 "12개 중 11개")도 같은 오류라 초안이 그대로 물려받았다. 초안 자신의 Table 4도 12개 모두를 −8.30 이하로 나열해 내부 모순이다. "12 of 12"로 고치면 된다. |
| HIV 프로테아제 리도킹 0.505 Å, −10.84 kcal/mol | validation_summary와 일치 | 일치 |
| FK866 리도킹 0.902 Å, −11.32; 기준선 −10.81; GNE-617 −10.27; CHS-828 −8.42; 커큐민 −9.06, 피세틴 −8.72, 케르세틴 −8.58, 레스베라트롤 −8.19, 아스피린 −6.52, 스페르미딘 −5.21, 메트포르민 −4.58 | nampt_pilot_summary와 일치 (기준선 −10.814, GNE-617 −10.274 등) | 일치 |
| NAMPT 게이트 Table 1 전수 (NP-A1-R 2.654/2.596/2.603/2.531 Å, 최적 0.553/0.724/0.710/0.699 Å; NAT 3.276/3.522/3.458/3.534 Å, 최적 1.256/1.064/1.045/1.098 Å; 점수 포함) | nampt_rear_channel_summary §1과 일치 | 일치 |
| 완화된 게이트: NP-A1-R 3위 0.710 Å, NAT 2위 1.045–1.064 Å | §7 재계산 결과와 일치 | 일치 |
| NAT 정답 포즈 점수 차이 0.017 / 0.002 kcal/mol | §2와 일치 | 일치 |
| 교차 검증 설계: Cα RMSD 0.48 Å (462개), 리간드 중심 3.07 Å, NAM 중심과 11.52 Å | §3과 일치 | 일치 |
| 52개 스크리닝: 47분, 활성화제 후보 28개·저해제 유사 24개 | §8과 일치 | 일치 |
| 상위 점수: KPT-9274 −11.04, SRT1720 −10.20/−10.22, NP-A1-R −10.05/−9.68, CB30865 −9.91/−10.18, 우르솔산 −9.80/−10.65, STF-118804 −9.67/−9.59, 로사르탄 −9.42/−9.30 | summary_full.json (KPT-9274 −11.039, SRT1720 −10.197 등) 및 §8 표와 일치 | 일치 |
| NAM 거리: SRT1720 7.00, CB30865 4.05, 우르솔산 11.02, STF-118804 8.45, 로사르탄 6.70, NP-A1-R 6.29, NAT 2.79 Å; 접촉 잔기 수 5/4/4/5/5/5/5 | §8 표와 일치 | 일치 |
| ADMET Table 2 전수 (SRT1720 유리염기 469.57/3.66/0.409/0건, CB30865 516.40/3.96/0.363/1건, 우르솔산 456.71/7.09/0.414/1건, STF-118804 461.54/4.26/0.441/0건, 로사르탄 422.92/4.27/0.442/0건, NP-A1-R 472.62/4.38/0.420/0건, NAT 299.37/3.71/0.846/0건; HCl염 SRT1720 506.04/1건) | phase3_admet.csv, phase3_admet_extra.csv와 일치 | 일치 |
| 보완 계산 Table 3 전수 (다중 컨포머 최고/평균/분류, 최우수 컨포머 7ENQ, 물 없음 점수, ex32 점수) | supplementary_summary §1–§4와 일치 (예: 우르솔산 최고 −10.57/평균 −9.99/7ENQ −11.10/물 없음 −10.61/ex32 −9.85; SRT1720 최고 −10.64/평균 −10.34/7ENQ −10.16/물 없음 −10.07/ex32 −10.24) | 일치 |
| NAT 진단: 진짜 결정 포즈도 NAM까지 2.75 Å; 22개 원자 중 4.0 Å 안에 페놀 산소 1개뿐, 다음 원자 4.03 Å; 5개 컨포머 2.78–2.93 Å; 물 없음 2.74 Å; 핵심 잔기 5개 접촉 | supplementary_summary §5 및 nat_diagnosis.txt와 일치 | 일치 |
| mTOR 게이트: PP242 −8.368, RMSD 1.637 Å | mtor_4JT5_summary §2와 일치 | 일치 |
| mTOR 스크리닝: 55개 중 53개 완료, 약 53분; 라파마이신 65 중원자·에버롤리무스 68 중원자 1,200초 타임아웃 | §3과 일치 | 일치 |
| mTOR Table 4 상위 20개 점수 전수 (BEZ235 −11.46, Torin1 −10.50, Torin2 −10.11, SRT1720 −10.05, Vistusertib −9.59, AZD8055 −9.52, WYE-354 −9.47, PI-103 −9.09, 다사티닙 −9.02, 나비토클락스 −8.87, PP242 −8.82, OSI-027 −8.80, Ku-0063794 −8.77, Sapanisertib −8.72, 제니스테인 −8.63, 우롤리틴 A −8.44, GDC-0980 −8.30, 아피제닌 −8.29, 미노사이클린 −8.24, NDGA −8.22) | summary_full.json과 일치 (BEZ235 −11.456, Torin1 −10.503, Torin2 −10.113, SRT1720 −10.051, PP242 −8.824, GDC-0980 −8.305, 나비토클락스 −8.866, 우롤리틴 A −8.437) | 일치 |
| 분류 수: inhibitor-candidate 34개, pocket-binder 12개, unclassified 7개; 신규 24개 inhibitor-candidate | §4와 일치 | 일치 |
| 포즈 앙상블: SRT1720 9/9 힌지 (2.9–4.1 Å), 다사티닙 9/9 (2.8–4.3 Å), 제니스테인 9/9 (3.0–4.8 Å), 우롤리틴 A 8/9, 나비토클락스 6개 포즈·p3 중심 7.3 Å, Torin1/Ku-0063794 최상위 힌지 미스 5.08/5.33 Å | §4와 일치 | 일치 |
| mTOR ADMET Table 6 전수 (SRT1720 469.57/3.66/0.409/0건, 다사티닙 488.02/3.31/0.466/0건, 제니스테인 270.24/2.58/0.632/0건, 우롤리틴 A 228.20/2.36/0.457/0건, 나비토클락스 974.63/8.83/0.105/3건) | mtor_admet.csv와 일치 | 일치 |
| 시드 강건성 Table 5 전수 (평균 BEZ235 −11.44/범위 0.05, Torin1 −10.52/0.04/힌지 0/5, Torin2 −10.12/0.01, SRT1720 −9.84/0.17, PP242 −8.85/0.03, 다사티닙 −8.79/0.34, 제니스테인 −8.63/0.00; PP242 최상위 RMSD 6.711–6.735 Å, 9개 포즈 최적 2.86–5.10 Å, 엄격 0/5·완화 0/5, 시드 간 최상위 포즈 쌍별 RMSD 0.035–0.105 Å) | seed_robustness/analysis.json과 일치 (SRT1720 평균 −9.835/범위 0.171, 다사티닙 −8.794/0.339, 제니스테인 −8.63/0.003, Torin1 −10.52/0.044/힌지 0/5, PP242 최상위 RMSD 6.711/6.715/6.724/6.735/6.716) | 일치 |
| 시드 간 격차: SRT1720–다사티닙 최소 0.74, 다사티닙–제니스테인 최소 0.03, PP242–다사티닙 평균 차이 0.06 kcal/mol | §8과 일치 | 일치 |
| 방법 수치: 박스 중심 1HVR (−9.192, 15.906, 27.946), 2GVJ (14.067, 5.591, −0.913); 도킹 1회 8분 28초; 메모리 7.8 GB; XK263 C41H72N2O3 → C41H38N2O3; 다중 컨포머 60개 생성 → RMSD > 1.0 Å 탐욕 선택 5개 | validation_summary, nampt_pilot_summary, supplementary_summary §1과 일치 | 일치 |
| 구조 수치: 8DSC 1.32 Å, 7ENQ 2.20 Å, 4JT5 3.45 Å, PP242 23 중원자, Torin2 32, PI-103 26; 라파마이신 65·에버롤리무스 68 중원자 | 각 요약문과 일치 | 일치 |

**수치 대조 결론:** 계산 결과 자체는 신뢰할 수 있다. 초안 작성자가 수치를 지어낸 흔적은
없고, 반올림 외의 불일치는 "11 of 12" 1건뿐이다. 문제는 수치가 아니라 **수치를 만든
방법(분류기)과 인용**에 있다.

---

## 2. [TO VERIFY] 15개 분석 — 실제 태그는 12개, 머리말 주장은 거짓

`[TO VERIFY]` 문자열은 15곳에 나오지만, 실제 미해결 태그는 **12개**다.
나머지 3곳은 태그가 아니라 언급이다(머리말 주석 8행, 체크리스트 327·329행).
그런데 머리말 주석 8행은 이렇게 주장한다.

> "No [TO VERIFY] items remain in the reference list"

**거짓이다.** 참고문헌에는 여전히 9건의 태그가 남아 있다(문헌 1, 2, 3, 9, 10, 11, 12, 13, 15).
체크리스트 329행은 이를 정확히 알고 있다("references 1, 2, 3, 9, 10, 11, 12, 13, 15").
즉 초안 작성자는 Yao/Yang 2건만 확인하고 참고문헌 전체를 확인한 것처럼 기록했다.
이 파일의 자기 검증이 믿을 수 없다는 증거다.

12개 태그의 내역과 검증 가능성:

| 위치 | 내용 | 검증 가능 여부 |
|---|---|---|
| Author contributions (181행) | "T.K. conceived the project, performed all calculations and wrote the manuscript." | 사용자 확인 필요. 참고: 계산과 원고 초안은 실제로 에이전트(뮤즈)가 수행·작성했다. 저자 기여 진술을 어떻게 적을지는 사용자가 정해야 한다. |
| Competing interests (185행) | "no competing interests" | 사용자 확인 필요 (사실로 보이나 확인 필요). |
| Acknowledgements (189행) | "No funding was received" | 사용자 확인 필요 (0원 프로젝트라 사실로 보이나 확인 필요). |
| 문헌 1 (193행) | Lam 1994, volume/pages 미확인 | **확인됨.** Science 1994, 263(5145), 380–384. DOI 10.1126/science.8278812. 제목 정확. |
| 문헌 2 (194행) | Kang 2006 JBC, volume/pages 미확인 | **인용 자체가 틀림.** 아래 §3 참조. 올바른 인용은 Khan et al., Nat Struct Mol Biol 2006, 13, 582–588. |
| 문헌 3 (195행) | Gardell 2019, DOI 미확인 | **DOI가 틀림.** 초안 DOI 10.1038/s41467-019-11060-8 → 올바른 DOI 10.1038/s41467-019-11078-z. 제목도 실제 제목("Boosting NAD+ with a small molecule that activates NAMPT")과 다르다. |
| 문헌 9 (201행) | Xiao 2013, volume/pages 미확인 | **확인됨.** Nat Commun 2013, 4, 3017. DOI 10.1038/ncomms4017. 단, 초안 제목("Structure of mammalian AMPK")은 틀림. 실제 제목은 "Structural basis of AMPK regulation by small molecule activators". |
| 문헌 10 (202행) | Chang 2016, volume/pages 미확인 | **확인됨.** Nat Med 2016, 22(1), 78–83. DOI 10.1038/nm.4010. 초안 제목은 뒷부분이 잘린 형태. 실제 제목은 "Clearance of senescent cells by ABT263 rejuvenates aged hematopoietic stem cells in mice". |
| 문헌 11 (203행) | Cao 2015, volume/pages 미확인 | **확인됨.** Genes Dev 2015, 29, 1316–1325. DOI 10.1101/gad.265462.115. 초안 제목은 약식. 실제 제목은 "Structural basis for allosteric, substrate-dependent stimulation of SIRT1 activity by resveratrol". |
| 문헌 12 (204행) | Dai 2015, 저널·volume·pages 미확인 | **확인됨.** Nat Commun 2015, 6, 7645. DOI 10.1038/ncomms8645. 초안 제목("SIRT1 activation by synthetic activators")은 틀림. 실제 제목은 "Crystallographic structure of a small molecule SIRT1 activator-enzyme complex". |
| 문헌 13 (205행) | Pacholec 2010, volume/pages 미확인 | **확인됨.** J Biol Chem 2010, 285(11), 8340–8351. DOI 10.1074/jbc.M109.088682. 제목 정확. |
| 문헌 15 (207행) | 소프트웨어 인용 미비 | 확인 가능. Vina(Eberhardt et al. 2021, J Chem Inf Model), Meeko, RDKit의 정식 인용을 넣어야 한다. |

**결론:** 12개 태그 중 9개(문헌)는 이번 감사에서 올바른 값을 모두 확인했다.
남은 것은 저자 관련 3건으로, 사용자가 직접 확인하면 된다. 즉 [TO VERIFY]는
전부 해소 가능하며, 해소하지 않고 게시하는 것은 불가능하다.

---

## 3. 참고문헌 검증 — 15건 중 8건에 오류

인용 문헌을 PubMed/RCSB PDB/PMC/Nature 원문과 직접 대조했다.
**15건 중 8건(문헌 2, 3, 4, 5, 6, 9, 11, 12)에 오류가 있다.** 제목을 실제 제목이 아닌
요약식 문구로 적은 경우가 6건이다. 이는 초안 작성자가 제목을 확인하지 않고 지어냈거나
요약했다는 뜻이며, 참고문헌의 신뢰성을 직접 해친다.

| 문헌 | 초안 기재 | 실제 (확인됨) | 판정 |
|---|---|---|---|
| 1. Lam 1994 | Science 1994, 제목 정확, volume/pages [TO VERIFY] | Science 263, 380–384. DOI 10.1126/science.8278812 | 제목 정확. 권·쪽만 채우면 됨 |
| 2. Kang 2006 | "Kang, H. et al. Crystal structure of human NAMPT in complex with FK866. J. Biol. Chem. 2006." (PDB 2GVJ) | **Khan, J.A., Tao, X., Tong, L. "Molecular basis for the inhibition of human NMPRTase, a novel target for anticancer agents." Nat Struct Mol Biol 2006, 13, 582–588. DOI 10.1038/nsmb1105** (RCSB 2GVJ 일차 인용). 참고로 별도 논문 Kim et al., J Mol Biol 2006, 362, 66–77도 있으나 저자는 Kim(제1저자), Kang G.B.는 중간 저자이며 JBC가 아니다. | **전면 오류. 저자·저널·제목 전부 틀림.** 2단계 요약문("Kang et al., J. Biol. Chem. 2006")에서 물려받은 오류다. 핵심 검증 구조의 인용이 틀렸다는 점에서 가장 심각한 인용 오류다. |
| 3. Gardell 2019 | "A small-molecule activator of NAMPT." Nat Commun 2019, 10, 3241. DOI 10.1038/s41467-019-11060-8 [TO VERIFY] | **"Boosting NAD+ with a small molecule that activates NAMPT." Nat Commun 2019, 10, 3241. DOI 10.1038/s41467-019-11078-z** | **제목이 실제 제목이 아니고 DOI가 틀림.** 권·쪽(10, 3241)은 맞다. |
| 4. Ratia 2023 | "Structural basis for positive allosteric modulation of NAMPT." Biochemistry 2023, 62, 923–933 | **"Mechanism of Allosteric Modulation of Nicotinamide Phosphoribosyltransferase to Elevate Cellular NAD+." Biochemistry 2023, 62(4), 923–933. DOI 10.1021/acs.biochem.2c00655** | 권·쪽 맞음. **제목이 지어낸 것임.** |
| 5. Ratia 2023 | "Discovery and optimisation of N-PAM NAMPT activators." J Med Chem 2023, 66, 16704–16727 | **"Synthesis, Optimization, and Structure–Activity Relationships of Nicotinamide Phosphoribosyltransferase (NAMPT) Positive Allosteric Modulators (N-PAMs)." J Med Chem 2023, 66, 16704–16727** | 권·쪽 맞음. **제목이 지어낸 것임.** |
| 6. Gordon-Blake 2024 | "N-PAM NP-A3 and the NAMPT rear channel." ACS Med Chem Lett 2024, 15, 205–214 | **"Nicotinamide Phosphoribosyltransferase Positive Allosteric Modulators Attenuate Neuronal Oxidative Stress." ACS Med Chem Lett 2024, 15, 205–214. DOI 10.1021/acsmedchemlett.3c00391** (PDB 8TM7 일차 인용) | 권·쪽 맞음. **제목이 지어낸 것임.** 논문 자체는 실재한다 (의심했던 것과 달리). |
| 7. Yao 2022 | "Discovery of small-molecule activators of NAMPT and their preclinical neuroprotective activity." Cell Res 2022, 32, 570–584. DOI 10.1038/s41422-022-00651-9 | 동일하게 확인됨 (PMID 35459935) | **정확.** 머리말이 "확인했다"고 한 2건 중 1건은 실제로 맞다. |
| 8. Yang 2013 | "mTOR kinase structure, mechanism and regulation." Nature 2013, 497, 217–223. DOI 10.1038/nature12122 | 동일하게 확인됨 (RCSB 4JT5 일차 인용). "Rapamycin-FKBP12 inhibits the kinase by directly blocking substrate recruitment" 문구도 원문에 있음. | **정확.** |
| 9. Xiao 2013 | "Structure of mammalian AMPK." Nat Commun 2013 [TO VERIFY] | **"Structural basis of AMPK regulation by small molecule activators." Nat Commun 2013, 4, 3017. DOI 10.1038/ncomms4017** (PDB 4CFE 일차 인용) | **제목이 틀림.** 권 4, 쪽 3017을 채우면 됨. |
| 10. Chang 2016 | "Clearance of senescent cells by ABT263." Nat Med 2016 [TO VERIFY] | **"Clearance of senescent cells by ABT263 rejuvenates aged hematopoietic stem cells in mice." Nat Med 2016, 22(1), 78–83. DOI 10.1038/nm.4010** | 제목 뒷부분 누락. 권 22, 쪽 78–83을 채우면 됨. |
| 11. Cao 2015 | "Structural basis for SIRT1 activation by resveratrol." Genes Dev 2015 [TO VERIFY] | **"Structural basis for allosteric, substrate-dependent stimulation of SIRT1 activity by resveratrol." Genes Dev 2015, 29, 1316–1325. DOI 10.1101/gad.265462.115** (PDB 5BTR 일차 인용) | 제목이 약식·부정확. 권 29, 쪽 1316–1325를 채우면 됨. |
| 12. Dai 2015 | "SIRT1 activation by synthetic activators." 2015 [TO VERIFY] | **"Crystallographic structure of a small molecule SIRT1 activator-enzyme complex." Nat Commun 2015, 6, 7645. DOI 10.1038/ncomms8645** (PDB 4ZZH/4ZZJ 일차 인용) | **제목이 틀리고 저널이 비어 있음.** |
| 13. Pacholec 2010 | "SRT1720, SRT2183, SRT1460, and resveratrol are not direct activators of SIRT1." J Biol Chem 2010 [TO VERIFY] | J Biol Chem 2010, 285(11), 8340–8351. DOI 10.1074/jbc.M109.088682. 제목 정확. | 제목 정확. 권·쪽만 채우면 됨. |
| 14. HAGR DrugAge | DrugAge database, release 2024-11-29 | 확인됨 (2단계에서 공식 데이터셋 대조) | 정확 |
| 15. 소프트웨어 | Vina 1.2.7; Meeko 0.8.0; RDKit 2026.09.3 [TO VERIFY] | 정식 인용 필요 (Vina: Eberhardt et al. 2021 J Chem Inf Model; Meeko; RDKit). 버전 표기는 정확. | 인용을 채우면 됨 |

**참고문헌 결론:** 논문 자체가 존재하지 않는 경우(완전한 날조 인용)는 없었다.
그러나 제목을 지어낸 인용이 6건, 전면 오류 1건, DOI 오류 1건, 제목 누락·약식 2건이다.
이는 "확인했다"는 머리말 주장과 모순되며, 게시 전 반드시 전수 수정해야 한다.
다행히 올바른 값은 이번 감사에서 전부 확인했다 (§2 표 참조).

---

## 4. 논리 감사 — 주장별 판정

### 4.1 NAMPT 완화된 게이트 적용의 정당성 — 조건부 정당, 단 후속 문제가 있다

- 사실 관계는 맞다. 엄격 기준(최상위 포즈 ≤ 2.0 Å)은 4가지 설정에서 모두 실패했고,
  올바른 결합 모드는 매번 샘플링됐다(NP-A1-R 0.55–0.72 Å, NAT 1.05–1.26 Å).
  점수 차이도 Vina 오차 안이다(NAT 0.002–0.017 kcal/mol).
- 완화된 기준("상위 3위 안에 올바른 포즈") 자체는 도킹 평가에서 흔히 쓰는 기준이라
  과학적으로 무리한 것은 아니다. 초안도 이를 "의도적인 기준 하향"이라 솔직히 밝힌다.
- **그러나 두 가지가 빠졌다.**
  - 첫째, 기준은 실패한 뒤에 바꿨다(사후 조정). 초안이 이를 밝히긴 하지만,
    사후 기준 변경은 엄격한 심사에서 지적받는 지점이다. 프리프린트 수준에서는
    공개가 곧 방어이지만, 저널이라면 문제가 된다.
  - 둘째, 더 중요한 문제: 완화된 게이트는 "올바른 포즈가 어딘가에 있다"는 것만 보증한다.
    그런데 분류는 **최상위 포즈 1개**로 한다. 기준 화합물에서 최상위 포즈는 4/4 설정에서
    틀렸다. 즉 52개 화합물의 분류는, 이 자리에서 대부분 틀린 것으로 입증된 최상위 포즈에
    의존한다. 초안은 게이트 문제를 밝히지만, 이 연결고리(분류가 틀린 포즈에 의존한다는 점)를
    끝까지 파고들지 않았다. 보완 계산이 상위 3개에 대해서만 이를 점검했고, 나머지 49개는
    점검되지 않았다. **이것이 NAMPT 결과의 가장 큰 방법론적 구멍이다.**

### 4.2 분류기의 신뢰성 — 고장 난 것이 확인됐고, 고치지 않았다. 가장 큰 문제

- 사실 관계는 맞고, 진단도 정확하다. NAT의 진짜 결정 포즈(7ENQ)를 8DSC 좌표계로 옮겨도
  NAM까지 2.75 Å이라 완벽한 포즈도 오분류된다. 5개 컨포머(2.78–2.93 Å)와 물 없음(2.74 Å)도
  마찬가지다. 분류기의 NAM 거리 규칙 자체가 잘못됐다. Yao et al. 2022 원문도
  "NAT의 하이드록실 말단이 NAM의 아마이드기 옆에 있다"고 명시한다(PMC 전문 확인).
  즉 규칙의 가정("NAM에 닿으면 저해제")은 NAT라는 반례로 반박됐다.
- **치명적인 점은 진단 이후의 조치다.** 분류기가 고장 난 것을 확인하고도,
  초안은 그 분류기로 만든 28개/24개 분류와 상위 3개를 그대로 제시한다.
  고장 난 줄 알면서 고장 난 도구로 낸 결과를 발표하는 셈이다.
  - 24개 "저해제 유사" 중 몇 개가 NAT 같은 위음성인지 아무도 모른다.
    페놀기로 NAM 쪽에 닿는 활성화제는 이 필터에 전부 걸린다.
  - CB30865는 기준 4.0 Å 바로 위(4.05 Å)라 0.05 Å 차이로 갈렸다.
    규칙이 조금만 달라도 순위가 바뀐다.
  - 초안은 이 결함을 Limitations에 적었지만, **결함을 고치지 않았다.**
    저장된 포즈를 새 규칙으로 다시 분석하면 되므로, 새 도킹이 필요 없는 싼 수정이다.
    게시 전에 반드시 해야 한다. (§6 항목 2 참조)

### 4.3 SRT1720의 컨포머 의존성 — 초안의 처리는 정확하나, 순위는 여전히 관대하다

- 사실 관계는 맞다. 원본 컨포머 포즈만 활성화제-유사(NAM 7.00 Å)이고,
  다양한 컨포머 5개는 모두 저해제-유사 모드(NAM 3.07–3.15 Å, 중심 이동 1.66 Å)로 수렴한다.
  점수는 견고하다(5개 컨포머 −10.10~−10.64, 평균 −10.34).
- 초안은 이를 근거로 SRT1720을 1위에서 2위로 내렸고, "두 결합 모드가 공존한다"고 밝혔다.
  처리는 정확하다.
- **다만 냉정히 말하면 "공존"이라는 표현은 관대하다.** 활성화제-유사 모드는 6개 중 1개(원본),
  저해제-유사 모드는 6개 중 5개다. 다수결로 보면 저해제-유사 모드가 우세하다.
  SRT1720의 NAMPT 활성화제 후보 자격은 단일 컨포머에 기대고 있다.
  초안이 이를 2위로 유지한 것은 관대한 판단이다. 컨포머를 20개로 늘리면
  활성화제-유사 모드의 빈도를 잴 수 있고, 그 결과에 따라 2위 자격 자체를 재검토해야 한다.

### 4.4 mTOR 게이트 통과가 운이었다는 점 — 초안의 가장 강한 부분. 단, 함의가 덜 파고들어갔다

- 사실 관계는 전부 맞고, 초안의 서술은 모범적이다. PP242 재현율 엄격 0/5·완화 0/5,
  시드별 최상위 포즈 RMSD 6.711–6.735 Å, 시드 간 최상위 포즈 쌍별 RMSD 0.035–0.105 Å,
  "6번 중 1번"이라는 해석까지 analysis.json과 일치한다. 스코어링 함수가 결정 자세보다
  다른 포즈를 일관되게 선호한다는 결론도 타당하다.
- **그러나 함의가 덜 파고들어갔다.** 스코어링 함수가 결정 자세보다 다른 포즈를 선호한다면,
  후보 선정의 근거인 힌지 접촉과 점수 역시 **틀렸을 가능성이 큰 포즈의 속성**이다.
  점수와 힌지 접촉이 시드마다 안정적이라는 사실이 포즈가 옳다는 증거가 되지는 않는다.
  초안은 "결과는 점수·힌지 접촉의 강건성에 기대고 있다"고 쓰는데,
  강건한 오답은 여전히 오답이다. 알려진 저해제가 상위에 오른다는 점이 반증이 되지만,
  디코이 대조 실험이 없어 그 반증의 강도는 약하다. 두 번째 스코어링 함수(Vinardo/GNINA)로
  결정 자세가 이기는지 확인하는 것이 직접적인 검증이며, 초안은 이를 "다음 단계"로만 적었다.
  프리프린트 수준에서는 공개로 충분할 수 있으나, 저널 수준에서는 부족하다.

### 4.5 다사티닙 2위의 근거 — 약하고, 초안은 이를 밝힌다

- 사실 관계는 맞다. 5개 시드 평균 −8.79 대 PP242 −8.85로 0.06 kcal/mol 차이는
  Vina 오차 안의 동점이다. 시드 범위도 7개 중 가장 크다(0.34).
  초안은 "2위는 PP242와 동점 수준이라 근거가 약하다"고 명시한다. 정확하다.
- 덧붙이면, 다사티닙은 알려진 다중 키나아제 저해제라 mTOR 결합이 새 발견이 아니다.
  초안도 이를 밝힌다. 2위 자리의 실질적 의미는 약하다.

### 4.6 Torin1 힌지 0/5의 의미 — 초안은 밝히지만, 논리적 긴장을 끝까지 안 짚었다

- 사실 관계는 맞다. Torin1은 5개 시드 전부 최상위 포즈에서 힌지를 놓쳤고(0/5),
  스크리닝에서도 같은 현상이었으며, 하위 포즈에는 힌지 접촉이 있다.
  시드 노이즈가 아니라 체계적 분류 문제라는 초안의 해석도 맞다.
- **짚지 않은 긴장:** 알려진 강력 저해제(Torin1, Ku-0063794)가 최상위 포즈 기준을
  통과하지 못한다면, 힌지 접촉은 저해의 필요조건이 아니다. 그런데 후보 선정은
  9/9 포즈 힌지 접촉을 요구한다. 즉 분류 기준이 저해제를 **놓치는 방향**으로도
  틀렸다는 뜻이며, 스크리닝의 민감도(위음성 규모)는 알 수 없다.
  초안은 "최상위 포즈만 보는 분류는 순위 노이즈에 민감하다"고 쓰지만,
  "이 기준으로는 Torin1 같은 진짜 저해제도 놓친다"는 함의를 후보 선정의 타당성 문제로
  연결하지 않았다. Limitations에 한 줄로 추가해야 한다.

### 4.7 "가설 단계"라는 한계 고지가 충분한지 — 분량으로는 충분, 구조로는 한 가지 빠짐

- 초안은 Abstract, Results, Discussion, Limitations, Conclusions에 걸쳐
  "in-silico 가설 단계", "효소 활성 실험으로만 확인 가능", "어떤 화합물도 치료제 후보가
  아니다"를 반복해서 밝힌다. Limitations 10개 항목도 구체적이다. 고지의 분량과
  솔직함은 프리프린트로서 충분하다.
- **빠진 것 하나:** 초안은 "무엇을 주장하지 않는가"는 잘 밝히지만,
  "이 결과를 믿을 수 있는 최소 조건이 무엇인가"를 한데 모은 문장이 없다.
  예를 들어 "NAMPT 상위 3개는 분류기 재보정 후에도 유지될 때, mTOR 상위 3개는
  두 번째 스코어링에서도 유지될 때 비로소 실험 검토 대상이 된다"는 식의
  조건부 결론이 있으면 독자가 결과를 오용하지 않는다. 권장 사항이다.

### 4.8 그 밖의 작은 문제들 (사실 오류·과장·누락)

- **"extends healthspan in preclinical models (Yao et al., 2022; Gardell et al., 2019)"**
  (Introduction): 과장이다. Yao 2022는 CIPN 마우스 모델에서 신경보호 효과를 보였고,
  Gardell 2019는 세포·간 NAD+ 상승을 보였다. 어느 쪽도 수명·건강수명 연장을 보인 것이 아니다.
  "NAD+를 높이고 신경보호·대사 이득을 보였다" 정도로 고쳐야 한다.
- **"SRT1720 ... the most consistent inhibitor-like binding mode in the screen"**
  (mTOR 절): 과장이다. 스크리닝에서 9/9 힌지 접촉인 화합물은 SRT1720·다사티닙·제니스테인
  3개다. 시드 검사에서는 다사티닙의 9포즈 힌지 평균(9.0/9)이 SRT1720(7.8/9)보다 높다.
  "가장 일관됨"은 유일하게 성립하지 않는다. "가장 일관된 것 중 하나"로 고쳐야 한다.
- **Discussion의 "the evidence for each action is independent and independently weak"**
  (SRT1720 이중 역할): 부정확하다. mTOR 쪽 증거는 이 스크리닝에서 가장 견고한 편이다
  (9/9 힌지, 시드 강건, 최강 신규 점수). 약한 것은 NAMPT 쪽(컨포머 의존)이다.
  그리고 SIRT1 평판 논란은 mTOR 저해 주장과 무관하다. 문장을 고쳐야 한다.
- **Abstract의 "with the ranking confirmed across five random seeds"**: 55개 전체 순위가
  아니라 7개 화합물만 시드 검사했다는 점을 흐린다. "the top candidates' ranking was
  confirmed across five seeds" 정도로 고쳐야 한다.
- **물 없는 우르솔산 (−10.61)**: 점수가 좋아졌다는 점만 쓰고 포즈 중심이 2.82 Å 이동했다는
  점은 빠졌다(보완 요약 §3). 물이 없으면 위치 자체가 달라진다는 뜻이라, "강해졌다"는
  해석에 단서가 필요하다.
- **8DSC/4JT5 박스 중심이 숫자가 아니라 설명으로만 적혀 있다** ("NP-A1-R centroid",
  "PP242 centroid"). 재현성을 위해 정확한 좌표를 Methods에 넣어야 한다.
  (원본 파일 `box_center.txt`에 있다.)

---

## 5. 발표 가능성 판정

### (a) 게시 전 반드시 고쳐야 할 치명적 문제

1. **참고문헌 오류 (8/15건).** 문헌 2 전면 오류(Khan et al.로 교체), 문헌 3 DOI 오류,
   문헌 4·5·6·9·11·12 제목 오류, 문헌 10 제목 누락. 올바른 값은 §2–§3에 전부 적었다.
   핵심 검증 구조의 인용이 틀린 채로 게시하면 안 된다.
2. **[TO VERIFY] 12개가 그대로 남아 있다.** 저자 관련 3건은 사용자 확인이 필요하고,
   문헌 9건은 §2의 올바른 값으로 채우면 된다. 머리말 주석의 거짓 주장
   ("No [TO VERIFY] items remain")도 함께 고쳐야 한다.
3. **NAMPT 분류기를 고치지 않고 결과를 제시했다.** 규칙의 결함(NAT 위음성)이 확인됐는데도
   그 규칙으로 만든 28/24 분류와 상위 3개를 그대로 내놨다. 게시 전에 분류기를 재보정하고
   저장된 포즈로 분류를 다시 돌려야 한다. 새 도킹이 필요 없어 가장 싼 치명적 수정이다.
4. **수치 오류 1건 ("11 of 12" → "12 of 12")** 및 **서술 과장 1건
   ("extends healthspan" → 사실에 맞게 수정).** 작지만, 틀린 숫자와 과장된 주장을
   그대로 게시하면 안 된다.

### (b) 고치면 좋아지는 권장 사항

5. **NAMPT 시드 강건성 검사.** mTOR에서 게이트 통과가 운이었음이 드러난 만큼,
   NAMPT 상위 3개 + 기준 2개를 5개 시드로 재도킹해 순위가 시드에 흔들리는지 확인해야 한다.
   (저렴함. §6 항목 4)
6. **두 번째 스코어링 함수로 재평가.** Vinardo(Vina 내장 옵션) 또는 GNINA CNN 스코어로
   NAMPT 게이트 포즈와 mTOR 상위 포즈를 다시 평가해, 결정 자세가 다른 스코어러에서는
   이기는지 확인해야 한다. mTOR의 "스코어링 함수가 틀린 포즈를 선호한다"는 문제에 대한
   직접적인 검증이다. (§6 항목 5)
7. **디코이 농축 테스트 (mTOR).** 알려진 저해제 12개와 성질이 맞는 디코이를 섞어
   프로토콜이 저해제를 상위에 올리는지 정량화해야 한다. "알려진 저해제가 상위에 올랐다"는
   주장의 유일한 정량적 뒷받침이다. (§6 항목 6)
8. **SRT1720 컨포머 앙상블 확대 (5개 → 20개).** 활성화제-유사 모드의 빈도를 재야
   2위 자격을 확정할 수 있다. (§6 항목 7)
9. **mTOR 상위 후보 4JSX/4JT6 교차 검증.** Torin2·PI-103 구조에 상위 3개를 도킹해
   4JT5 결과와 일치하는지 확인해야 한다. (§6 항목 8)
10. **Torin1 함의를 Limitations에 명시.** "최상위 포즈 힌지 기준으로는 알려진 저해제도
    놓친다. 따라서 스크리닝의 민감도는 알 수 없으며, 후보 목록은 완전하지 않을 수 있다."
11. **"가설 단계"의 조건부 결론 추가.** 어떤 조건이 충족돼야 실험 검토 대상이 되는지
    한 문단으로 정리해야 한다.
12. **우르솔산의 다표적성(프로미스큐어스) 언급.** 로그P 7.09 외에, 트리테르페노이드의
    비특이적 효과 가능성을 Discussion에 한 줄로 밝혀야 한다.

### (c) 괜찮은 부분 (그대로 유지할 것)

- **수치의 정확성.** 1건을 제외하고 모든 수치가 근거 파일과 일치한다. 계산은 실제로
  수행됐고, 지어낸 수치는 없다.
- **실패 공개의 솔직함.** 완화된 게이트, NAT 위음성, mTOR 게이트의 운, 다사티닙 동점,
  Torin1 분류 문제를 숨기지 않고 본문에 적었다. 이 정도 자기 비판은 프리프린트에서
  드물고, 이 초안의 가장 큰 자산이다. mTOR 시드 절은 특히 모범적이다.
- **주장의 좁은 범위.** 중심 주장이 "이 화합물들이 이 포켓에 일관되게 결합하니
  실험해볼 만하다"로 좁혀져 있고, 어떤 화합물도 치료제 후보라고 부르지 않았다.
- **Yao 2022 하이드록실/아마이드 인용.** PMC 전문에서 문장 그대로 확인됐다.
  ("The hydroxyl terminus of NAT is adjacent to the amide group of NAM and NMN.")
- **방법의 투명성.** 프로토콜, 박스, 체크포인트, 타임아웃, 미완료 기록이 구체적이다.
  재현에 필요한 정보가 대부분 있다.
- **제목과 초록의 정직함.** 제목에 "hypothesis-generating screen"이 들어 있고,
  초록이 검증 실패를 결과의 일부로 밝힌다.

**최종 판정:** 지금 상태로는 게시 불가. 그러나 과학적 치명상은 없고, 차단 문제는
전부 1~2일 안에 고칠 수 있는 것들이다. 아래 §6의 1~4번(필수)을 마친 뒤에는
bioRxiv/chemRxiv 게시가 정당한 수준이 된다. 5~9번(권장)까지 마치면 저널 심사에도
버틸 만한 강도가 된다. 실험 검증이 없다는 점은 프리프린트의 한계로 남지만,
그 자체는 게시를 막는 이유가 아니다 — 프리프린트는 가설을 공개하는 곳이기 때문이다.

---

## 6. 고치는 데 필요한 다음 작업 목록 (우선순위 순)

| 우선순위 | 작업 | 구체적 방안 | 예상 난이도 |
|---|---|---|---|
| 1 (필수) | 참고문헌 전수 수정 + [TO VERIFY] 해소 | §2–§3의 올바른 값으로 교체. 문헌 2는 Khan et al., Nat Struct Mol Biol 2006, 13, 582–588, DOI 10.1038/nsmb1105로 교체. 문헌 3 DOI를 10.1038/s41467-019-11078-z로 교체하고 제목을 "Boosting NAD+ with a small molecule that activates NAMPT"로 수정. 문헌 4·5·6·9·11·12 제목을 실제 제목으로 교체(§3 표 참조). 문헌 10 제목 뒷부분 추가. 문헌 1·13 권·쪽 채우기. 문헌 15에 Vina/Meeko/RDKit 정식 인용 추가. 저자 관련 3건은 사용자가 확인. 머리말 주석의 거짓 주장 삭제. | 쉬움 (1시간 이내, 새 계산 없음) |
| 2 (필수) | NAMPT 분류기 재보정 + 저장 포즈 재분석 | 결함이 확인된 "NAM까지 최소 거리 < 4.0 Å → 저해제 유사" 규칙을 고친다. 후보 규칙: (i) 4.0 Å 안에 들어가는 원자가 2개 이상일 때만 저해제 유사, (ii) NAM 중심까지의 거리 기준, (iii) 뉴클레오베이스 포켓 점유 면적 기준. `phase3/results/screen_8DSC/contacts.json`의 저장 포즈로 52개 전부를 새 규칙으로 재분류하고, 구·신 분류를 대조표로 보고한다. 상위 3개가 바뀌는지 확인한다. 새 규칙에서도 NAT가 오분류되면 그 규칙도 버리고 다른 규칙을 쓴다. | 쉬움 (2–3시간, 새 도킹 없음 — 저장된 포즈 분석만) |
| 3 (필수) | 작은 사실·서술 오류 수정 | "11 of 12" → "12 of 12". "extends healthspan in preclinical models" → "increases NAD+ and shows neuroprotective efficacy in a mouse CIPN model (Yao 2022) and elevates liver NAD+ in mice (Gardell 2019)". Discussion "independently weak" 문장 수정 (mTOR 쪽 증거는 견고함을 인정하고, 약한 것은 NAMPT 쪽임을 명시). "most consistent" → "among the most consistent". Abstract 시드 문장을 "the top candidates' ranking"으로 한정. 물 없는 우르솔산의 2.82 Å 중심 이동을 명시. 8DSC/4JT5 박스 중심 좌표를 Methods에 숫자로 추가. | 쉬움 (1시간 이내) |
| 4 (권장·높음) | NAMPT 시드 강건성 검사 | 상위 3개(SRT1720·CB30865·우르솔산) + 기준 2개(NP-A1-R·NAT)를 5개 명시적 시드로 8DSC v3에 재도킹한다(mTOR 시드 검사와 동일 설계). 시드별 최상위 점수 분포·NAM 거리·분류를 보고하고, 순위가 시드에 흔들리는지 판정한다. | 쉬움 (35회 도킹, 3단계 속도 기준 1시간 이내) |
| 5 (권장·높음) | 두 번째 스코어링 함수로 재평가 | (i) Vinardo: Vina `--scoring vinardo` 옵션으로 NAMPT 게이트 포즈(NP-A1-R·NAT)와 mTOR 상위 포즈를 재평가한다. 결정 자세가 Vinardo에서는 1위가 되는지 확인한다. (ii) GNINA CNN 스코어: 설치가 필요하고 시간이 더 걸리나, 결정 자세 판정의 가장 강한 검증이다. Vinardo부터 하고, 결과에 따라 GNINA를 결정한다. | 중간 (Vinardo 반나절, GNINA 설치 포함 1일) |
| 6 (권장·중간) | 디코이 농축 테스트 (mTOR) | 알려진 ATP-경쟁적 저해제 12개에 대해 성질이 맞는 디코이(분자량·logP·전하가 비슷한 비활성 화합물)를 DUD-E 방식으로 생성하거나, 라이브러리 내 비저해제를 대조군으로 써서 ROC AUC·상위 10% 농축률을 계산한다. "알려진 저해제가 상위에 올랐다"는 주장을 정량화한다. | 중간 (반나절–1일, 디코이 생성 포함) |
| 7 (권장·중간) | SRT1720 컨포머 앙상블 확대 | SRT1720의 ETKDG 컨포머를 5개에서 20개로 늘려 8DSC에 도킹하고, 활성화제-유사 모드의 빈도를 잰다. 20개 중 1~2개만 활성화제-유사면 2위 자격을 재검토하고, 5개 이상이면 2위를 유지한다. CB30865·우르솔산도 같은 앙상블로 확인하면 더 좋다. | 쉬움 (20회 도킹, 1시간 이내) |
| 8 (권장·중간) | mTOR 상위 후보 4JSX/4JT6 교차 검증 | 상위 3개(SRT1720·다사티닙·제니스테인)를 Torin2 구조 4JSX(3.5 Å)와 PI-103 구조 4JT6(3.6 Å)에 도킹해 4JT5 결과와 점수·힌지 접촉이 일치하는지 확인한다. 해상도가 낮아 참고용으로만 쓴다. | 쉬움 (6회 도킹, 1시간 이내) |
| 9 (게시 전 필수) | 그림·보충자료·데이터/코드 공개 | Figure 1–5 파일 생성 및 범례 대조. Supplementary Tables S1–S3 + Data S1 작성. 도킹 출력(포즈·에너지·분류·ADMET)과 스크립트를 공개 저장소에 올리고 링크를 Data/Code availability에 삽입. 저자·소속·교신 정보 확정. | 중간 (반나절) |
| 10 (게시 전 필수) | 최종 숫자 대조 | §1의 대조를 수정 후 초안에 대해 한 번 더 반복한다. 특히 재보정된 분류(항목 2)와 수정된 참고문헌(항목 1)이 본문·표·초록에 일관되게 반영됐는지 확인한다. | 쉬움 (1시간 이내) |

---

## 부록: 감사에 쓴 근거

- 초안: `~/workspace/goals/goal-5/files/preprint-draft.md`
- 근거: `~/workspace/longevity-screening/results/nampt_rear_channel/nampt_rear_channel_summary.md`,
  `results/mtor_4JT5_summary.md`, `results/target_survey_20261211.md`,
  `phase3/results/supplementary/supplementary_summary.md`, `results/validation_summary.md`,
  `results/nampt_pilot/nampt_pilot_summary.md`, `phase3/results/screen_8DSC/summary_full.json`,
  `mtor/results/screen_4JT5/summary_full.json`, `mtor/results/seed_robustness/analysis.json`,
  `results/phase3_admet.csv`, `results/phase3_admet_extra.csv`, `mtor/results/mtor_admet.csv`
- 외부 확인: PubMed(35459935, 36746631, 8278812, 20061378, 26657143, 24352254, 26134520,
  26109052, 23636326), RCSB PDB(1HVR, 2GVJ, 8DSC, 8TM7, 4JT5, 4CFE, 4ZZH, 4ZZJ, 5BTR),
  PMC(9160276, 10935581, 6642140, 4512754, 4762215), Nature/Nat Commun 원문.
- 초안은 수정하지 않았다. 이 감사 파일만 새로 작성했다.
