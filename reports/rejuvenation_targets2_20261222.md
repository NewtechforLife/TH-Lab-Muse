# 노화 되돌림 표적 2차 조사 — 새 표적 순위와 게이트 판단

**작성:** 2026-12-22. **성격:** 표적 조사 간략 보고서. 스크리닝·게이트 시험은 하지 않았다.
**제외:** SIRT6, DOT1L, HDAC1/2, EZH2, LSD1/KDM1A, TET, DNMT, 부분 리프로그래밍 OSK (1차 조사에서 처리됨).
**전제:** 도킹은 결합 가설만 만든다. 되돌림 여부는 세포·동물 실험으로만 판정되며, 아래 표적은 전부 가설 단계다. 기존 본문 가설 2개(AMPK 오자니모드, BCL-xL 네타르수딜)는 이 조사로 바뀌지 않는다.

## 한 줄 결론

새 표적 중 **15-PGDH(HPGD) 저해**가 1순위다. 늙은 생쥐에서 작은 분자 저해제로 근육 질량·힘·운동 수행이 실제로 회복된 동물 근거가 있고, 저해제 결합 구조와 나노몰 대조군이 있어 게이트 시험이 가능하다. 다만 PGE2를 올리는 기전 자체에 종양 촉진 우려가 있어, 후보를 바꿔도 남는 장벽이다. 나머지는 근거가 체외·조직 한정(p38α)이거나 전신 투여 동물 근거가 있어도 계열 독성이 큰 경우(TGFBR1), 리프로그래밍 한정(EHMT2), 염증 완화 수준(NLRP3, KEAP1), 구조·대조군 부족(eIF2B, GPR17)이라 후순위다.

## 1. 표적별 평가

| 순위 | 표적·방향 | 되돌림 근거 | 구조·대조군 | 핵심 장벽 | 판정 |
|---|---|---|---|---|---|
| 1 | **15-PGDH(HPGD) 저해** | 늙은 생쥐(>24개월)에 저해제 SW033291을 1개월 투여해 근육 질량·힘·운동 수행 회복, PGE2를 젊은 수준으로 복원(Palla et al., *Science* 2021). 유전적 억제도 같은 방향 | 사람 15-PGDH+저해제 SW209415 cryo-EM 8CVN(2.4Å), 두 번째 저해제 구조 8CWL, NADH 결합 native 구조 8FD8(3.3Å). 대조군 SW033291(Kiapp 약 0.1nM, Zhang et al., *Science* 2015), SW209415 | PGE2 상승의 종양 촉진 우려: 15-PGDH 결손 생쥐는 대장 종양 감수성 증가(Myung et al., *PNAS* 2006). 만성 전신 저해 안전성 미확립. 승인 약물 중 알려진 15-PGDH 저해제 없음 | **게이트 시험 가능, 1순위** |
| 2 | p38α/β(MAPK14/11) 저해 | 늙은 생쥐 근육 줄기세포를 체외에서 p38 저해+부드러운 하이드로겔로 확장해 이식 후 근육 힘 회복(Cosgrove et al., *Nat Med* 2014). 단, 전신 투여로 늙은 동물을 되돌린 근거는 아님 | 사람 p38α+SB203580 구조 3GCP(2.25Å) 등 다수. 대조군 SB203580, SB202190 | 임상 p38 저해제 다수가 간·피부 독성과 효능 부족으로 중단. 키나아제라 승인 약물 스크리닝에서 비특이 키나아제 저해제가 상위권을 채울 가능성 큼(기존 스크리닝에서 반복 확인) | 조건부 2순위 |
| 3 | TGFBR1(ALK5) 저해 | TGF-β 수용체 키나아제 저해제 전신 투여가 늙은 생쥐 근육 재생 개선(Carlson et al., *Aging Cell* 2009). 화학 리프로그래밍 칵테일 성분(RepSox)의 표적이기도 함 | 사람 TGFBR1+SB431542 구조 3TZM(1.7Å). 대조군 SB431542, galunisertib | 동물에서 심장 판막 병변이 계열 독성으로 보고돼 간헐 투여가 필요했음. TGF-β는 종양 억제·면역 조절에도 관여해 장기 저해 위험. 승인 약물 없음 | 조건부 3순위 |
| 4 | EHMT2(G9a)/EHMT1(GLP) 저해 | G9a 저해제 BIX-01294가 리프로그래밍 효율을 높이고 Sox2 대체 가능(Shi et al., *Cell Stem Cell* 2008). 늙은 동물 기능 회복 근거는 없음 | 사람 EHMT2 SET 도메인+저해제 구조 다수(예: 5VSE 1.6Å, SAM 동시 결합). 대조군 BIX-01294, UNC0642 | 후성유전 광범위 변화, 발생·암 관련. 기질 자리 저해제는 SAM 결합 상태를 전제해 도킹 조건 설정이 까다로움. 승인 약물 없음 | 보류에 가까움 |
| 5 | NLRP3 저해 | MCC950이 조로증 생쥐 수명 연장(González-Dominguez et al., *EMBO Mol Med* 2021), 중년 생쥐 신장 노화 지표 개선(Kaverina et al., *Aging* 2023) 보고. 다만 염증 완화이지 되돌림 입증은 아님 | 사람 NLRP3 NACHT+NP3-146 구조 7ALV(2.8Å). 대조군 MCC950, NP3-146 | MCC950은 간 독성으로 임상 중단. 승인된 직접 NLRP3 저해제 없음. 개발 경쟁이 치열해 신규성 낮음 | 후순위 |
| 6 | eIF2B 활성화(ISR 저해) | ISRIB가 늙은 생쥐 기억 저하를 되돌리고 해마 신경세포 지표를 회복(Krukowski et al., *eLife* 2020). 인지 한정 | 사람 eIF2B+ISRIB cryo-EM 6EZO(4.1Å), 7L7G(3.0Å). 대조군은 ISRIB 계열뿐이라 판별력 점검용 활성 집합이 빈약 | 결합이 활성화를 보장하지 않음(하위단위 경계 접착 기전). 스트레스 반응 억제의 장기 안전성 미확립. 승인 약물 재활용 근거 없음 | 후순위 |
| 7 | KEAP1 저해 → NRF2 활성화 | 산화 스트레스 방어 강화 근거는 있으나, 늙은 동물 되돌림·수명 근거는 약함 | KEAP1 Kelch 도메인+소분자 구조 존재(예: 7OFF). 대조군 ML334 등 PPI 저해제 | 얕고 전하가 많은 PPI 주머나라 Vina 판별력 우려. NRF2 과활성은 암세포 생존에도 유리. 승인 약물 omaveloxolone은 공유결합 기전이라 Kelch 도킹 대조군으로 부적합 | 후순위 |
| 8 | GPR17 길항 | 몬테루카스트가 늙은 쥐 학습·기억과 해마 신경생성 회복, 효과가 GPR17 억제를 통해 매개됨(Marschallinger et al., *Nat Commun* 2015) | 길항제 결합 비활성 구조를 확인하지 못함. 대조군은 몬테루카스트 자체 | 이미 승인 약물(몬테루카스트)이 있어 스크리닝 신규성 낮음. 몬테루카스트는 신경정신계 중대 경고(boxed warning) 보유 | 보류 |

## 2. 1순위 15-PGDH 게이트 시험 가능 여부

**가능하다.** 조건은 다음과 같이 잡아야 한다.

- **구조:** 8CVN(사람 15-PGDH 이량체 + SW209415 + NADH, 2.4Å)을 1차 수용체로 쓴다. 보조인자 NADH를 제거하지 않는다. 단, 생리 상태의 보조인자는 NAD+와 NADH가 오가므로, 어느 상태를 기준으로 삼았는지 프로토콜에 명시하고 결론에 한계로 남긴다.
- **게이트:** SW209415를 빼서 다시 도킹하고, 사전 선언 기준(1위 포즈 RMSD ≤2.0Å)을 여러 시드에서 확인한다. 설폭사이드 입체화학을 PDB 화학 성분 기록과 대조해 템플릿을 만든다. 활성형은 (+)-거울상체로 보고돼 있어 거울상체를 바꿔 쓰면 게이트가 무의미해진다.
- **유도적합 편향:** 8CVN은 저해제가 뚜껑(lid) 도메인을 닫은 구조다(Huang et al., *Nat Commun* 2023). 이 구조로 스크리닝하면 뚜껑을 닫는 골격에 유리하고, 다른 방식으로 결합하는 화합물은 놓칠 수 있다. NADH 결합 native 구조 8FD8(3.3Å)과의 비교. 단, 8CVN과 8FD8 모두 NADH 결합 상태라 보조인자 상태 차이는 이 비교로 분리되지 않으며, 비교는 저해제 유무에 따른 뚜껑 상태 차이로 한정된다, 두 번째 저해제 구조 8CWL 교차 도킹으로 편향을 기록해야 한다.
- **판별력 점검:** 대조군(SW033291, SW209415, SW222746 등 알려진 저해제)과 물성 맞춤 디코이로 AUC를 먼저 재고, 판별력이 없으면 스크리닝하지 않는다.
- **가치 판단:** 근감소증은 고령 인구 전체의 문제라, 승인 약물에서 15-PGDH 저해 골격을 찾으면 실험실이 싸게 시험할 수 있는 가설이 된다. 반대로 종양 촉진 우려는 표적 기전 장벽이라 후보를 바꿔도 사라지지 않으며, 단기·간헐 투여 가설로만 성립한다. 이 장벽을 보고서 첫머리에 명시하지 않으면 스크리닝 가치가 과장된다.

## 3. 가치 판단과 다음 단계 제안

되돌림 표적은 성공 시 영향력이 크지만, 이번 조사에서 늙은 동물에서 작은 분자 전신 투여로 근육 기능 회복까지 확인되고 계열 독성 장벽이 상대적으로 작은 새 표적은 15-PGDH뿐이다. TGFBR1도 전신 투여 동물 근거가 있으나 심장 판막 병변 계열 독성을 순위에서 무겁게 반영했다. 나머지는 근거 단계가 낮거나(체외·리프로그래밍·염증 완화), 이미 승인 약물이 있거나(GPR17), 임상 독성 이력이 있어(p38, NLRP3) 같은 계산을 반복해도 결정이 바뀌기 어렵다.

제안: **15-PGDH 게이트+판별력 점검까지만** 진행하고, 통과할 때만 승인 약물 스크리닝 여부를 다시 결정한다. 게이트 실패 시 표적을 접는 게 아니라 도구-주머니 부적합으로 기록한다.

## 참고 문헌 (원본 확인한 것만)

- Palla AR et al. Inhibition of prostaglandin-degrading enzyme 15-PGDH rejuvenates aged muscle mass and strength. *Science* 2021;371(6528):eabc8059. DOI 10.1126/science.abc8059, PMID 33303683.
- Zhang Y et al. Inhibition of the prostaglandin-degrading enzyme 15-PGDH potentiates tissue regeneration. *Science* 2015;348(6240):aaa2340. DOI 10.1126/science.aaa2340. (SW033291 Kiapp 0.1nM)
- Myung SJ et al. 15-Hydroxyprostaglandin dehydrogenase is an in vivo suppressor of colon tumorigenesis. *PNAS* 2006;103(32):12098–12102. DOI 10.1073/pnas.0603235103, PMID 16880406.
- González-Dominguez A et al. Inhibition of the NLRP3 inflammasome improves lifespan in animal murine model of Hutchinson-Gilford progeria. *EMBO Mol Med* 2021;13:e14012. PMID 34448355.
- Kaverina N et al. Inhibiting NLRP3 signaling in aging podocytes improves their life- and health-span. *Aging* 2023;15(14):6658–6689. DOI 10.18632/aging.204897, PMID 37487005.
- Huang W et al. Small molecule inhibitors of 15-PGDH exploit a physiologic induced-fit closing system. *Nat Commun* 2023;14:784. DOI 10.1038/s41467-023-36463-7. (8CVN, 8CWL, 8FD8)
- Cosgrove BD et al. Rejuvenation of the muscle stem cell population restores strength to injured aged muscles. *Nat Med* 2014;20(3):255–264. DOI 10.1038/nm.3464, PMID 24531378.
- Carlson ME et al. Relative roles of TGF-β1 and Wnt in the systemic regulation and aging of satellite cell responses. *Aging Cell* 2009;8(6):676–689. DOI 10.1111/j.1474-9726.2009.00517.x.
- Shi Y et al. A combined chemical and genetic approach for the generation of induced pluripotent stem cells. *Cell Stem Cell* 2008;2(6):525–528.
- Krukowski K et al. Small molecule cognitive enhancer reverses age-related memory decline in mice. *eLife* 2020;9:e62048. DOI 10.7554/eLife.62048, PMID 33258451.
- Marschallinger J et al. Structural and functional rejuvenation of the aged brain by an approved anti-asthmatic drug. *Nat Commun* 2015;6:8466. DOI 10.1038/ncomms9466.
- Zyryanova AF et al. Binding of ISRIB reveals a regulatory site in the nucleotide exchange factor eIF2B. *Science* 2018;359:1533–1536. DOI 10.1126/science.aar5129, PMID 29599245. (6EZO)
- 확인 못 한 것: GPR17 길항제 결합 구조의 존재 여부(확인 범위에서 찾지 못함), 15-PGDH 저해제의 사람 장기 안전성, 승인 약물 중 15-PGDH 저해 활성을 가진 약물의 존재 여부(스크리닝 전에는 알 수 없음).
