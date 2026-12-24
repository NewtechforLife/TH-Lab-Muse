# 노화 되돌림 표적 3차 조사 — 새 표적 순위와 게이트 판단

**작성:** 2026-12-24. **성격:** 표적 조사 간략 보고서. 스크리닝·게이트 시험은 하지 않았다.
**제외:** 등록부(`target_registry.json`)의 기존 26개 표적 전부 (AMPK, BCL-xL, mTOR, NAMPT, SIRT1, GLS1, CD38, HSP90, GSK3β, PARP1, SIRT6, DOT1L, HDAC1/2, EZH2, LSD1/KDM1A, TET, DNMT, OSK, 15-PGDH, p38α, TGFBR1, EHMT2, NLRP3, eIF2B, KEAP1, GPR17).
**전제:** 도킹은 결합 가설만 만든다. 되돌림 여부는 세포·동물 실험으로만 판정되며, 아래 표적은 전부 가설 단계다. 본문 가설 2개(AMPK 오자니모드, BCL-xL 네타르수딜)는 이 조사로 바뀌지 않는다.

## 한 줄 결론

새 표적 중 **KAT7(HBO1/MYST2) 저해**가 1순위다. 늙은 생쥐에서 유전자 불활성화로 건강수명·수명이 연장된 동물 근거가 있고, 저해제 결합 결정 구조(6MAJ, 2.14Å)와 나노몰 대조군(WM-3835)이 있어 게이트 시험이 가능하다. 다만 동물 근거는 간 중심 유전자 치료이고 작은 분자 전신 투여로 수명을 늘린 근거는 아직 없으며, KAT7은 조혈·DNA 복제에 필요해 만성 전신 저해 독성이 후보를 바꿔도 남는 장벽이다. 2순위는 cGAS 저해(늙은 생쥐 기능 개선 근거, 구조·대조군 있으나 항바이러스 면역 장벽), 나머지는 체외·이식 한정(Cdc42), 조로 모델 한정(PAI-1), 이미 승인 약물 존재(MEK1/2), 질병 모델 한정(USP30, SARM1), 펩타이드·항체 방식이라 도킹 부적합(FOXO4–p53, CD22)이다.

## 1. 표적별 평가

| 순위 | 표적·방향 | 되돌림 근거 | 구조·대조군 | 핵심 장벽 | 판정 |
|---|---|---|---|---|---|
| 1 | **KAT7(HBO1) 저해** | 게놈 전체 CRISPR 스크린에서 세포 노화 촉진 유전자 1위로 확인. 늙은 생쥐(20개월)에 렌티바이러스 Cas9/sg-Kat7를 정맥 투여하자 간에서 노화세포·SASP 감소, 악력·행동 개선, 수명 연장. 조로 생쥐(Zmpste24 결손)에서도 수명 연장(Wang et al., *Sci Transl Med* 2021). 저해제 WM-3835는 사람 간세포 노화를 완화 | 사람 KAT7–BRPF2 + WM-3835 복합체 6MAJ(2.14Å), 아세틸-CoA 자리 결합. 대조군 WM-3835(KAT7 IC50 약 30nM), WM-1119(KAT7 약함, 선택성 대조) | 동물 근거가 간 중심 유전자 불활성화라 전신 작은 분자 효과와 다를 수 있음. KAT7은 백혈병 줄기세포 유지·DNA 복제·조혈에 필요해 만성 저해 시 골수 독성 우려. WM-3835는 KAT6A도 강하게 저해해 선택성 문제 | **게이트 시험 가능, 1순위** |
| 2 | cGAS 저해 (STING 아님) | cGAS–STING 차단이 늙은 생쥐 여러 장기·뇌의 노화 염증을 줄이고 조직 기능·지구력을 개선(Gulen et al., *Nature* 2023). 조로 모델에서도 수명 연장 보고 | 사람 cGAS 촉매 도메인 + RU.521 구조 6O47, 9J2X(2.29Å). 대조군 RU.521, G150, PF-06928215. 단 STING 저해제 H-151은 공유결합이라 도킹 대조군 부적합 | cGAS는 바이러스 DNA 감지의 핵심이라 만성 저해 시 감염 방어 약화. 염증 완화이지 되돌림 입증은 아님. 개발 경쟁 치열 | 조건부 2순위 |
| 3 | Cdc42 저해 | 늙은 조혈줄기세포를 체외에서 CASIN으로 처리하면 극성·H4K16ac가 젊은 수준으로 회복되고 이식 기능이 젊어짐(Florian et al., *Cell Stem Cell* 2012). 사람 늙은 조혈줄기세포에서도 재극성화 확인 | CASIN 결합 결정 구조를 확인하지 못함. GTP 자리·단백질 상호작용 표면이라 주머니 정의가 어려움. 대조군은 CASIN뿐 | 근거가 체외 처리+이식 중심. Cdc42는 세포 극성·이동에 필수라 전신 저해 독성 우려 | 보류 |
| 4 | PAI-1(SERPINE1) 저해 | Klotho 결손 조로 생쥐에서 유전 결손·저해제 TM5441 경구 투여로 수명 약 4배 연장, 장기 구조·기능 보존(Eren et al., *PNAS* 2014) | 세르핀이라 작은 분자 결합 구조 확인이 어려움. TM5441 복합체 구조를 확인하지 못함 | 조로 모델 한정, 정상 노화 근거 약함. 섬유소용해 항진으로 출혈 위험 | 보류 |
| 5 | MEK1/2 저해 | 트라메티닙 경구 투여가 늙은 생쥐 수명·건강 지표를 개선하고 라파마이신과 상가 효과 보고(*Nat Aging* 2025) | 구조·대조군 풍부. 그러나 트라메티닙·셀루메티닙 등 승인 약물이 이미 MEK 저해제 | 스크리닝 신규성 낮음(GPR17과 같은 문제). 피부·심장·안구 독성 계열 장벽 | 후순위 |
| 6 | USP30 저해 | 미토파지 제동을 풀어 파킨슨 모델에서 도파민 신경 보호. 늙은 동물 되돌림·수명 근거는 없음 | 구조·저해제(MF-094, MTX115325) 존재 | 질병 모델 한정, 되돌림 근거 부족 | 후순위 |
| 7 | SARM1 저해 | 축삭 변성 실행 효소 저해로 신경 보호. 노화 되돌림 근거는 없음 | 구조 존재하나 저해제 상당수가 공유결합·염기교환 기전. 저농도에서 오히려 신경변성을 일으키는 역설 보고 | 되돌림 근거 부족, 안전 창 문제 | 후순위 |
| 8 | FOXO4–p53 상호작용 저해 / CD22 차단 | FOXO4-DRI 펩타이드가 늙은 생쥐 체력·털·신장 기능 회복(Baar et al., *Cell* 2017). CD22 항체 차단이 늙은 생쥐 미세아교세포 탐식·인지 회복(Pluvinage et al., *Nature* 2019) | 둘 다 펩타이드·항체 방식. FOXO4–p53은 무질서 영역 상호작용이라 작은 분자 주머니가 없음 | 도킹 표적 형태가 아님 | 부적합 |

## 2. 1순위 KAT7 게이트 시험 가능 여부

**가능하다.** 조건은 다음과 같이 잡아야 한다.

- **구조:** 6MAJ(사람 KAT7–BRPF2 + WM-3835, 2.14Å)를 1차 수용체로 쓴다. BRPF2가 결합 주머니 형성에 관여하는지 구조 기록으로 먼저 확인하고, 복합체 그대로 쓸지 KAT7 단독으로 쓸지 프로토콜에 명시한다. 아세틸-CoA 복합체 6MAK를 교차 도킹 구조로 쓴다.
- **게이트:** WM-3835를 빼서 다시 도킹하고, 사전 선언 기준(1위 포즈 RMSD ≤2.0Å)을 5개 시드에서 확인한다. 설포닐하이드라자이드의 양성자화 상태를 pH 7.4 기준으로 명시한다.
- **판별력 점검:** 대조군 집합이 얇다는 것이 최대 약점이다. 알려진 KAT7 저해제(WM-3835 등 MYST 계열)와 물성 맞춤 디코이로 AUC를 먼저 재고, 판별력이 없으면 스크리닝하지 않는다. KAT6A 저해제(WM-1119)를 선택성 반례로 함께 넣어, KAT7과 KAT6A를 가르는지 확인한다.
- **가치 판단:** 세포 노화의 핵심 조절자를 승인 약물에서 찾으면 실험실이 싸게 시험할 수 있는 가설이 된다. 반대로 동물 근거가 간 유전자 불활성화이고 조혈 독성 장벽이 기전 자체에 있어, 양성이 나와도 만성 전신 투여 약으로 바로 이어지지 않는다. 단기·간헐 투여 가설로만 성립한다는 점을 첫머리에 명시해야 한다.

## 3. 가치 판단과 다음 단계 제안

3차 조사에서도 늙은 동물에서 작은 분자 전신 투여로 되돌림까지 확인된 새 표적은 없다. KAT7은 동물 수명 근거와 구조·대조군을 함께 갖춘 유일한 새 표적이지만, 근거 방식(간 유전자 치료)과 조혈 장벽을 감안하면 기대치는 15-PGDH·p38α와 같은 수준, 즉 부록 후보를 얻을 가능성이 본문 가설을 바꿀 가능성보다 크다. 그래도 게이트+판별력 점검은 싸고, 실패하면 도구-주머니 부적합으로 기록해 표적을 접지 않는 것이 맞다.

제안: **KAT7 게이트+판별력 점검까지만** 진행하고, 통과할 때만 승인 약물 스크리닝 여부를 다시 결정한다.

## 참고 문헌 (원본 확인한 것만)

- Wang W et al. A genome-wide CRISPR-based screen identifies KAT7 as a driver of cellular senescence. *Sci Transl Med* 2021;13(575):eabd2655. DOI 10.1126/scitranslmed.abd2655, PMID 33408182.
- MacPherson L et al. HBO1 is required for the maintenance of leukaemia stem cells. *Nature* 2020;577:672–676. DOI 10.1038/s41586-019-1835-6. (6MAJ, 6MAK, WM-3835)
- Gulen MF et al. cGAS-STING drives ageing-related inflammation and neurodegeneration. *Nature* 2023;620:374–380. DOI 10.1038/s41586-023-06373-1, PMID 37532932.
- Xie W et al. Human cGAS catalytic domain has an additional DNA-binding interface that enhances enzymatic activity and liquid-phase condensation. *PNAS* 2019;116:11946–11955. DOI 10.1073/pnas.1905013116, PMID 31142647. (6O47)
- Florian MC et al. Cdc42 activity regulates hematopoietic stem cell aging and rejuvenation. *Cell Stem Cell* 2012;10:520–530. DOI 10.1016/j.stem.2012.04.007, PMID 22560076.
- Eren M et al. PAI-1-regulated extracellular proteolysis governs senescence and survival in Klotho mice. *PNAS* 2014;111:7090–7095. DOI 10.1073/pnas.1321942111.
- Baar MP et al. Targeted apoptosis of senescent cells restores tissue homeostasis in response to chemotoxicity and aging. *Cell* 2017;169:132–147. DOI 10.1016/j.cell.2017.02.031, PMID 28340339.
- Pluvinage JV et al. CD22 blockade restores homeostatic microglial phagocytosis in ageing brains. *Nature* 2019;568:187–192. DOI 10.1038/s41586-019-1088-4, PMID 30944478.
- 확인 못 한 것: CASIN·TM5441의 결합 결정 구조 존재 여부(확인 범위에서 찾지 못함), KAT7 작은 분자 전신 투여의 늙은 동물 수명 효과(보고 없음), 승인 약물 중 KAT7 저해 활성을 가진 약물의 존재 여부(스크리닝 전에는 알 수 없음).
