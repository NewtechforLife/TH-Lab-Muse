# 되돌림 표적 조사 5차 (2026-12-27)

## 범위와 방법

- 등록부 44개 표적과 겹치지 않는 신규 표적만 평가했다. 기존 표적의 같은 경로 하류인 경우(S6K1은 mTOR 하류, STING1은 cGAS 하류) 중복성을 감점 요인으로 명시했다.
- 문헌 델타 검색 구간은 마지막 검색일(2026-12-25)에서 겹침 2개월을 뺀 2026-10-25 이후이며, 신규 표적은 전체 검색했다. 검색어·데이터베이스는 등록부 search_log에 기록했다.
- 델타 구간에서 기존 등록부 표적의 판정을 바꿀 새 근거는 확인하지 못했다. 다만 STING1은 승인 약물 오마벨록솔론의 STING 분해 작용이 2026년 보고돼, 승인 약물 스크리닝 시 재발견 위험이 커졌다.
- 순위 기준은 늙은 동물에서 기능을 되돌린 근거, 작은 분자 도킹 가능성(구조·대조군), 후보를 바꿔도 남는 기전 장벽, 승인 약물 재발견이 아닌 신규성이다. 기대치는 솔직히 부록 수준이 상한이다.

## 순위 요약

| 순위 | 표적·방향 | 동물 근거 | 구조·대조군 | 기전 장벽 | 기대치 |
|---|---|---|---|---|---|
| 1 | STING1 저해 | 26개월 생쥐 약물 저해로 염증·신장·인지·운동 회복 | CDN 포켓 구조·SN-011, 단 공결정 없음·이합체 포켓 | 항바이러스 면역 억제, cGAS와 경로 중복, 오마벨록솔론 재발견 | 부록 후보 가능, 신뢰도 낮음 |
| 2 | ACMSD 저해 | NAD+ 상승·미토콘드리아 개선, 단 늙은 동물 기능 회복은 아님 | TES-1025 복합체 7PWY, Ki 0.85nM | 간·신장 한정, Zn 금속 점수 한계, 키누레닌 경로 교란 | 부록 후보 가능, 조직 한정 |
| 3 | HSD11B1 저해 | 늙은 생쥐 단기 투여 기억 개선 | 구조 다수, 카르베녹솔론 복합체 2BEL | 뇌·인지 한정, HPA 축 보상, 전신 되돌림 근거 없음 | 부록 후보 가능, 조직 한정 |
| 4 | RPS6KB1(S6K1) 저해 | 유전자 제거 수명 연장(암컷), 간 염증 완화 | PF-4708671 복합체 3WE4 | 예방형 유전자 근거, mTOR 경로 중복, 키나아제 선택성 | 후순위 |
| 보류 | USP14 저해 | 초파리 수명·운동 개선, 늙은 생쥐 근거 없음 | IU1 계열 공결정 | 신경독성·운동신경 결손, 포유류 노화 근거 부족 | 보류 |
| 보류 | RUBCN 저해 | 벌레·파리 수명, 생쥐 조직 표현형 | 단백질 상호작용, 포켓·저해제 없음 | 지방조직에서는 방향 반대 | 도킹 부적합에 가까움 |
| 보류 | BCKDK 저해 | 대사·심부전 모델, 늙은 동물 되돌림 아님 | BT2 등 저해제 | 전신 결손 성장·신경 문제, BCAA 필수성 | 보류 |
| 보류 | IDO1 저해 | 질환·수술 모델 중심 | 구조·저해제 풍부 | 늙은 동물 되돌림 근거 약함, 면역 조절 | 보류 |
| 보류 | ROCK1/2 저해 | 손상 모델 중심 | 구조·파수딜 등 | 저혈압, 승인 약물 재발견 | 보류 |

## 1순위: STING1 저해

- 근거: 26개월 생쥐에 STING 저해제 H-151을 투여하면 노화 관련 염증·인터페론 신호가 줄고 신장 손상 지표, 신체 기능과 인지 기능이 개선됐다(Gulen et al., Nature 2023). 유전자 제거도 같은 방향이었다. 늙은 동물에서 약물로 기능을 되돌린 근거라는 점에서 이번 라운드에서 가장 강하다.
- 주의: H-151은 막 영역 Cys91에 공유결합하는 저해제라, CDN 결합 포켓 도킹의 대조군으로 그대로 쓸 수 없다. 비공유 길항제 SN-011은 CDN 포켓을 차지해 열린 비활성 상태를 고정하지만(Hong et al., PNAS 2021), 공결정 구조가 아니라 도킹 모델이 근거다. 이합체 포켓에 리간드가 2개 들어가는 결합 양식도 보고돼 있어 게이트 리간드 선택이 까다롭다.
- 신규성 문제: 승인 약물 오마벨록솔론이 2026년 STING 분해제로 보고됐고 늙은 생쥐 염증 표현형도 개선했다(Zhou et al., Nat Commun 2026). 승인 약물 라이브러리에 오마벨록솔론이 포함돼 있으면 스크리닝 상위권 재발견은 신규 가설이 아니다. 사전 조건에 오마벨록솔론을 알려진 작용으로 제외한다고 선언해야 한다.
- 장벽: STING은 바이러스 방어의 핵심이라 전신 저해의 감염 위험은 후보를 바꿔도 남는다. 또 cGAS가 이미 조건부 2순위로 등록돼 있어 같은 경로를 두 번 파는 셈이다. 단기·간헐 가설로만 성립한다.
- 제안: 게이트+판별력 시험만 먼저 하고, 스크리닝은 그 결과를 보고 다시 결정한다. 기대치는 부록 수준이다.

## 2순위: ACMSD 저해

- 근거: ACMSD를 막으면 de novo NAD+ 합성이 늘어 미토콘드리아 기능이 좋아지고, 급성 신장 손상·지방간 모델에서 장기 기능이 보존됐다(Katsyuba et al., Nature 2018). 다만 늙은 동물에서 기능을 되돌렸다는 직접 근거는 아니고, 손상 모델 보호가 중심이다.
- 구조·대조군: 사람 ACMSD-TES-1025 복합체 7PWY가 있고 TES-1025의 Ki는 0.85nM이다(Cianci et al., Front Mol Biosci 2022). 게이트 시험이 가능하다. 단 촉매 부위 Zn2+ 배위를 Vina 계열 점수가 제대로 다루지 못해 판별력이 약할 수 있다.
- 장벽: ACMSD는 주로 간·신장에 있어 전신 되돌림이 아니라 조직 한정 NAD+ 상승 가설이다. 키누레닌 경로 분기점을 건드리므로 대사 교란은 후보 교체로 사라지지 않는다.
- 기대치: 부록 수준, 조직 한정.

## 3순위: HSD11B1 저해

- 근거: 늙은 생쥐에 선택적 HSD11B1 저해제를 단기 투여하면 공간기억이 개선됐고(Sooy et al., J Neurosci 2010), 인지 저하 늙은 생쥐에서도 기억 개선이 보고됐다(Sooy et al., Endocrinology 2015). 세포 안 글루코코르티코이드 재생을 줄이는 기전이다.
- 구조·대조군: 사람 HSD11B1 구조가 다수 있고 카르베녹솔론 복합체 2BEL이 있다. 게이트 시험이 가능하다. 단 카르베녹솔론은 크고 비선택적이라 대조군으로는 얇다.
- 장벽: 근거가 뇌·인지 한정이라 전신 되돌림 가설은 성립하지 않는다. 전신 저해 시 HPA 축 보상과 대사 영향은 후보를 바꿔도 남는다.
- 기대치: 부록 수준, 조직 한정.

## 4순위: RPS6KB1(S6K1) 저해

- 근거: S6K1 유전자 제거는 암컷 생쥐 수명을 늘리고 노화 병리를 줄였으며(Selman et al., Science 2009), 늙은 간 염증을 완화했다(Gallage et al., Nat Aging 2024). 다만 평생 유전자 제거의 예방형 근거라 늙은 뒤 약물로 되돌리는 근거와는 다르다.
- 구조·대조군: PF-4708671 복합체 3WE4가 있어 게이트 시험은 가능하다.
- 장벽: mTOR 하류라 이미 다룬 경로와 중복되고, 키나아제 선택성 문제와 근육·면역 영향이 남는다. 후순위로 둔다.

## 보류·부적합

- USP14 저해: IU1이 초파리 수명과 운동을 개선했으나(Lim et al., Autophagy 2024) 늙은 생쥐 근거가 없고, USP14 결손은 운동신경 결손과 연결되며 IU1 신경독성 보고도 있다. 보류.
- RUBCN 저해: 벌레·파리 수명 연장과 생쥐 조직 표현형이 있으나(Nakamura et al., Nat Commun 2019) 단백질 상호작용 표적이라 작은 분자 포켓과 저해제가 없고, 지방조직에서는 Rubicon 감소가 오히려 대사 장애를 일으켜 방향이 조직마다 다르다. 도킹 부적합에 가깝다.
- BCKDK 저해: BT2 등 저해제가 대사·심부전 모델에서 유효하나 늙은 동물 되돌림 근거가 아니고, 전신 결손은 성장·신경 문제를 일으킨다. 보류.
- IDO1 저해: 구조와 저해제는 풍부하나 근거가 질환·수술 모델 중심이라 늙은 동물 되돌림으로 보기 어렵다. 보류.
- ROCK1/2 저해: 손상 모델 중심이고 저혈압 장벽과 승인 약물 재발견 문제가 있다. 보류.

## 결론

쉽게 말해, 이번 라운드에서 가장 강한 새 표적은 STING1 저해입니다. 늙은 생쥐에서 약물로 염증과 기능이 회복됐기 때문입니다. 그래도 항바이러스 면역 장벽, cGAS와 같은 경로라는 중복, 승인 약물 오마벨록솔론 재발견 위험 때문에 기대치는 부록 수준입니다. 본문 가설 2개(오자니모드·네타르수딜)는 그대로입니다.

제안: STING1 게이트+판별력 시험만 먼저 진행하고 스크리닝 여부는 결과를 보고 결정합니다.

## 참고문헌

- Gulen MF et al. cGAS-STING drives ageing-related inflammation and neurodegeneration. Nature. 2023;620:374-380. DOI: 10.1038/s41586-023-06373-1 PMID: 37532932
- Hong Z et al. STING inhibitors target the cyclic dinucleotide binding pocket. Proc Natl Acad Sci USA. 2021;118(24):e2105465118. DOI: 10.1073/pnas.2105465118 PMID: 34099558
- Zhou J et al. Omaveloxolone functions as a molecular crowbar-like degrader of STING to alleviate aging-related inflammation. Nat Commun. 2026;17:11202. DOI: 10.1038/s41467-026-77760-1 PMID: 42957659
- Katsyuba E et al. De novo NAD+ synthesis enhances mitochondrial function and improves health. Nature. 2018;563:354-359. DOI: 10.1038/s41586-018-0645-6 PMID: 30356218
- Cianci M et al. Structural Basis of Human Dimeric α-Amino-β-Carboxymuconate-ε-Semialdehyde Decarboxylase Inhibition With TES-1025. Front Mol Biosci. 2022;9:834700. DOI: 10.3389/fmolb.2022.834700 PMID: 35463964
- Sooy K et al. Partial deficiency or short-term inhibition of 11beta-hydroxysteroid dehydrogenase type 1 improves cognitive function in aging mice. J Neurosci. 2010;30(41):13867-13872. DOI: 10.1523/JNEUROSCI.2783-10.2010 PMID: 20943927
- Sooy K et al. Cognitive and Disease-Modifying Effects of 11β-Hydroxysteroid Dehydrogenase Type 1 Inhibition in Male Tg2576 Mice, a Model of Alzheimer's Disease. Endocrinology. 2015;156(12):4592-4603. DOI: 10.1210/en.2015-1395 PMID: 26305888
- Selman C et al. Ribosomal protein S6 kinase 1 signaling regulates mammalian life span. Science. 2009;326(5949):140-144. DOI: 10.1126/science.1177221 PMID: 19797661
- Gallage S et al. Ribosomal S6 kinase 1 regulates inflammaging via the senescence secretome. Nat Aging. 2024;4(11):1544-1561. DOI: 10.1038/s43587-024-00695-z PMID: 39210150
- Lim JJ et al. Pharmacological inhibition of USP14 delays proteostasis-associated aging in a proteasome-dependent but foxo-independent manner. Autophagy. 2024;20(12):2752-2768. DOI: 10.1080/15548627.2024.2389607 PMID: 39113571
- Nakamura S et al. Suppression of autophagic activity by Rubicon is a signature of aging. Nat Commun. 2019;10:847. DOI: 10.1038/s41467-019-08729-6 PMID: 30783089
