# NAMPT 파일럿 스크리닝 결과 (2단계)

날짜: 2026-12-11 · 작업 디렉터리: `~/workspace/longevity-screening/nampt/`
결과물: `results/nampt_pilot/` (본 문서, `ranking.json`, `library.json`, `redock_energies.json`)
원본 데이터: `nampt/data/`, `nampt/results/screen/<화합물>/`, `nampt/lib/`

## 결론

- **리도킹 검증 통과 (PASS):** FK866을 NAMPT(PDB 2GVJ)에 다시 도킹한 결과, 최상위 포즈의
  결정 구조 대비 대칭-보정 RMSD **0.902 Å** (기준 ≤ 2.0 Å), 결합 점수 **−11.32 kcal/mol**.
- **파일럿 스크리닝 11/12개 화합물 완료.** 기준선 FK866 −10.81 kcal/mol에 가장 근접한 것은
  알려진 NAMPT 저해제 GNE-617(−10.27). DrugAge 화합물 중 최고는 커큐민(−9.06).
- **라파마이신은 미완료:** 이 VM에서 도킹이 끝나지 않아 중단 (아래 참고).

## 방법

- **타깃:** 인간 NAMPT 동이량체, PDB 2GVJ (2.10 Å, FK866 결합 구조). FK866은 이량체
  계면의 터널에 결합한다. 수용체는 양쪽 사슬의 ATOM 레코드만 사용했고, 물·MSE
  (셀레노메티오닌, 포켓에서 14 Å 이상 떨어짐)·리간드를 제거했다.
- **프로토콜 (1단계와 동일):** 박스 20×20×20 Å, 중심은 결정 FK866(A502) 무게중심
  (14.067, 5.591, −0.913), exhaustiveness 8, 9포즈. 도구: RDKit 2026.09.3,
  Meeko 0.8.0, AutoDock Vina 1.2.7, ProDy 2.6.1(수용체 준비용, 2단계에서 추가 설치).
- **화합물 준비:** PubChem 이성질 SMILES → RDKit ETKDGv3 3D 컨포머 1개 → MMFF 최소화 →
  Meeko PDBQT. (1단계 교훈: PDB 좌표만으로는 결합 차수가 틀리므로 SMILES 템플릿 필수.)
- **리도킹 RMSD 계산:** 1단계와 같은 방식(순열 복원 + 대칭 보정, spyrmsd).

## 1. FK866 리도킹 검증

| 항목 | 값 |
|---|---|
| 최상위 포즈 결합 점수 | −11.32 kcal/mol |
| 최상위 포즈 대칭-보정 RMSD | **0.902 Å** (일반 RMSD 1.269 Å) |
| 2위 포즈 대칭-보정 RMSD | 1.959 Å (같은 결합 모드) |
| 판정 | **PASS** (기준: 최상위 포즈 ≤ 2.0 Å) |

참고: 1단계(HIV 프로테아제) RMSD 0.505 Å보다 크다. FK866 결합에는 Asp219·Ser275와의
물-매개 수소결합이 관여하는데, 본 스크리닝에서는 물을 제거했기 때문일 수 있다.
검증 기준은 통과했으므로 물 포함 여부는 3단계에서 개선 과제로 남긴다.

## 2. 파일럿 스크리닝 순위 (Vina 결합 점수, 낮을수록 강함)

기준선: FK866 −10.814 kcal/mol (스크리닝용 ETKDG 컨포머 기준; 리도킹의 결정 구조
기준 −11.32와 약간 다른 것은 시작 컨포머가 다르기 때문이며 정상 범위다).

| 순위 | 화합물 | 역할 | 출처 | 최상위 점수 | FK866 대비 |
|---|---|---|---|---|---|
| 1 | FK866 | 기준 (NAMPT 저해제) | PubChem CID 6914657; PDB 2GVJ 리간드 DGB; ChEMBL CHEMBL566757 | −10.814 | 0.00 |
| 2 | GNE-617 | 대조군 (NAMPT 저해제) | PubChem CID 68277611; Genentech NAMPT 저해제 | −10.274 | +0.54 |
| 3 | STF-31 | 대조군 (NAMPT 저해제) | PubChem CID 984333; NAMPT 저해제 | −9.461 | +1.35 |
| 4 | 커큐민 (curcumin) | DrugAge | PubChem CID 969516; DrugAge 40건 | −9.056 | +1.76 |
| 5 | 피세틴 (fisetin) | DrugAge | PubChem CID 5281614; DrugAge 7건 | −8.715 | +2.10 |
| 6 | 케르세틴 (quercetin) | DrugAge | PubChem CID 5280343; DrugAge 37건 | −8.575 | +2.24 |
| 7 | CHS-828 | 대조군 (NAMPT 저해제) | PubChem CID 148198; 알려진 NAMPT 저해제 | −8.422 | +2.39 |
| 8 | 레스베라트롤 (resveratrol) | DrugAge | PubChem CID 445154; DrugAge 170건 | −8.188 | +2.63 |
| 9 | 아스피린 (aspirin) | DrugAge | PubChem CID 2244; DrugAge 31건 | −6.517 | +4.30 |
| 10 | 스페르미딘 (spermidine) | DrugAge | PubChem CID 1102; DrugAge 8건 | −5.212 | +5.60 |
| 11 | 메트포르민 (metformin) | DrugAge | PubChem CID 4091; DrugAge 54건 | −4.579 | +6.24 |
| — | 라파마이신 (rapamycin) | DrugAge | PubChem CID 5284616; DrugAge 37건 | 미완료 | — |

- DrugAge 등재 확인: HAGR DrugAge 공식 데이터셋(`genomics.senescence.info/drugs/dataset.zip`,
  2024-11-29 릴리스, drugage.csv)에서 8개 화합물 모두 확인. 단, DrugAge는 보고된 모든
  실험을 싣기 때문에 음성 결과도 포함된다(예: 아스피린은 초파리에서 수명 단축 기록도 있음).
- GNE-617은 Vina가 9개가 아닌 8개 포즈를 반환했다(수렴·필터링에 의한 것으로 보이며,
  최상위 점수에는 영향 없음).
- 대조군에서 얻은 교훈: CHS-828은 실제 저해 활성(nM 수준)이 매우 강하지만 도킹 점수는
  −8.42로 중위권이다. **도킹 점수는 결합력의 근사치일 뿐, 실제 저해 활성과 1:1로 대응하지
  않는다.** 순위는 참고용이다.

## 3. 반드시 명시할 한계 (과장 금지)

1. **이 스크리닝이 찾는 것은 결합자(binder)이지 활성화제(activator)가 아니다.**
   FK866 결합 포켓은 저해제 자리다. 여기에 잘 결합하는 화합물은 저해제일 가능성이
   높다. 노화 치료에서 원하는 방향은 NAMPT **활성화**(NAD+ 증가)인데, 저해제 포켓
   결합자는 그 반대 작용을 할 수 있다. 점수가 좋다고 치료제 후보가 되는 것이 아니다.
   활성화제와 저해제를 도킹 점수만으로 구분할 수는 없으며, 기능 실험(효소 활성 측정)이
   필수다.
2. **실험 검증이 없다.** 모든 결과는 in-silico 가설 단계다. 결합 실험·세포 실험 없이는
   어떤 화합물도 후보라고 부를 수 없다.
3. **도킹 점수는 근사치다.** 수용체 고정, 물 분자 제거, 컨포머 1개, 엔트로피·용매화
   미고려. CHS-828 사례가 보여주듯 점수와 실제 활성은 어긋날 수 있다.
4. **라파마이신 미완료.** 대형 거대고리(중원자 65개)라 이 VM에서 도킹이 끝나지 않았다.
   1차 시도 약 22분, 재개 후 약 32분(CPU 시간) 경과 후에도 미완료로 중단했다.
   프로토콜을 바꾸는 대신 라이브러리에서 제외한 것이다. 빠른 머신이나 분할 탐색이
   있으면 재시도 가능하다.
5. **기타:** 커큐민·레스베라트롤 등은 이미 NAMPT와 무관한 다양한 표적에 작용하는 것으로
   알려진 다표적 화합물이며, NAMPT 포켓 결합이 생물학적 의미를 갖는지는 미확인이다.

## 4. 3단계 제안: 후방 채널(N-PAM 자리) 스크리닝 — 활성화제 방향

문헌 확인 결과(2026-12-11), 활성화제 결합 부위에 대한 스크리닝은 **가능**하다.

- NAMPT 양성 알로스테릭 조절제(N-PAM)는 활성 부위와 다른 **후방 채널(rear channel)**,
  촉매 His247에서 약 20 Å 떨어진 곳에 결합한다. 공결정 구조가 있다:
  **PDB 8DSC**(NAM + NP-A1-R, Ratia et al., *Biochemistry* 2023, 62:923–933),
  **PDB 8TM7**(NAM + NP-A3, Gordon-Blake et al., *ACS Med. Chem. Lett.* 2024, 15:205–214).
  70개 이상의 N-PAM 합성 결과, 후방 채널 결합 친화도와 활성화 효능이 상관관계를 보여
  메커니즘이 확립됐다.
- SBI-797812(Gardell et al., *Nat. Commun.* 2019)은 FK866 자리와 겹치는 곳에 결합하면서도
  활성화제로 작용한다(피리딘 질소 위치가 저해제→활성화제를 가른다). 단, 공결정 구조는
  없어 결합 양상은 모델 기반이다. P7C3의 직접 활성화 주장은 논란이 있어(재조합 효소
  활성 증가를 재현하지 못했다는 보고) 기준 물질로 부적합하다.
- **3단계 계획안:** ① 8DSC에서 NP-A1-R 리도킹으로 후방 채널 프로토콜 검증(RMSD ≤ 2.0 Å),
  ② DrugAge 화합물 + N-PAM 유사체 라이브러리를 후방 채널에 스크리닝, ③ 상위 결합자를
  SBI-797812·NP-A1-R과 비교. 단, 여기서도 도킹은 결합자 선별일 뿐 활성화 여부는
  기능 실험으로만 확인 가능하다는 한계는 동일하다.
- **보완 과제:** 물-매개 수소결합을 살린 리도킹(핵심 물 분자 유지), 상위 화합물의
  다중 컨포머·재도킹, 라파마이신 재시도(빠른 환경 확보 시).

## 파일

- `nampt_pilot_summary.md` (본 문서)
- `ranking.json` — 12개 화합물 순위·점수·포즈별 점수
- `library.json` — 라이브러리 12개 화합물의 CID·SMILES·출처
- `redock_energies.json` — FK866 리도킹 포즈별 점수
- 원본: `~/workspace/longevity-screening/nampt/results/redock/`,
  `~/workspace/longevity-screening/nampt/results/screen/<화합물>/`,
  `~/workspace/longevity-screening/nampt/lib/`, `~/workspace/longevity-screening/nampt/data/`

## 참고 문헌·출처

- Khan, J.A., Tao, X., Tong, L. *Nat. Struct. Mol. Biol.* 2006, 13, 582–588 (DOI 10.1038/nsmb1105) — 2GVJ 구조 (FK866 결합, 이량체 계면 터널)
- Gardell et al., *Nat. Commun.* 2019, 10:3241 — SBI-797812 NAMPT 활성화제
- Ratia et al., *Biochemistry* 2023, 62:923–933 — N-PAM 후방 채널 메커니즘 (PDB 8DSC 등)
- Ratia et al., *J. Med. Chem.* 2023, 66:16704–16727 — N-PAM 합성·최적화
- Gordon-Blake et al., *ACS Med. Chem. Lett.* 2024, 15:205–214 — N-PAM NP-A3 (PDB 8TM7)
- HAGR DrugAge dataset, https://genomics.senescence.info/drugs/dataset.zip (2024-11-29 릴리스)
- PubChem PUG REST (CID·이성질 SMILES 확인), RCSB PDB (2GVJ; DGB = FK866)

## 데이터 정정 기록 (2026-12-11)

- 2GVJ 인용 오류 수정: "Kang et al., *J. Biol. Chem.* 2006"은 존재하지 않는 인용이었다. 올바른 인용은 Khan, J.A., Tao, X., Tong, L. *Nat. Struct. Mol. Biol.* 2006, 13, 582–588 (DOI 10.1038/nsmb1105)이다. 프리프린트 감사(2026-12-11)에서 발견돼 정정했다. 참고: Kim et al., *J. Mol. Biol.* 2006, 362, 66–77도 2GVJ 관련 논문이나, 제1저자는 Kim이고 Kang G.B.는 중간 저자이며 JBC가 아니다.
