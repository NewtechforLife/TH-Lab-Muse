# 1단계 결과: 분자 도킹 파이프라인 구축·검증

날짜: 2026-12-11 · 작업 디렉터리: ~/workspace/longevity-screening/

## 결론: 파이프라인 검증 통과 (PASS)

리도킹 최상위 포즈의 결정 구조 대비 대칭-보정 RMSD **0.505 Å** (기준 ≤ 2.0 Å).

## 환경

- Python 3.12.3, venv(~/workspace/longevity-screening/venv/)
- RDKit 2026.09.3, Meeko 0.8.0, AutoDock Vina 1.2.7 (pip `vina` 패키지, Python API), scipy 1.18.1, spyrmsd 0.9.0, numpy 2.5.5, gemmi
- CPU 4코어(공유 1.5코어 수준), 메모리 7.8GB. 도킹 1회(exhaustiveness 8, 9포즈) 실측 **8분 28초** — 이 VM은 느리므로 2단계 스크리닝은 소규모·배치 단위로 해야 함.

## 검증용 재현 실험

- 예시: **PDB 1HVR** — HIV-1 프로테아제 + 사이클릭 우레아 저해제 XK263 (Lam et al., Science 1994). PDB 파일의 TITLE/HETNAM/FORMUL 레코드와 PubChem CID 446153으로 확인 (C41H38N2O3).
- 준비: 수용체 = ATOM 레코드만(물·CSO 제거) → Meeko `mk_prepare_receptor.py`; 리간드 = XK2 추출 → RDKit으로 SDF 변환(결합 차수는 PubChem 이성질 SMILES에서 템플릿 매칭으로 교정 — PDB 좌표만으로는 방향족 결합을 오인해 C41H72N2O3이 됨) → Meeko `mk_prepare_ligand.py`.
- 탐색 박스: 결정 리간드 중심 (-9.192, 15.906, 27.946), 20×20×20 Å. Vina exhaustiveness 8, 9포즈.
- 최상위 포즈 결합 점수: **-10.84 kcal/mol**.

## RMSD 결과 (결정 구조 대비, 중원자 46개)

| 포즈 | 결합 점수 (kcal/mol) | 일반 RMSD | 대칭-보정 RMSD |
|-----|----------------------|-----------|----------------|
| 1 (최상위) | -10.84 | 0.875 Å | **0.505 Å** |
| 2 | -10.66 | 10.064 Å | 0.470 Å |
| 3 | -10.06 | 7.270 Å | 7.191 Å |
| 4 | -9.38 | 9.422 Å | 4.111 Å |
| 5 | -9.36 | 4.359 Å | 4.260 Å |
| 6 | -9.19 | 8.888 Å | 5.476 Å |
| 7 | -8.96 | 3.921 Å | 3.885 Å |
| 8 | -8.85 | 9.606 Å | 3.763 Å |
| 9 | -8.50 | 9.667 Å | 4.576 Å |

- 포즈 2의 일반 RMSD가 큰 것은 대칭적인 페닐/나프틸 고리가 바뀐 같은 결합 모드라서이며, 대칭-보정 RMSD(0.470 Å)가 이를 바로잡음. 대칭 보정이 동작한다는 증거이기도 함.
- RMSD 계산 주의점: Meeko가 7원 고리 결합 하나를 끊고 더미 원자 2개(G0/CG0 타입)를 추가하므로, PDBQT 원자 순서가 결정 구조와 다르고 더미 원자가 섞임. 입력 PDBQT 좌표가 결정 좌표와 일치함을 이용해 순열을 복원하고 더미를 제거한 뒤 계산함 (`scripts/rmsd_poses.py`).

## 2단계 첫 타깃 후보 (검증 완료한 PDB 구조)

1. **NAMPT (PDB 2GVJ, 저해제 FK866)** — NAD+ 살비지 경로의 속도결정 효소. 구조에 약물형 저해제 FK866(DGB, 사슬당 29 중원자)이 결합돼 있어 1단계와 같은 방식으로 리도킹 검증 후 스크리닝으로 바로 이어갈 수 있음. 2단계 첫 타깃으로 가장 적합.
2. **mTOR 키나아제 도메인 (PDB 4JSV)** — 장수 연구의 대표 타깃(라파마이신 경로). 다만 결합된 리간드가 약물형 저해제가 아니라 보조인자 ADP(27 중원자)라서, 리도킹 검증용으로는 약물형 저해제가 결합된 mTOR 구조를 2단계에서 따로 찾거나 ADP가 정의한 ATP 포켓을 그대로 쓰는 방안을 정해야 함.

## 파일

- `scripts/split_1hvr.py`, `scripts/pdb_to_sdf.py`, `scripts/dock_1hvr.py`, `scripts/rmsd_poses.py`
- `data/`: 1HVR.pdb, receptor.pdb/.pdbqt/.json, ligand.pdb/.sdf/.pdbqt, box_center.txt
- `results/`: poses.pdbqt, pose_1..9.pdb, energies.json, validation_summary.md (본 파일)
