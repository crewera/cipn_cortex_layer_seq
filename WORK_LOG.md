# Project Work Log

## 1. Project Context
- **목표**: 공개 Visium 데이터(GSE325554)로 paclitaxel 처치 마우스 신피질의 layer(L1, L2/3, L4, L5, L6)별 발현 차이를 도식화하고 GitHub(`cipn_cortex_layer_seq`)에 공개
- **주요 환경**: Windows, Python 3.11 (numpy/pandas/scipy/sklearn/statsmodels/matplotlib), PowerShell, `gh` CLI
- **핵심 진입 파일**: `README.md`, `scripts/02_assign_layers.py`, `scripts/04_layer_de.py`, `scripts/05_figures.py`
- **현재 버전**: v0.1.0

## 2. Active Working Files
- `scripts/01_download_geo.py` → `data/raw/GSE325554/` (gitignore)
- `scripts/02_assign_layers.py` → `data/processed/spot_layers.csv`
- `scripts/03_qc_layers.py` → `figures/qc_*.png`
- `scripts/04_layer_de.py` → `data/processed/layer_de_*.csv*`, `pseudobulk_*`
- `scripts/05_figures.py` → `figures/fig1–fig5*.png`
- `scripts/timed.ps1` → `docs/command_timing_log.md` (명령 시작/종료/소요 시간 자동 기록)
- `docs/chat_log.md` (세션 대화 기록)
- `Archive/exploration/` (탐색 단계 스크립트)

## 3. Change History
### [2026-12-03] v0.1.0 — 최초 분석 및 공개
- **작업 내용**:
  - 공개 데이터 탐색: rodent 피질 layer 해상도 + 항암제 처치 데이터는 GSE325554(paclitaxel chemobrain, Visium)가 유일하게 적합. CIPN 통증 표현형 코호트는 아님(README에 명시)
  - GEO 다운로드: 1차(동기화 폴더 직접 저장)에서 gzip 6개 손상 → 임시폴더 저장 + 검증 후 이동 방식으로 재작성(2차 187초, 171.4 MB)
  - layer 주석: 전역 클러스터링·수동 ROI 시도 후 폐기 → Slc17a7/Hpca 마스크 + 외부경계(flood-fill) pia + 국소 두께 보정 정규화 깊이. 마커 프로파일 QC로 L4 경계 보정
  - 층별 pseudobulk DE(moderated t, 4쌍 방향 일치). Visium 중복 유전자 심볼 40개 합산
  - 혈액/맥락얼기/미토콘드리아/Gm·Rik/고삐핵 마커를 `tech_flag` 처리
  - Fig. 1–5 + QC 그림 생성 (Pretendard / 범례 Times New Roman)
  - 사용자 요청에 따라 모든 명령의 시작·종료·소요 시간을 `docs/command_timing_log.md` 에 기록
- **수정/생성 파일**: 위 Active Working Files 전체, `README.md`, `VERSION`, `CHANGELOG.md`, `requirements.txt`, `.gitignore`
- **산출물 상태**: `fig4_cortical_column_schematic.png` 등 Fig. 1–5 완료, README v0.1.0, GitHub 업로드 진행
- **주요 결과(탐색적)**: PTX군에서 IEG(Npas4, Fos 등)·시냅스 유전자(Ddn, Nptxr, Camk2d 등) 층 전반 감소, OXPHOS 유전자 소폭 증가. FDR<0.1 통과 유전자는 오염 신호 위주
- **Next Step**:
  - Allen Brain 참조 기반 layer 정량 비교 또는 수동 조직학 주석으로 층 정의 검증
  - Visium 스팟 deconvolution(Allen/Tasic snRNA 참조)으로 세포 구성 보정
  - 같은 연구의 scRNA-seq(GSE325488)와 결합해 세포유형 수준 해석
  - 말초신경병증 표현형이 확인된 CIPN 모델의 피질 데이터가 공개되면 교체/추가
