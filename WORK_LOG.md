# Project Work Log

## 1. Project Context
- **목표**: 공개 Visium 데이터(GSE325554)로 paclitaxel 처치 마우스 신피질의 layer(L1, L2/3, L4, L5, L6)별 발현 차이를 도식화하고 GitHub(`cipn_cortex_layer_seq`)에 공개
- **주요 환경**: Windows, Python 3.11 (numpy/pandas/scipy/sklearn/statsmodels/matplotlib), PowerShell, `gh` CLI
- **핵심 진입 파일**: `README.md`, `scripts/02_assign_layers.py`, `scripts/04_layer_de.py`, `scripts/05_figures.py`
- **현재 버전**: v0.3.0

## 2. Active Working Files
- `scripts/01_download_geo.py` → `data/raw/GSE325554/` (gitignore)
- `scripts/02_assign_layers.py` → `data/processed/spot_layers.csv`
- `scripts/03_qc_layers.py` → `figures/qc_*.png`
- `scripts/04_layer_de.py` → `data/processed/layer_de_*.csv*`, `pseudobulk_*`
- `scripts/05_figures.py` → `figures/fig1–fig5*.png`
- `scripts/timed.ps1` → `docs/command_timing_log.md` (명령 시작/종료/소요 시간 자동 기록)
- `scripts/06_summary_stats.py` → `data/processed/summary/T1–T9*.csv` (README 본문 표)
- `scripts/07_anatomy_figure.py` → `figures/fig6_anatomy_layer_overlay.png`
- `scripts/check_integrity.py` (gz 무결성 검사)
- `scripts/make_vancouver_refs.py` → 원고 참고문헌(밴쿠버) 생성, `docs/Manuscript_R01.md` (영문 원고)
- `docs/session_log.md` (요청·응답·명령 시각 로그, 턴마다 갱신), `docs/chat_log.md` (대화 요약)
- `Archive/exploration/` (탐색 단계 스크립트)

## 3. Change History
### [2026-12-03] v0.3.0 — 영문 논문 원고 분리 + 참고문헌
- **작업 내용**:
  - 사용자 요청: 논문 파트(Method, Result, Discussion)를 별도 md로, 본문 [1] 형식 인용 + 밴쿠버 참고문헌, README에는 논문 파트 불필요 → 이어서 원고는 **영어**로 작성하도록 요청
  - 문헌을 기억에 의존하지 않고 PubMed E-utilities / Crossref로 직접 조회·검증(25편). 인용 번호가 본문 첫 등장 순서와 일치하는지 스크립트로 검사(1–25 순서 일치)
  - `docs/Manuscript_R01.md` 영문 원고 작성(표 8개, 그림 6개 포함). README는 요약 중심으로 간소화(이전판 `Archive/README_v0.2.0.md`)
  - **출처 오류 정정**: 연결 논문 제1저자는 Ahire C. 이전 README의 "Ungvari, Csiszar 외"는 GEO 제출 기여자였음
  - 원고에서 PubMed 조회 결과와 달라 보였던 항목 확인: Demaria 2014 / SciPy 1.0 / Pelkey 2015의 올바른 PMID 재조회(첫 검색은 정오표나 다른 논문이 걸림)
- **수정/생성 파일**: `docs/Manuscript_R01.md`, `README.md`, `scripts/make_vancouver_refs.py`, `.gitignore`, `VERSION`, `CHANGELOG.md`
- **산출물 상태**: 원고 R01 완료(영문), README v0.3.0, GitHub 업로드 진행
- **Next Step**: 원고 개정 시 `Manuscript_R02.md`로 저장하고 R01은 `Archive/`로 이동. 층 경계 민감도 분석, deconvolution 추가 시 Results/Limitations 갱신

### [2026-12-03] v0.2.0 — 논문 형식 README, 해부학 오버레이 그림, 세션 로그
- **작업 내용**:
  - README를 Methods/Results 논문 형식으로 재작성(이전 버전은 `Archive/README_v0.1.0.md`). 모든 수치는 `data/processed/summary/` 표와 `layer_de_all.csv.gz`에서 직접 확인
  - Fig. 6: 실제 PTX2 H&E 위에 layer를 입히고 층별 패널 변화 칩을 붙임
  - **버그 수정**: v0.1.0의 `pseudobulk_counts.csv.gz`가 손상(동기화 폴더에 직접 쓰다 깨짐) → `safe_to_csv_gz()`로 재생성, `check_integrity.py` 26개 파일 전부 통과. v0.1.0 태그에는 손상본이 남음
  - `docs/session_log.md` 신설(요청·응답·명령 시각을 있는 그대로 기록, 이후 매 턴 갱신)
- **핵심 결과(탐색적)**: 층 전체 변화 폭은 처치 없음 기대 SD의 1.04–1.21배. 명목 p<0.01 유전자 수는 L5·L6에서 우연 기대의 약 1.8–2.0배, L1은 기대 이하. IEG·시냅스 패널 감소, OXPHOS·수초 증가는 5개 층 공통 방향. *Cdkn2a*, *Tnf*, *Il1b*, *Il6*, *Ccl2*, *Lcn2*, *Gdf15* 는 발현 저조로 검정 불가
- **수정/생성 파일**: `README.md`, `VERSION`, `CHANGELOG.md`, `scripts/{04_layer_de,common,06_summary_stats,07_anatomy_figure,check_integrity}.py`, `figures/fig6_*`, `data/processed/summary/`, `docs/session_log.md`
- **산출물 상태**: README v0.2.0, Fig. 1–6 완료, GitHub(private) 업로드·태그 v0.2.0 진행
- **Next Step**: 층 경계 ±0.05 민감도 분석, deconvolution(GSE325488 scRNA-seq 참조), 조직학적 수동 주석과 비교, 공개 범위(public) 전환은 사용자 확인 후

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
