# Changelog

버전 표기는 [Semantic Versioning](https://semver.org/lang/ko/) 을 따릅니다. (0.x = 탐색 단계)

## [0.3.0] - 2026-12-03

영문 논문 원고 분리, README 간소화, 데이터 출처 표기 정정.

### Added
- `docs/Manuscript_R01.md` — 영문 원고(Methods, Results, Discussion). 본문 인용은 [1] 형식의 번호이며 첫 등장 순서를 따르고, 참고문헌 25편은 밴쿠버 형식. 문헌은 PubMed(E-utilities)와 Crossref로 직접 확인
- `scripts/make_vancouver_refs.py` — PMID 목록에서 밴쿠버 형식 참고문헌을 생성

### Changed
- README에서 Methods/Results/Discussion을 제거하고 요약, 한계, 재현 방법 중심으로 간소화 (v0.2.0 README는 `Archive/README_v0.2.0.md`)

### Fixed
- 데이터 출처 표기 정정: 연결된 논문(*Aging Cell* 2023;22(7):e13832)의 제1저자는 **Ahire C**이며, GEO GSE325554의 제출 기여자(Csiszar A, Ungvari Z, Patai R, Gautam T, Kiss T)와 구분해 표기. 이전 README는 둘을 혼동해 "Ungvari, Csiszar 외"를 논문 저자로 적었음

## [0.2.0] - 2026-12-03

논문 형식(Methods/Results) README, 해부학 오버레이 그림, 세션 로그 추가.

### Added
- README를 논문 형식으로 재작성 (Abstract, Methods 1.1–1.8, Results 2.1–2.6, Discussion/한계, 재현 방법). 이전 README는 `Archive/README_v0.1.0.md`
- `scripts/06_summary_stats.py` 와 `data/processed/summary/T1–T9*.csv` — 본문 표의 원 수치 (시료 QC, 층별 스팟·UMI, DE 요약, 패널 요약, 층 간 상관, 잡음 기준선 등)
- `scripts/07_anatomy_figure.py` 와 `figures/fig6_anatomy_layer_overlay.png` — 실제 PTX2 조직 이미지 위에 layer를 입히고 층별 패널 변화 칩을 붙인 도식
- `scripts/check_integrity.py` — `data/` 아래 gz 파일 무결성 검사
- `docs/session_log.md` — 세션의 요청·응답·명령을 시각과 함께 기록한 로그

### Fixed
- **v0.1.0 에 포함된 `data/processed/pseudobulk_counts.csv.gz` 가 손상(gzip 해제 불가)되어 있던 문제.** 동기화 폴더에 압축 파일을 직접 쓰다 깨진 것이며, 임시 폴더에 쓰고 검증한 뒤 옮기는 `safe_to_csv_gz()` 로 재생성했다. DE 수치는 이전과 동일하다. v0.1.0 태그에는 손상된 파일이 그대로 남아 있으므로 v0.2.0 이상을 사용할 것
- `04_layer_de.py` 의 gz 출력 2개에 `safe_to_csv_gz` 적용

### Known limitations
- 0.1.0 과 동일 (chemobrain 모델, n = 2, 규칙 기반 layer 주석). 층 경계 민감도 분석과 deconvolution은 미수행

## [0.1.0] - 2026-12-03

최초 공개.

### Added
- GSE325554 (paclitaxel chemobrain, Visium) Ctrl 2 / PTX 2 절편 다운로드 스크립트 (무결성 검증 포함)
- 정규화 깊이 기반 신피질 layer(L1, L2/3, L4, L5, L6) 주석 및 마커 기반 QC
- 층별 pseudobulk 차등발현 분석 (moderated t, 4쌍 방향 일치 기준, 기술적 오염 유전자 플래그)
- Fig. 1–5 (layer 주석, volcano, 패널 heatmap, 피질 column 모식도, 공간 발현 지도)
- README, 작업 로그(WORK_LOG.md), 명령 시간 로그, 세션 대화 기록

### Known limitations
- paclitaxel chemobrain 모델이며 CIPN 통증 표현형 코호트가 아님
- 군당 n = 2, FDR 통과 유전자 극소수 (오염 신호 포함)
- layer 경계는 깊이 기반 추정이며 조직학적 주석과 비교하지 않음
