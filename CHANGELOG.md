# Changelog

버전 표기는 [Semantic Versioning](https://semver.org/lang/ko/) 을 따릅니다. (0.x = 탐색 단계)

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
