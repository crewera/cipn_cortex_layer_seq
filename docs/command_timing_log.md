# Command Timing Log

모든 셸 명령의 시작/종료 시각(KST)과 소요 시간을 기록한다. `scripts/timed.ps1` 래퍼가 자동 누적한다.

| 시작 | 종료 | 소요 | 상태 | 작업 | 명령 |
|---|---|---|---|---|---|
| (소급) | (소급) | 1.1s | OK | gh/git/python 환경 확인 | `gh auth status; git --version; python --version` |
| (소급) | (소급) | 14.0s | OK | 파이썬 패키지 점검 + 폴더 생성 | `python -c "import ..."` |
| (소급) | (소급) | 1.5s | OK | GEO 시리즈 메타데이터 조회 | `python -c urllib GSE325554` |
| (소급) | (소급) | 5.9s | OK | GEO 샘플 8개 메타데이터 조회 | `python -c urllib GSM9608398..405` |
| (소급) | (소급) | 326.2s | OK(파일 일부 손상) | 1차 GEO 다운로드 (동기화 폴더에 직접 저장) | `python 01_download_geo.py` |
| (소급) | (소급) | 1.6s | FAIL | 탐색 스크립트 (matrix gzip 손상으로 실패) | `python _explore.py` |
| (소급) | (소급) | 1.4s | OK | gzip 무결성 검사 (6개 손상 확인) | `python -c gzip verify` |
| 11:35:41 | 11:38:48 | 187.3s | OK(171.4 MB, 전 파일 gzip 검증 통과) | 2차 GEO 다운로드 (임시폴더 검증 후 이동) | `python 01_download_geo.py` |
| 11:38:57 | 11:39:01 | 4.8s | OK | 조직 이미지/스팟 탐색 | `python _explore.py` |
| 11:39:18 | 11:39:29 | 11.4s | OK | layer 마커 공간분포 탐색 | `python _explore2.py` |
| 11:40:13 | 11:40:24 | 11.0s | OK | 스팟 클러스터링 탐색(KMeans k=12) | `python _explore3.py` |
| 11:41:01 | 11:41:05 | 4.8s | OK | ROI 지정용 격자 이미지 생성 | `python _explore4.py` |
| 11:41:35 | 11:41:40 | 5.3s | OK | 피질 마스크/정규화 깊이 시험 | `python _explore5.py` |
| 11:42:36 | 11:42:40 | 4.0s | OK | layer 할당 (깊이 기반) | `python 02_assign_layers.py` |
| 11:42:40 | 11:42:49 | 8.7s | OK | layer QC 그림 | `python 03_qc_layers.py` |
| 11:43:14 | 11:43:17 | 3.9s | OK | layer 할당 v2 (국소 두께 보정) | `python 02_assign_layers.py` |
| 11:43:17 | 11:43:27 | 9.0s | OK | layer QC 그림 v2 | `python 03_qc_layers.py` |
| 11:43:46 | 11:43:54 | 7.9s | OK | layer QC 그림 v3 (x축 수정) | `python 03_qc_layers.py` |
| 11:44:46 | 11:44:50 | 4.0s | OK | layer 할당 v3 (경계 보정) | `python 02_assign_layers.py` |
| 11:44:50 | 11:44:59 | 9.2s | OK | layer QC v4 | `python 03_qc_layers.py` |
| 11:44:59 | 11:45:05 | 6.0s | OK | 층별 pseudobulk DE | `python 04_layer_de.py` |
| 11:46:19 | 11:46:24 | 5.6s | OK | 층별 DE 재실행 (오염 플래그 추가) | `python 04_layer_de.py` |
| 11:46:24 | 11:46:30 | 6.0s | exit 1 | 그림 Fig1-5 생성 | `python 05_figures.py` |
| 11:46:40 | 11:46:47 | 6.4s | OK | 층별 DE 재실행 (중복 심볼 합산) | `python 04_layer_de.py` |
| 11:46:47 | 11:47:07 | 20.4s | OK | 그림 Fig1-5 생성 | `python 05_figures.py` |
| 11:47:17 | 11:47:37 | 20.2s | OK | 그림 Fig1-5 재생성 (폰트 폴백) | `python 05_figures.py 2>&1 \| Select-String -NotMatch "UserWarning\|savefig"` |
| 11:48:40 | 11:49:00 | 20.4s | OK | 그림 레이아웃 수정 후 재생성 | `python 05_figures.py 2>&1 \| Select-String -NotMatch "UserWarning\|savefig"` |
| 11:49:17 | 11:49:38 | 20.8s | OK | 그림 재생성 (Fig3 레이아웃) | `python 05_figures.py 2>&1 \| Select-String -NotMatch "UserWarning\|savefig"` |
| 11:50:33 | 11:50:40 | 6.6s | OK | 층별 DE 재실행 (고삐핵 마커 플래그) | `python 04_layer_de.py` |
| 11:50:40 | 11:51:01 | 21.0s | OK | 그림 최종 재생성 | `python 05_figures.py 2>&1 \| Select-String -NotMatch "UserWarning\|savefig"` |
