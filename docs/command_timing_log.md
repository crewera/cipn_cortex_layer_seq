# Command Timing Log

모든 셸 명령의 시작/종료 시각(KST)과 소요 시간을 기록한다. `scripts/timed.ps1` 래퍼가 자동 누적한다.

- `(소급)` 행은 래퍼 도입(11:36) 이전 명령으로, 도구가 반환한 소요 시간만 기록했다.
- 파일 편집·조회 도구 호출은 셸 명령이 아니므로 제외했다.
- 이 로그 자체를 커밋·push 하는 마지막 git 명령은 로그에 담을 수 없어 기록에서 제외했다 (약 3~5초).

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
| 11:52:58 | 11:52:59 | 0.6s | OK | git add + 최초 커밋 (v0.1.0) | `git add -A; git -c user.name=crewera -c user.email=114543235+crewera@users.noreply.github.com commit -q -m "v0.1.0: paclitaxel Visium cortex layer analysis (GSE325554)"; git log --oneline; git count-objects -vH \| Select-String size-pack; git ls-files \| Measure-Object \| ForEach-Object Count` |
| 11:53:20 | 11:53:30 | 9.5s | OK | GitHub 저장소 생성(private) + push | `gh repo create cipn_cortex_layer_seq --private --source . --remote origin --push --description "Layer-resolved cortical expression changes after paclitaxel (Visium, GSE325554) - v0.1.0"` |
| 11:53:30 | 11:53:30 | 0.1s | exit 1 | 태그 v0.1.0 push | `git tag -a v0.1.0 -m "v0.1.0 initial release"; git push origin v0.1.0` |
| 11:53:41 | 11:53:43 | 2.2s | OK | 태그 v0.1.0 생성/push (신원 지정) | `git -c user.name=crewera -c user.email=114543235+crewera@users.noreply.github.com tag -a v0.1.0 -m "v0.1.0 initial release"; git push origin v0.1.0` |
| 11:53:43 | 11:53:44 | 1.5s | OK | GitHub Release v0.1.0 생성 | `gh release create v0.1.0 --title "v0.1.0" --notes-file CHANGELOG.md --verify-tag` |
| 12:04:44 | 12:04:45 | 0.8s | exit 1 | 요약 통계 계산 (Methods/Results용) | `python 06_summary_stats.py` |
| 12:05:18 | 12:05:24 | 6.4s | OK | pseudobulk gzip 손상 수정: 안전 저장으로 DE 재실행 | `python 04_layer_de.py` |
| 12:05:24 | 12:05:24 | 0.1s | exit 1 | gz 무결성 검증 | `python -c "from common import *; print({p.name: gzip_ok(p) for p in PROC.glob(\"*.gz\")})"` |
| 12:05:24 | 12:05:28 | 4.0s | exit 1 | 요약 통계 계산 (Methods/Results용) | `python 06_summary_stats.py` |
| 12:05:40 | 12:05:41 | 1.8s | OK | gz 무결성 검증 (data/ 전체) | `python check_integrity.py` |
| 12:05:41 | 12:05:49 | 7.7s | exit -1 | 요약 통계 계산 (Methods/Results용) 재실행 | `python 06_summary_stats.py 2>&1 \| Select-String -Pattern "contrast\|Ctrl1-Ctrl2\|PTX1-PTX2\|PTX-Ctrl\|expected_layer\|peak\|^\s*(L1\|L2/3\|L4\|L5\|L6)\s+(up\|down)\|layer +direction" -SimpleMatch:$false \| Select-Object -First 5` |
| 12:06:51 | 12:06:58 | 7.2s | OK | 요약 통계 최종 실행 (귀무 기대 SD 추가) | `python 06_summary_stats.py > ..\data\processed\summary\_run_output.txt 2>&1` |
| 12:07:59 | 12:08:01 | 2.4s | OK | Fig.6 해부학 오버레이 생성 (1차) | `python 07_anatomy_figure.py 2>&1 \| Select-String -NotMatch "UserWarning\|savefig\|Glyph"` |
| 12:08:48 | 12:08:50 | 2.4s | OK | Fig.6 해부학 오버레이 생성 (2차: 라벨/범례 수정) | `python 07_anatomy_figure.py 2>&1 \| Select-String -NotMatch "UserWarning\|savefig\|Glyph"` |
| 12:09:09 | 12:09:12 | 2.4s | OK | Fig.6 해부학 오버레이 생성 (3차: 최종 다듬기) | `python 07_anatomy_figure.py 2>&1 \| Select-String -NotMatch "UserWarning\|savefig\|Glyph"` |
| 12:14:34 | 12:14:36 | 1.9s | OK | gz 무결성 검사 (v0.2.0 릴리스 전) | `python scripts/check_integrity.py` |
| 12:15:12 | 12:15:12 | 0.3s | OK | v0.2.0 커밋 | `git add -A; git -c user.name=crewera -c user.email=crewera@users.noreply.github.com commit -q -m 'v0.2.0: paper-style README, anatomy overlay figure (Fig 6), summary tables, session log, fix corrupted pseudobulk gz'; git log --oneline \| Select-Object -First 3` |
| 12:15:33 | 12:15:40 | 7.4s | exit -1 | 커밋 작성자 통일 + push + 태그 v0.2.0 | `git -c user.name=crewera -c user.email=114543235+crewera@users.noreply.github.com commit -q --amend --reset-author --no-edit; git push -q origin main; git -c user.name=crewera -c user.email=114543235+crewera@users.noreply.github.com tag -a v0.2.0 -m 'v0.2.0: paper-style README, Fig 6 anatomy overlay, summary tables, session log, gz fix'; git push -q origin v0.2.0; git log --format='%h %an <%ae>' \| Select-Object -First 2` |
| 12:16:06 | 12:16:07 | 0.8s | OK | GitHub Release v0.2.0 | `gh release create v0.2.0 --repo crewera/cipn_cortex_layer_seq --title 'v0.2.0' --notes-file C:\Users\crewe\AppData\Local\Temp\rel_v020.md` |
| (소급) | (소급) | 21.5s | OK | PubMed E-utilities로 후보 문헌 16건 조회 (1차) | `python refs.py` |
| (소급) | (소급) | 2.6s | OK | GEO 레코드(기여자, 처치 기술)와 후보 PMID 8건 확인 — 일부는 다른 논문이 걸려 폐기 | `python refs2.py` |
| (소급) | (소급) | 13.2s | OK | Wefel/Demaria/Gibson/Colvin/Pelkey/Chang/Spiegel 등 재조회 | `python refs3.py` |
| (소급) | (소급) | 2.4s | OK | Crossref로 Benjamini-Hochberg, Matplotlib, statsmodels DOI 확인 | `python -` |
| (소급) | (소급) | 1.9s | OK | 밴쿠버 참고문헌 25편 생성 (1차) | `python make_vancouver_refs.py` |
| (소급) | (소급) | 1.5s | OK | 생성기 수정(제목 물음표, Suppl 중복) 후 재확인 | `python make_vancouver_refs.py` |
| (소급) | (소급) | 2.2s | OK | 〃 (Suppl 수정 확인) | `python make_vancouver_refs.py` |
| (소급) | (소급) | 0.6s | OK | 원고 인용 번호 첫 등장 순서 검사 — 16이 15보다 앞, 23이 24·25보다 뒤로 어긋남 | `python -` |
| (소급) | (소급) | 0.6s | OK | 문장 순서 수정 후 재검사 — 1–25 순서 일치 | `python -` |
| 12:31:59 | 12:32:03 | 4.7s | OK | v0.3.0 커밋 + push + 태그 | `git add -A; git -c user.name=crewera -c user.email=114543235+crewera@users.noreply.github.com commit -q -m 'v0.3.0: English manuscript (Methods/Results/Discussion, Vancouver references), slimmer README, fix data attribution'; git push -q origin main; git -c user.name=crewera -c user.email=114543235+crewera@users.noreply.github.com tag -a v0.3.0 -m 'v0.3.0: English manuscript with Vancouver references'; git push -q origin v0.3.0; git log --format='%h %an' \| Select-Object -First 2` |
| 12:32:09 | 12:32:10 | 0.8s | OK | GitHub Release v0.3.0 | `gh release create v0.3.0 --repo crewera/cipn_cortex_layer_seq --title 'v0.3.0' --notes-file C:\Users\crewe\AppData\Local\Temp\rel_v030.md` |
