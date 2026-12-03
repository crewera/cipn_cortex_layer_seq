# cipn_cortex_layer_seq

**Paclitaxel 처치 마우스 신피질의 layer별 발현 차이 — 공개 Visium 공간 전사체 재분석**

**Version: v0.3.0** (2026-12-03) · [CHANGELOG](CHANGELOG.md) · **[논문 원고 (영문)](docs/Manuscript_R01.md)** · [세션 로그](docs/session_log.md) · [명령 시간 로그](docs/command_timing_log.md)

공개 10x Visium 데이터(GEO [GSE325554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554))로 신피질 layer(L1, L2/3, L4, L5, L6)별 paclitaxel 처치 대 대조군의 발현 차이를 분석하고 도식화했습니다. **Methods, Results, Discussion과 참고문헌(밴쿠버 형식)은 영문 원고 [`docs/Manuscript_R01.md`](docs/Manuscript_R01.md)에 있습니다.**

> ⚠️ **먼저 읽어 주세요**
> 1. **CIPN 코호트가 아닙니다.** 이 데이터는 paclitaxel "chemobrain"(인지저하) 모델이며 말초신경병증·통증 표현형은 확인되지 않았습니다. 결과는 "CIPN의 피질 변화"가 아니라 "paclitaxel 노출 6개월 후 피질의 layer별 발현 차이"입니다.
> 2. **군당 절편 n = 2**입니다. 모든 통계는 탐색용이며 개별 유전자 FDR 통과 신호는 모두 비피질 오염(혈액, 맥락얼기, 고삐핵) 또는 예측 유전자였습니다.
> 3. 같은 4개 절편에서 나온 결과이므로 층 간 방향 일치는 독립 반복이 아닙니다.
> 4. layer는 정규화 깊이로 추정한 규칙 기반 주석이며 조직학적 주석과 비교하지 않았습니다.
> 5. 원 연구가 주목한 *Cdkn2a*와 *Tnf, Il1b, Il6, Ccl2, Lcn2, Gdf15* 는 발현이 낮아(평균 CPM < 2) 검정되지 않았습니다.

![Fig. 6 해부학 그림 위의 layer 표현](figures/fig6_anatomy_layer_overlay.png)

**Fig. 6.** 실제 PTX2 절편(H&E) 위에 추정 layer를 입힌 도식(좌)과 피질 column 모식도(우). 칩은 각 층의 PTX 대 Ctrl 패널 중앙값 log2FC(IEG, 시냅스, OXPHOS, 수초)입니다.

| Figure | 내용 |
|---|---|
| [Fig. 1](figures/fig1_layer_annotation.png) | 4개 절편의 layer 주석 지도 + 층 마커 heatmap |
| [Fig. 2](figures/fig2_volcano_by_layer.png) | 층별 PTX vs Ctrl volcano plot |
| [Fig. 3](figures/fig3_panel_heatmap.png) | 기능 패널별 층별 log2FC |
| [Fig. 4](figures/fig4_cortical_column_schematic.png) | 층별 상위 변화 유전자 column 모식도 |
| [Fig. 5](figures/fig5_spatial_selected_genes.png) | *Npas4, Fos, Nptxr, Mag* 공간 발현 지도 |
| [Fig. 6](figures/fig6_anatomy_layer_overlay.png) | 해부학 그림(실제 조직 이미지) 위 layer 표현 |
| [QC](figures/qc_marker_depth_profiles.png) | 정규화 깊이에 따른 층 마커 발현 프로파일 |

## 결과 한 줄 요약 (탐색적)

- 개별 유전자 FDR<0.1 통과 신호는 층 합계 6개이며 전부 비피질 오염 또는 예측 유전자입니다.
- 처치 대 대조 log2FC의 폭은 처치가 없을 때 기대되는 절편 간 변동의 1.04–1.21배에 그쳤습니다.
- 명목 p<0.01 유전자 수는 L5·L6에서 우연 기대의 약 1.8–2.0배였고 L1에서는 기대 이하였습니다.
- 패널 수준에서 IEG(특히 *Npas4*)와 시냅스 유전자(*Ddn, Nptxr, Camk2d*)는 감소, OXPHOS와 수초 유전자는 증가했고, 다섯 층 모두 같은 방향이었습니다.

세부 수치, 표, 해석과 한계는 [원고](docs/Manuscript_R01.md)를 참고하세요.

## Data

| 항목 | 내용 |
|---|---|
| 출처 | NCBI GEO [GSE325554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554) (제출 기여자: Csiszar A, Ungvari Z, Patai R, Gautam T, Kiss T) |
| 연결된 논문 | Ahire C, Nyul-Toth A, DelFavero J, et al. *Aging Cell* 2023;22(7):e13832 (PMID 37243381, doi:10.1111/acel.13832) |
| 플랫폼 | 10x Genomics Visium, fresh frozen 뇌 관상절, *Mus musculus*, p16-3MR |
| 처치 | paclitaxel 5 mg/kg/day, 5일 × 2 cycle, 처치 6개월 후 채취 (GEO 기록) |
| 사용 샘플 | Ctrl1 (GSM9608398), Ctrl2 (GSM9608399), PTX1 (GSM9608400), PTX2 (GSM9608401) |
| 제외 샘플 | PTX+GCV, PTX+ABT263 (senolytic 처치군) |

원시 데이터(약 171 MB)는 저장소에 포함하지 않았습니다. `scripts/01_download_geo.py`로 받을 수 있습니다(무결성 검증 포함).

## 재현 방법

```powershell
pip install -r requirements.txt
python scripts/01_download_geo.py       # GEO 원시 파일 (약 171 MB, 3분 내외, 무결성 검증 포함)
python scripts/02_assign_layers.py      # layer 주석 -> data/processed/spot_layers.csv
python scripts/03_qc_layers.py          # 마커 깊이 프로파일 QC
python scripts/04_layer_de.py           # pseudobulk DE
python scripts/05_figures.py            # Fig. 1-5
python scripts/06_summary_stats.py      # 원고 표(T1-T9) -> data/processed/summary/
python scripts/07_anatomy_figure.py     # Fig. 6
python scripts/check_integrity.py       # data/ 아래 모든 gz 파일 검증
python scripts/make_vancouver_refs.py   # 원고 참고문헌 목록 생성(PubMed 조회)
```

`scripts/timed.ps1`로 감싸서 실행하면 소요 시간이 `docs/command_timing_log.md`에 누적됩니다.

```powershell
.\scripts\timed.ps1 -Label "layer 할당" -Command "python scripts/02_assign_layers.py"
```

테스트 환경: Windows 11, Python 3.11, numpy 2.4 / pandas 2.3 / scipy 1.17 / scikit-learn 1.9 / matplotlib 3.10.

## 저장소 구조

```
cipn_cortex_layer_seq/
├─ README.md · VERSION · CHANGELOG.md · WORK_LOG.md
├─ scripts/        01~07 분석, make_vancouver_refs.py, check_integrity.py, common.py, timed.ps1
├─ data/
│  ├─ raw/         (gitignore) GEO 원시 데이터, 읽기 전용
│  └─ processed/   spot_layers, pseudobulk, DE 결과, summary/ (원고 표 T1–T9)
├─ figures/        Fig. 1–6, QC
├─ docs/           Manuscript_R01.md (영문 원고), session_log.md, chat_log.md, command_timing_log.md
└─ Archive/        이전 README 버전, 탐색 단계 스크립트
```

| 파일 | 내용 |
|---|---|
| `docs/Manuscript_R01.md` | 영문 원고(Methods, Results, Discussion, 참고문헌 25편, 밴쿠버 형식) |
| `data/processed/spot_layers.csv` | 스팟별 layer, 정규화 깊이, 피질 여부 |
| `data/processed/pseudobulk_counts.csv.gz` | 절편 × layer pseudobulk 원시 카운트 (열 이름 `절편\|layer`) |
| `data/processed/layer_de_all.csv.gz` | 5개 층 전체 DE 결과 (log2FC, t_mod, p, fdr, concordant4, tech_flag) |
| `data/processed/layer_de_{L1,L23,L4,L5,L6}.csv` | 층별 DE 결과 |
| `data/processed/summary/T1–T9*.csv` | 원고 표의 원 수치 |
| `docs/session_log.md` | 요청, 응답, 명령을 시각과 함께 기록한 로그 |

## 인용과 라이선스

- 원 데이터는 GEO GSE325554이며 이용은 NCBI GEO 정책을 따릅니다. 연결된 논문과 방법론 문헌의 전체 목록은 [원고의 References](docs/Manuscript_R01.md#references)를 참고하세요.
- 이 저장소의 코드와 분석 결과물은 연구·교육 목적의 탐색적 자료이며 임상적 결론의 근거로 사용할 수 없습니다.
