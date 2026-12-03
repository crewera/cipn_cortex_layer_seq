# cipn_cortex_layer_seq

**Version: v0.1.0** (2026-12-03) · [CHANGELOG](CHANGELOG.md)

공개 공간 전사체(10x Visium) 데이터로, **paclitaxel 처치 마우스의 신피질 layer(L1, L2/3, L4, L5, L6)별 발현 차이**를 정리하고 도식화한 저장소입니다.

> ⚠️ **먼저 읽어 주세요 — 데이터의 한계**
> 1. 현재 공개된 rodent 피질 layer 해상도 데이터 중 항암제 처치 군을 포함한 것은 **GSE325554 (paclitaxel "chemobrain" 모델, 처치 6개월 후)** 였습니다. 이 모델은 인지 저하 연구용이며, **말초신경병증(CIPN) 통증 표현형이 확인된 코호트는 아닙니다.** 따라서 이 저장소의 결과는 "CIPN 환경의 피질 변화"가 아니라 "paclitaxel 노출 후 피질의 layer별 발현 차이"로 해석해야 합니다.
> 2. 군당 절편 **n = 2** (Ctrl 2, PTX 2)입니다. 모든 통계는 **탐색적**이며, 다중검정 보정(FDR < 0.1)을 통과한 유전자는 층당 0–3개뿐이고 그마저 오염 신호가 섞여 있습니다.
> 3. Visium 스팟(직경 55 µm, 간격 100 µm)은 단일 세포가 아니라 혼합 신호이고, layer는 **정규화 깊이로 추정한 주석**입니다(아래 Methods).

## 한눈에 보기

![Fig. 4 모식도](figures/fig4_cortical_column_schematic.png)

| Figure | 내용 |
|---|---|
| [Fig. 1](figures/fig1_layer_annotation.png) | 4개 절편의 layer 주석 지도 + 층 마커 유전자 검증 heatmap |
| [Fig. 2](figures/fig2_volcano_by_layer.png) | 층별 PTX vs Ctrl volcano plot |
| [Fig. 3](figures/fig3_panel_heatmap.png) | 신경 활성/시냅스/GABA/이온채널/신경아교·염증/수초/노화 패널의 층별 log2FC |
| [Fig. 4](figures/fig4_cortical_column_schematic.png) | **피질 column 모식도** — 층별 상위 변화 유전자 (메인 도식) |
| [Fig. 5](figures/fig5_spatial_selected_genes.png) | *Npas4, Fos, Nptxr, Mag* 의 공간 발현 지도 |
| [QC](figures/qc_marker_depth_profiles.png) | 정규화 깊이에 따른 층 마커 발현 프로파일 (층 정의 검증) |

## 주요 관찰 (탐색적)

- **신경 활성 연관 즉시초기유전자 감소**: *Npas4, Fos, Fosb, Junb, Egr4* 등이 PTX군에서 대부분의 층에서 낮았습니다 (*Npas4* 는 L2/3–L6에서 log2FC ≈ −0.8 ~ −1.2, *Fos* 는 −0.2 ~ −0.6).
- **시냅스/신경돌기 관련 유전자 감소**: *Ddn, Nptxr, Camk2d, Syngap1, Map2, Nrxn2, Olfm1* 등이 층 전반에서 일관되게 낮았고, 특히 L4–L6에서 두드러졌습니다.
- **산화적 인산화(OXPHOS) 관련 유전자 소폭 증가**: *Ndufa4, Ndufa6, Uqcrh, Uqcc2, Chchd10* 등이 층 전반에서 약 +0.3 log2FC.
- **L6에서 희소돌기아교세포/수초 유전자 증가** (*Mag, Mog, Mal, Plp1*): 백질 경계와 가까워 층 경계 추정 오차나 절편 해부학 수준 차이의 영향을 받을 수 있어, 생물학적 변화로 단정하지 않습니다.
- **L1(–L2/3)의 *Npy*, *Cartpt* 증가** 경향 (*Npy* 는 L4–L6에서도 +0.7 ~ +0.8).
- GABA 계열(*Gad1, Pvalb*)은 일부 층에서 증가 방향이지만 발현량이 낮아 불확실합니다.

> 한 가지 주의: 층별 결과는 **같은 4개 절편**에서 나왔으므로, 여러 층에서 같은 방향으로 나타난 변화는 독립 반복이 아니라 "절편 수준의 공통 효과(처치 효과 또는 배치/절편 차이)"일 수 있습니다.

## Data

| 항목 | 내용 |
|---|---|
| 출처 | NCBI GEO [GSE325554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554) |
| 논문 | Aging Cell 22(7):e13832 (2023), *Accelerated cerebromicrovascular senescence contributes to cognitive decline in a mouse model of paclitaxel (Taxol)-induced chemobrain*. PMID 37243381 |
| 플랫폼 | 10x Genomics Visium (fresh frozen 뇌 절편), *Mus musculus*, 수컷 p16-3MR |
| 처치 | PTX 5 mg/kg/day i.p., 5일 × 2 cycle (cycle 간 7일), 처치 6개월 후 채취 |
| 사용 샘플 | Ctrl1 (GSM9608398), Ctrl2 (GSM9608399), PTX1 (GSM9608400), PTX2 (GSM9608401) |
| 제외 샘플 | PTX+GCV, PTX+ABT263 (senolytic 처치군; 이번 질문 범위 밖) |

원시 데이터(약 171 MB)는 용량 문제로 저장소에 포함하지 않았습니다. `scripts/01_download_geo.py` 로 다시 받을 수 있습니다 (무결성 검증 포함).

## Methods 요약

1. **정규화**: 스팟별 CP10k → log1p, 이웃 스팟과 가벼운 공간 평활화(자기 0.5 + 이웃 0.5).
2. **피질 마스크**: 평활화한 *Slc17a7* ≥ 1.6 이고 *Hpca* < 2.4 (해마·백질·선조체·시상 제외). 슬라이드 바깥에서 flood-fill로 도달 가능한 **외부 경계**만 pia로 인정(찢어진 틈 무시).
3. **정규화 깊이**: `depth = (D_pia + 0.5) / T_local` (pia = 0, 백질 경계 = 1). `T_local` 은 가장 가까운 pia 지점 주변의 국소 피질 두께 중앙값.
4. **Layer 구간** (깊이): L1 0–0.10, L2/3 0.10–0.30, L4 0.30–0.45, L5 0.45–0.72, L6 0.72–1.0. Allen CCFv3 계열의 비율을 기준으로 하되, L4 경계는 *Rorb* 발현 정점(≈0.35)에 맞춰 조정했습니다 (`03_qc_layers.py` 로 확인).
5. **Pseudobulk 차등발현**: 절편 × layer 단위로 UMI 합산 → logCPM(prior 2) → log2FC = mean(PTX) − mean(Ctrl). 변량은 평균 발현이 비슷한 유전자 군의 중앙값 쪽으로 수축(moderated t, prior df d0 = 4 **고정값**, 총 df 6). 스팟 단위 검정은 의사반복(pseudoreplication) 때문에 사용하지 않았습니다.
6. **방향 일치(concordance)**: PTX 2개 × Ctrl 2개의 4개 절편쌍 모두에서 부호가 같은 유전자.
7. **표시용 제외(`tech_flag`)**: 혈액(*Hba/Hbb*), 맥락얼기(*Ttr*), 미토콘드리아(*mt-*), *Gm\*/\*Rik*, *Malat1*, *Neat1*, 고삐핵 마커(*Gpr151, Gng8*)는 모식도의 상위 유전자 목록에서 제외했습니다. 결과 표에는 `tech_flag` 열로 남아 있습니다.

### 알려진 문제

- FDR < 0.1 통과 유전자(L1·L6 *Ttr*, L6 *Hbb-bs*, L5 *Gng8*, *Gpr151*, *Gm5741*)는 **혈액/맥락얼기 오염 또는 고삐핵 등 비피질 스팟 혼입** 가능성이 높아 생물학적 결과로 해석하지 않았습니다.
- 절편마다 해부학적 수준(bregma)과 피질 영역(체성감각/운동/시각 등)이 다릅니다. 이것이 층별 발현에 영향을 줄 수 있습니다.
- Ctrl1 은 조직 상단이 캡처 영역 경계에서 잘려 있는 것으로 보이며, 피질 스팟이 상대적으로 적습니다 (623개 vs 다른 절편 817–979개).
- 총 UMI 가 절편 간 차이가 큽니다 (스팟당 중앙값 Ctrl1 7.3k, Ctrl2 12.3k, PTX1 15.4k, PTX2 13.3k). CPM 정규화로 보정했지만 낮은 발현 유전자는 불안정합니다.
- 층 정의는 마커 기반 검증만 거쳤고, 조직학적(수동) 주석이나 Allen 참조 지도와의 정량 비교는 하지 않았습니다.

## 결과 파일

| 파일 | 내용 |
|---|---|
| `data/processed/spot_layers.csv` | 스팟별 layer, 정규화 깊이, 피질 여부 |
| `data/processed/pseudobulk_counts.csv.gz` | 절편 × layer pseudobulk 원시 카운트 |
| `data/processed/pseudobulk_summary.csv` | 절편 × layer 스팟 수, UMI 합 |
| `data/processed/layer_de_all.csv.gz` | 5개 층 전체 DE 결과 (log2FC, t_mod, p, fdr, concordant4, tech_flag) |
| `data/processed/layer_de_{L1,L23,L4,L5,L6}.csv` | 층별 DE 결과 |
| `figures/` | 위 그림 파일 |
| `docs/command_timing_log.md` | 분석 중 실행한 모든 명령의 시작/종료 시각과 소요 시간 |
| `docs/chat_log.md` | 이 분석을 진행한 세션의 대화 기록 |

## 재현 방법

```powershell
pip install -r requirements.txt
python scripts/01_download_geo.py     # GEO에서 원시 파일 다운로드 (약 171 MB, 3분 내외)
python scripts/02_assign_layers.py    # layer 주석 -> data/processed/spot_layers.csv
python scripts/03_qc_layers.py        # QC 그림
python scripts/04_layer_de.py         # pseudobulk DE
python scripts/05_figures.py          # Fig. 1-5
```

`scripts/timed.ps1` 로 감싸서 실행하면 소요 시간이 `docs/command_timing_log.md` 에 누적됩니다.

```powershell
.\scripts\timed.ps1 -Label "layer 할당" -Command "python scripts/02_assign_layers.py"
```

테스트 환경: Windows 11, Python 3.11, numpy 2.4 / pandas 2.3 / scipy 1.17 / scikit-learn 1.9 / matplotlib 3.10.

## 저장소 구조

```
cipn_cortex_layer_seq/
├─ README.md · VERSION · CHANGELOG.md · WORK_LOG.md
├─ scripts/        01~05 분석 스크립트, common.py, timed.ps1
├─ data/
│  ├─ raw/         (gitignore) GEO 원시 데이터, 읽기 전용
│  └─ processed/   spot_layers, pseudobulk, DE 결과
├─ figures/        Fig. 1–5, QC
├─ docs/           command_timing_log.md, chat_log.md
└─ Archive/        탐색 단계 스크립트(exploration)
```

## 폰트

그림 본문은 Pretendard, 범례(영문·숫자)는 Times New Roman 을 사용했습니다 (한글은 Pretendard 로 대체).

## 인용 및 라이선스

- 원 데이터: Ungvari, Csiszar, Kiss, Patai, Gautam 외, GEO GSE325554 / *Aging Cell* 2023;22(7):e13832. 데이터 이용은 NCBI GEO 정책을 따릅니다.
- 이 저장소의 코드와 분석 결과물은 연구·교육 목적의 탐색적 자료이며, 임상적 결론의 근거로 사용할 수 없습니다.
