# cipn_cortex_layer_seq

**Paclitaxel 처치 마우스 신피질의 layer별 발현 차이 — 공개 Visium 공간 전사체 재분석**

**Version: v0.2.0** (2026-12-03) · [CHANGELOG](CHANGELOG.md) · [세션 로그](docs/session_log.md) · [명령 시간 로그](docs/command_timing_log.md)

---

## Abstract

화학요법 유발 말초신경병증(CIPN) 환경에서 대뇌피질 layer별로 유전자 발현이 어떻게 달라지는지를 공개 데이터로 살펴보았다. rodent 피질을 layer 해상도로 측정한 공개 데이터 중 항암제 처치군을 포함한 것은 paclitaxel 처치 마우스의 10x Visium 데이터(GEO GSE325554)가 유일했으며, 이 데이터는 CIPN 통증 모델이 아니라 인지저하(chemobrain) 모델이다. 대조군 2개, paclitaxel군 2개 관상절편에서 정규화 피질 깊이(pia 0 → 백질 경계 1)로 신피질 L1, L2/3, L4, L5, L6를 정의하고(층 마커 발현 정점으로 검증), 절편 × layer 단위 pseudobulk로 차등발현을 검정하였다. 개별 유전자 수준의 다중검정 보정 통과 신호는 사실상 없었고(FDR < 0.1: 층당 0–3개, 모두 혈액·맥락얼기·고삐핵 등 비피질 신호 또는 예측 유전자), 층 전체의 변화 폭도 처치 없이 기대되는 절편 간 변동을 4–21%만 넘었다. 다만 유전자 패널 수준에서는 즉시초기유전자(IEG)와 시냅스 유전자의 감소, 산화적 인산화(OXPHOS)와 수초 유전자의 증가가 다섯 층 모두에서 같은 방향으로 나타났고, 명목 유의 유전자의 수는 L5와 L6에서 우연 기대값의 약 2배였다. 이 결과는 **n = 2의 탐색적 관찰**이며, 가설 생성 이상의 근거로 쓸 수 없다.

> ⚠️ **먼저 읽어 주세요**
> 1. **CIPN 코호트가 아닙니다.** GSE325554는 paclitaxel "chemobrain" 모델(처치 6개월 후 채취)이며, 말초신경병증·통증 표현형은 확인되지 않았습니다. 이 저장소의 결과는 "CIPN의 피질 변화"가 아니라 "paclitaxel 노출 후 피질의 layer별 발현 차이"입니다.
> 2. **군당 절편 n = 2**입니다. 모든 p값은 탐색용이며, 개별 유전자 FDR 통과 신호는 비피질 오염으로 판단했습니다.
> 3. 같은 4개 절편에서 나온 결과이므로, 층 간 방향 일치는 **독립 반복이 아닙니다**(절편 수준 공통 효과일 수 있음).
> 4. layer는 정규화 깊이로 추정한 **규칙 기반 주석**이며, 조직학적 주석과 정량 비교하지 않았습니다.
> 5. 원 논문이 주목한 senescence 마커 *Cdkn2a*, 염증 유전자 *Tnf, Il1b, Il6, Ccl2, Lcn2, Gdf15* 는 발현이 낮아(pseudobulk 평균 CPM < 2) **검정 대상에서 빠졌습니다**. 이 분석으로는 그 가설을 검증할 수 없습니다.

![Fig. 6 해부학 그림 위의 layer 표현](figures/fig6_anatomy_layer_overlay.png)

**Fig. 6.** 실제 PTX2 절편(H&E) 위에 추정 layer를 입힌 도식(좌)과 피질 column 모식도(우). 각 칩은 해당 층에서 PTX 대 Ctrl의 패널 중앙값 log2FC(IEG, 시냅스, OXPHOS, 수초)이다.

| Figure | 내용 |
|---|---|
| [Fig. 1](figures/fig1_layer_annotation.png) | 4개 절편의 layer 주석 지도 + 층 마커 유전자 heatmap |
| [Fig. 2](figures/fig2_volcano_by_layer.png) | 층별 PTX vs Ctrl volcano plot |
| [Fig. 3](figures/fig3_panel_heatmap.png) | 기능 패널별 층별 log2FC |
| [Fig. 4](figures/fig4_cortical_column_schematic.png) | 층별 상위 변화 유전자 column 모식도 |
| [Fig. 5](figures/fig5_spatial_selected_genes.png) | *Npas4, Fos, Nptxr, Mag* 공간 발현 지도 |
| [Fig. 6](figures/fig6_anatomy_layer_overlay.png) | **해부학 그림(실제 조직 이미지) 위 layer 표현** |
| [QC](figures/qc_marker_depth_profiles.png) | 정규화 깊이에 따른 층 마커 발현 프로파일 |

---

## 1. Methods

### 1.1 데이터

| 항목 | 내용 |
|---|---|
| 출처 | NCBI GEO [GSE325554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554) |
| 논문 | *Aging Cell* 22(7):e13832 (2023), "Accelerated cerebromicrovascular senescence contributes to cognitive decline in a mouse model of paclitaxel (Taxol)-induced chemobrain" (PMID 37243381) |
| 플랫폼 | 10x Genomics Visium, fresh frozen 뇌 절편(관상절), *Mus musculus*, 수컷 p16-3MR |
| 처치 | paclitaxel 5 mg/kg/day i.p., 5일 × 2 cycle(cycle 간 7일), 처치 6개월 후 채취 |
| 사용 샘플 | Ctrl1 (GSM9608398), Ctrl2 (GSM9608399), PTX1 (GSM9608400), PTX2 (GSM9608401) |
| 제외 샘플 | PTX+GCV, PTX+ABT263 (senolytic 처치군; 질문 범위 밖) |

스팟 간격은 약 100 µm(원본 이미지 기준 49.7 px, hires 약 24.2 px, scalef 0.486)이다. 원시 파일은 임시 폴더로 받아 Content-Length와 gzip 해제를 검증한 뒤에만 저장한다(`01_download_geo.py`).

### 1.2 스팟 수준 전처리

스팟별 UMI를 CP10k로 정규화하고 log1p 변환했다. 마스크 작성용 신호는 가까운 이웃(1.15 pitch 이내)과 가볍게 평활화했다(자기 0.5 + 이웃 평균 0.5).

### 1.3 신피질 마스크와 layer 할당

1. **피질 마스크**: 평활화한 *Slc17a7* ≥ 1.6 이고 *Hpca* < 2.4인 스팟(흥분성 신경세포가 많고 해마가 아닌 영역).
2. **pia 정의**: 캡처 격자 바깥에서 flood-fill로 도달 가능한 **외부 경계**에 닿은 조직 스팟 중, 마스크로부터 2.5 pitch 이내인 것(조직 내부의 찢어진 틈은 무시).
3. **L1 구제**: 마스크에는 못 들었지만 pia에서 1.05 pitch 이내이고 마스크에서 1.2 pitch 이내인 스팟을 피질로 포함(L1은 *Slc17a7* 양성 세포가 적음).
4. **정규화 깊이**: `depth = (D_pia + 0.5) / T_local`, [0, 1]로 절단. `D_pia`는 가장 가까운 pia 스팟까지 거리(pitch), `T_local`은 pia 스팟에서 가장 가까운 비피질 조직 스팟까지 거리를 6 pitch 반경에서 중앙값으로 평활화한 국소 두께(최소 3 pitch)이며 각 스팟은 가장 가까운 pia 스팟의 값을 물려받는다. `D_pia` ≤ 13 pitch, `D_pia + 0.5 ≤ 1.15 T_local`인 스팟만 사용했다.
5. **Layer 구간**: L1 0–0.10, L2/3 0.10–0.30, L4 0.30–0.45, L5 0.45–0.72, L6 0.72–1.0. Allen CCFv3 계열의 상대 두께를 출발점으로 삼되(Wang *et al.*, *Cell* 2020), L4의 경계는 *Rorb* 발현 정점(≈0.35)에 맞춰 조정했다. **이 조정은 같은 데이터의 마커 프로파일로 이루어졌으므로 L4 경계에 한해 순환적 요소가 있다.**

전역 클러스터링(KMeans k = 12)과 수동 ROI 지정도 시험했으나 절편마다 해부학 수준이 달라 일관성이 없거나 재현성이 낮아 폐기했다(`Archive/exploration/`).

### 1.4 Layer 주석 검증

층별 대표 마커(*Ndnf, Reln, Cux2, Calb1, Rasgrf2, Rorb, Bcl11b, Fezf2, Crym, Pcp4, Foxp2, Tle4, Ntsr1, Nr4a2* 등)의 평균 발현을 깊이(0.05 단위 bin)에 따라 그려 정점 위치를 확인했다(`03_qc_layers.py`, [QC 그림](figures/qc_marker_depth_profiles.png)).

### 1.5 Pseudobulk 차등발현(PTX vs Ctrl)

- 스팟 단위 검정은 의사반복 문제 때문에 쓰지 않고, **절편 × layer**마다 원시 UMI를 합산(pseudobulk)했다. 같은 심볼에 대응되는 복수의 Ensembl ID 40개는 합산했다.
- 층마다 4개 pseudobulk의 CPM을 구해 log2(CPM + 2)로 변환했고, 4개 평균 CPM ≥ 2인 유전자만 검정했다(층당 약 12,600–12,800개).
- log2FC = mean(PTX) − mean(Ctrl).
- 분산은 군 내 합동 분산(df = 2)을 평균 발현이 비슷한 유전자(20개 분위 bin)의 중앙값 쪽으로 수축한 moderated t로 검정했다. 사전 자유도 d0 = 4는 **데이터로 추정하지 않은 고정값**이며, 총 자유도는 6이다(limma의 아이디어를 단순화한 것으로, 정식 limma-voom 분석이 아니다).
- 방향 일치(concordance): PTX 2개 × Ctrl 2개, 총 4개 쌍 모두에서 log2FC의 부호가 같은 유전자.
- 다중검정은 층 안에서 Benjamini–Hochberg FDR로 보정했다.
- "후보" 기준(탐색용): 명목 p < 0.01, 방향 일치, |log2FC| > 0.5.
- 표시용 제외(`tech_flag`): 혈액(*Hba/Hbb*), 맥락얼기(*Ttr*), 미토콘드리아(*mt-*), *Gm\**/*\*Rik*, *Malat1*, *Neat1*, *Xist*, *Tsix*, *Snhg\**, 고삐핵 마커(*Gpr151*, *Gng8*). 결과 표에는 열로 남기고, "clean"으로 표기된 집계에서만 제외했다.

### 1.6 유전자 패널과 요약 통계

기능 패널(IEG, 시냅스/흥분성, GABA, OXPHOS, 신경아교/염증, 희소돌기아교세포/수초, senescence/스트레스)을 사전에 정하고, 층별로 패널 유전자 log2FC의 중앙값, 증가·감소 유전자 수, 방향 일치 유전자 수를 집계했다(`06_summary_stats.py`, `data/processed/summary/T4`). 패널은 검정 대상에 남은 유전자만 포함하며, 구성 유전자 수는 층마다 다를 수 있다(예: *Atf3* 는 L5, L6에서만 검정됨).

### 1.7 잡음 기준선(noise benchmark)

처치 효과의 크기를 가늠하기 위해 **같은 군 안의 절편 쌍**(Ctrl1−Ctrl2, PTX1−PTX2)의 log2FC 분포 폭을 구했다. 군 내 분산 σ² 에서 같은 군의 쌍 차이의 분산은 2σ²이고 2 대 2 평균 대비의 분산은 σ²이므로, 처치 효과가 전혀 없을 때 PTX−Ctrl 대비의 SD는 합동 σ와 같아야 한다. 관측 SD를 이 값으로 나눈 비를 효과 크기의 지표로 보고했다(`T7`, `T7b`).

### 1.8 소프트웨어와 코드 공개

Python 3.11 (numpy, pandas, scipy, scikit-learn, statsmodels, matplotlib, Pillow). 모든 코드는 `scripts/`에 있으며 실행 순서는 아래 [재현 방법](#4-재현-방법과-저장소-구조)에 있다. 그림은 본문 Pretendard, 범례 Times New Roman(한글은 Pretendard 대체)이다. 압축 파일은 동기화 폴더에서 깨질 수 있어, 임시 폴더에 쓰고 검증한 뒤 옮기는 방식(`safe_to_csv_gz`)과 무결성 검사(`check_integrity.py`)를 적용했다.

---

## 2. Results

### 2.1 데이터 구성과 layer 주석

**Table 1. 절편 QC와 피질 스팟 수**

| 절편 | 군 | 조직 스팟 | 스팟당 UMI(중앙값) | 스팟당 유전자(중앙값) | 피질 스팟 (비율) | 피질 두께 중앙값 (pitch, ≈mm) |
|---|---|---|---|---|---|---|
| Ctrl1 | Ctrl | 2,453 | 7,258 | 2,957 | 623 (25.4%) | 6.0 (0.60) |
| Ctrl2 | Ctrl | 2,700 | 12,272 | 4,001 | 910 (33.7%) | 6.8 (0.68) |
| PTX1 | PTX | 2,636 | 15,365 | 4,725 | 817 (31.0%) | 7.0 (0.70) |
| PTX2 | PTX | 2,770 | 13,308 | 4,352 | 979 (35.3%) | 10.6 (1.06) |

**Table 2. 층별 스팟 수(좌)와 pseudobulk UMI 합(우)**

| 절편 | L1 | L2/3 | L4 | L5 | L6 | | L1 | L2/3 | L4 | L5 | L6 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Ctrl1 | 86 | 125 | 76 | 148 | 188 | | 0.51M | 1.18M | 0.98M | 1.73M | 1.86M |
| Ctrl2 | 145 | 208 | 140 | 190 | 227 | | 1.33M | 3.14M | 2.53M | 3.10M | 3.71M |
| PTX1 | 94 | 180 | 114 | 197 | 232 | | 1.28M | 3.91M | 3.12M | 4.99M | 4.71M |
| PTX2 | 93 | 261 | 137 | 254 | 234 | | 0.86M | 4.83M | 2.84M | 4.93M | 3.51M |

세 절편은 추정 피질 두께가 0.60–0.70 mm로, 성체 마우스 체성감각 피질의 통상 두께(약 1 mm 안팎)보다 얇다. 절편이 비스듬히 잘렸거나 마스크가 보수적으로 잡혔을 가능성이 있다. Ctrl1은 조직 상단이 캡처 영역 경계에서 잘려 피질 스팟이 가장 적다.

**Table 3. 층 마커의 깊이 정점 (정규화 깊이)**

| 기대 층 | 마커(정점 깊이) |
|---|---|
| L1 | *Ndnf* (0.05), *Reln* (0.25) |
| L2/3 | *Cux2* (0.25), *Calb1* (0.25), *Rasgrf2* (0.25), *Satb2* (0.95) |
| L4 | *Rorb* (0.35) |
| L5 | *Fezf2* (0.65), *Bcl11b* (0.75), *Crym* (0.75), *Pcp4* (0.75) |
| L6 | *Foxp2* (0.85), *Ntsr1* (0.85), *Tle4* (0.95), *Nr4a2* (0.95) |

L2/3, L4, L6의 대표 마커는 기대한 층 안에서 정점을 보였다. 반면 L5 마커 다수(*Bcl11b, Crym, Pcp4*)는 정점이 0.75로 L5/L6 경계(0.72) 바로 안쪽에 있어, **L5 신호 일부가 L6로 배정되었을 수 있다**. *Satb2* 는 전 층에 퍼진 마커라 L2/3 정점을 기대하지 않았다.

### 2.2 층별 차등발현 개요

**Table 4. 층별 PTX vs Ctrl 차등발현 요약**

| 층 | 검정 유전자 | 방향 일치 | 후보↑ / ↓ | 후보↑ / ↓ (clean) | 명목 p<0.01 (기대 ≈1%) | p<0.05 (기대 ≈5%) | FDR<0.1 |
|---|---|---|---|---|---|---|---|
| L1 | 12,785 | 4,632 | 30 / 11 | 25 / 11 | 41 (≈128) | 571 (≈639) | 1 (*Ttr*) |
| L2/3 | 12,629 | 5,208 | 98 / 27 | 87 / 20 | 162 (≈126) | 1,094 (≈631) | 0 |
| L4 | 12,598 | 4,737 | 65 / 61 | 60 / 56 | 145 (≈126) | 899 (≈630) | 0 |
| L5 | 12,646 | 4,983 | 142 / 59 | 125 / 51 | 250 (≈126) | 1,156 (≈632) | 3 (*Gng8, Gm5741, Gpr151*) |
| L6 | 12,647 | 4,972 | 134 / 53 | 125 / 50 | 232 (≈126) | 1,156 (≈632) | 2 (*Ttr, Hbb-bs*) |

- 개별 유전자의 FDR < 0.1 통과 신호는 층 합계 6개(L1 1개, L5 3개, L6 2개)뿐이었고 모두 **혈액(*Hbb-bs*), 맥락얼기(*Ttr*), 고삐핵(*Gpr151, Gng8*), 예측 유전자(*Gm5741*)**로, 피질 바깥 스팟이 마스크에 섞여 들어온 신호로 판단한다. 생물학적 결과로 해석하지 않았다.
- 명목 p < 0.01인 유전자 수는 L1에서 우연 기대값(약 128개)보다 오히려 적었고, L2/3–L4에서 약 1.1–1.3배, **L5와 L6에서 약 1.8–2.0배**였다. p < 0.05에서도 L2/3, L5, L6이 기대값의 약 1.7–1.8배였다. 즉 처치 관련 신호가 있다면 L2/3와 깊은 층에 있을 가능성이 있으나, 이 초과분이 몇 개 유전자 때문인지 보여주는 증거는 아니다.
- 명목 유의 유전자는 **증가 쪽으로 치우쳤다**(예: L5 p<0.01의 176↑ / 74↓, L6 166↑ / 66↓). 총 RNA 대비 CPM 정규화에서는 일부 유전자 군(예: 신경돌기·시냅스)이 줄면 나머지가 상대적으로 올라가는 조성 효과가 생기므로, 증가 쪽 치우침은 이 효과와 구분되지 않는다.
- 처치 효과가 큰 층의 상위 후보(Table 5)는 대체로 명목 p ≈ 10⁻⁴ 수준이며 FDR은 0.27–0.78이다.

**Table 5. 층별 명목 p가 가장 작은 상위 유전자(log2FC)**

| 층 | 증가 | 감소 |
|---|---|---|
| L1 | *Bmyc* (+0.80), *A2ml1* (+1.39), *Tram1l1* (+1.01), *Mrps36* (+0.74), *Slc38a2* (+0.68) | *Cdk5r2* (−1.02), *Twsg1* (−1.15), *Agt* (−1.81), *Ankrd12* (−1.09), *Sgsm2* (−0.66) |
| L2/3 | *Tac2* (+1.55), *Ly6c1* (+0.91), *Pkd1* (+0.75), *Clk3* (+0.77), *Arl6ip5* (+0.61) | *Nfib* (−0.62), *Ddn* (−0.78), *Ids* (−0.49), *Stum* (−0.61), *Sowaha* (−0.67) |
| L4 | *Neurod6* (+1.05), *Syt2* (+1.34), *Ovol2* (+1.27), *Ccdc136* (+0.61), *Tmem25* (+0.74) | *Ddn* (−0.87), *Cplx2* (−0.75), *Nptxr* (−0.66), *Stum* (−0.94), *Hpcal4* (−0.76) |
| L5 | *Pou3f1* (+1.14), *Pvalb* (+0.88), *Cox6a2* (+0.80), *Enpp2* (+0.59), *Gng11* (+0.79) | *Stum* (−0.91), *Nptxr* (−0.78), *Ddn* (−0.75), *Camk2d* (−0.76), *Myh7* (−1.42) |
| L6 | *Mag* (+1.09), *Trbc2* (+1.00), *Mal* (+0.91), *Mog* (+1.13), *Enpp2* (+0.95) | *Stum* (−1.03), *Cpne6* (−0.73), *Rab3c* (−0.66), *Ddn* (−0.65), *Phyhip* (−0.74) |

(오염 플래그 유전자는 제외. 전체 목록은 `data/processed/summary/T8_top_genes.csv`.)

### 2.3 기능 패널 수준의 변화

**Table 6. 패널별 층별 중앙값 log2FC (증가 / 감소 유전자 수)**

| 패널 (유전자 수) | L1 | L2/3 | L4 | L5 | L6 |
|---|---|---|---|---|---|
| IEG / 신경 활성 (11) | −0.26 (4/7) | −0.33 (2/9) | −0.35 (1/10) | −0.52 (1/10) | −0.47 (1/10) |
| 시냅스 / 흥분성 (12) | −0.34 (2/10) | −0.32 (2/10) | −0.47 (1/11) | −0.53 (1/11) | −0.35 (1/11) |
| GABA 계열 (7) | +0.34 (7/0) | +0.19 (5/2) | +0.31 (7/0) | +0.10 (5/2) | +0.30 (5/2) |
| OXPHOS (7) | +0.33 (7/0) | +0.28 (7/0) | +0.30 (7/0) | +0.39 (7/0) | +0.33 (7/0) |
| 수초 / 희소돌기아교세포 (5) | +0.47 (5/0) | +0.59 (5/0) | +0.52 (5/0) | +0.58 (5/0) | +0.73 (5/0) |
| 신경아교 / 염증 (6) | −0.05 (2/4) | +0.07 (3/3) | −0.02 (3/3) | −0.09 (2/4) | +0.11 (5/1) |
| senescence / 스트레스 (4–5) | +0.29 (3/1) | −0.03 (1/3) | +0.23 (3/1) | −0.06 (2/3) | +0.16 (4/1) |

- **IEG와 시냅스 유전자는 다섯 층 모두에서 감소 방향**이었고, 깊은 층(L4–L6)에서 폭이 더 컸다. 대표 사례로 *Npas4* 는 −0.81 ~ −1.18 (5개 층 모두 4쌍 방향 일치, 명목 p 0.03–0.09), *Ddn* 은 −0.64 ~ −0.87 (5개 층 모두 방향 일치, L2/3–L6에서 p ≤ 0.001), *Nptxr* 은 L1 −0.21에서 L6 −0.87로 깊을수록 커졌다(L4–L6 p ≤ 0.007). 반면 *Egr1* 은 L1, L2/3, L4, L6에서 오히려 증가(+0.28 ~ +0.40), *Arc* 와 *Fos* 의 방향은 층마다 일관되지 않아, IEG 패널의 감소는 전 유전자에 걸친 것이 아니라 *Npas4* 같은 일부에 의해 주도된다.
- **OXPHOS와 수초 유전자는 모든 층에서 증가**했다(OXPHOS 7개 유전자가 전 층에서 전부 증가). 수초 유전자(*Plp1, Mog, Mbp, Mag, Mobp*)의 증가는 L6에서 가장 컸고(+0.73), 이는 백질 경계 인접 효과나 절편 해부학 수준 차이, 층 경계 추정 오차의 영향일 수 있다.
- **GABA 계열**은 증가 방향이나 *Pvalb*(L5 +0.88, p < 0.001; L4 +0.76; L6 +1.11)를 제외하면 개별 근거가 약하고, *Sst* 은 L1(+1.32)과 L4(+0.63) 외에는 변화가 없다. 발현량이 낮아 불확실하다.
- **염증 패널은 변화가 없었다**(중앙값 −0.09 ~ +0.11, 증가·감소가 섞임). *Aif1, Gfap, Cd68* 은 모든 층에서 검정되었으나 일관된 방향이 없었다. senescence 패널의 *Cdkn1a* 도 층에 따라 방향이 달랐다(L1 +0.38 ~ L5 −0.06, 모두 p > 0.1). *Atf3* 는 L5, L6에서만 검정되었다(−0.29, −0.82; 방향 불일치).
- *Npy* 는 모든 층에서 증가(L1 +2.08, 나머지 +0.54 ~ +0.80; L4 p = 0.002, L6 p < 0.001)했고, *Cartpt* 는 L1과 L2/3에서 +1.4로 증가했으나 L5, L6에서는 −0.3으로 방향이 반대였다.

### 2.4 층 간 일관성

**Table 7. 층 간 log2FC의 Spearman 상관**(다섯 층 모두에서 평균 CPM ≥ 20인 유전자, 방향 일치·오염 플래그 여부와 무관)

| | L1 | L2/3 | L4 | L5 | L6 |
|---|---|---|---|---|---|
| L1 | 1.00 | 0.41 | 0.34 | 0.34 | 0.31 |
| L2/3 | 0.41 | 1.00 | 0.48 | 0.51 | 0.44 |
| L4 | 0.34 | 0.48 | 1.00 | 0.49 | 0.46 |
| L5 | 0.34 | 0.51 | 0.49 | 1.00 | 0.54 |
| L6 | 0.31 | 0.44 | 0.46 | 0.54 | 1.00 |

층 간 상관은 0.31–0.54로 양(+)이며, 인접한 깊은 층(L5–L6)에서 가장 높았다. 이는 처치 효과가 층 전반에 걸쳐 있을 가능성과, **같은 절편에서 유래한 공통 변동(절편 간 차이)**이 층 간에 공유될 가능성을 모두 시사하며, 이 설계로는 둘을 구분할 수 없다.

다섯 층 중 4–5개 층에서 같은 방향으로 방향 일치를 보인 "층 전반" 유전자(명목 p < 0.05, 평균 CPM ≥ 20, clean) 중에서는 *Lars2*(5개 층 평균 −2.09), *Cdr1os*(−1.00), *Stum*(−0.87), *Agap2*(−0.85), *Cdk5r2*(−0.78), *Ddn*(−0.74)의 감소와 *Npy*(+1.07), *Gng11*(+0.75), *Enpp2*(+0.67), *Plp1*(+0.59)의 증가가 컸다([T6](data/processed/summary/T6_pan_layer_genes.csv)). *Lars2* 는 다섯 층 모두에서 −1.98 ~ −2.28로 거의 같은 크기로 감소했는데(모두 방향 일치, p 0.01–0.04), 이처럼 층에 따라 달라지지 않는 큰 변화는 층 특이적 생물학보다 **절편 수준의 효과**일 수 있다(검증하지 않았음).

### 2.5 처치 효과의 크기와 절편 간 변동

**Table 8. 잡음 기준선**

| 층 | Ctrl1−Ctrl2 SD | PTX1−PTX2 SD | PTX−Ctrl SD (관측) | 처치 없음 기대 SD | 관측/기대 |
|---|---|---|---|---|---|
| L1 | 0.677 | 0.505 | 0.438 | 0.422 | 1.04 |
| L2/3 | 0.445 | 0.269 | 0.292 | 0.260 | 1.12 |
| L4 | 0.483 | 0.311 | 0.312 | 0.287 | 1.09 |
| L5 | 0.403 | 0.253 | 0.289 | 0.238 | 1.21 |
| L6 | 0.395 | 0.276 | 0.281 | 0.241 | 1.17 |

**처치 대 대조의 log2FC 폭(SD 0.28–0.44)은 처치가 전혀 없을 때 기대되는 폭의 1.04–1.21배**에 그쳤다. 특히 같은 군 안의 두 절편 차이(Ctrl1−Ctrl2 SD 0.40–0.68)가 PTX−Ctrl 평균 대비의 폭보다 컸다. 즉 이 데이터에서 절편 간 개체·해부학 변동은 처치 효과보다 크거나 비슷하며, L5(1.21)와 L6(1.17)에서만 기대보다 약간 큰 신호가 있다. 이는 Table 4에서 L5와 L6의 명목 유의 유전자가 많았던 것과 일치하지만, 그 초과 정도(약 20%)는 작다.

### 2.6 공간 발현 지도

Fig. 5는 *Npas4, Fos, Nptxr, Mag* 의 절편별 공간 발현을 보여준다. 이 그림은 층 평균으로 요약한 위 결과와 달리 스팟 수준의 변이를 그대로 보여주므로, 층 평균의 차이가 일부 영역·절편에 치우친 것인지 눈으로 확인하는 데 쓸 수 있다.

---

## 3. Discussion과 한계

**해석.** 이 재분석은 paclitaxel 노출 6개월 후의 마우스 피질에서 (i) 신경 활성 관련 유전자(*Npas4*)와 시냅스·신경돌기 관련 유전자(*Ddn, Nptxr, Camk2d, Syngap1, Nrxn2, Olfm1*)의 감소, (ii) OXPHOS와 수초 유전자의 증가가 층에 관계없이 일관된 방향임을 보였다. 이는 만성 신경 활동 저하와 대사·수초 보상 반응이라는 해석과 모순되지 않으나, 같은 4개 절편의 같은 방향이라는 점에서 독립 반복의 증거는 아니다. 층 특이성은 L5–L6에서 약하게 관찰될 뿐 강하게 주장할 수 없다.

**한계.**

1. 모델이 CIPN(통증)이 아니라 chemobrain이며, 처치와 채취 사이가 6개월로 급성 CIPN 환경과 다르다.
2. 군당 n = 2로 군 내 분산 추정이 불안정하다(df = 2, 수축 d0는 고정값). p값의 보정이 확인되지 않아, "우연 기대값"과의 비교는 정성적 지표로만 쓴다.
3. 절편마다 bregma 수준과 피질 영역이 다르다. 추정 피질 두께가 3개 절편에서 0.6–0.7 mm로 짧은 점도 층 비율 해석에 영향을 준다.
4. layer는 정규화 깊이 기반 규칙 주석이다. L4 경계는 같은 데이터의 마커로 조정했고, L5 마커가 L6 경계 쪽에 치우쳐 L5/L6 경계 추정이 불확실하다. **층 경계를 ±0.05 이동했을 때의 민감도 분석은 수행하지 않았다.**
5. Visium 스팟(직경 55 µm)은 혼합 신호이며 이웃 층의 신호가 섞인다. 세포 조성 변화와 세포 내 발현 변화를 구분할 수 없다(deconvolution 미수행).
6. CPM 정규화는 조성 효과를 가진다(증가 쪽 치우침 등). 총 UMI가 절편 간에 크게 다르다(스팟당 중앙값 7.3k–15.4k).
7. 원 논문의 핵심 가설(senescence: *Cdkn2a*)과 염증 유전자는 발현 저조로 검정되지 않았다.
8. 혈액·맥락얼기·고삐핵 신호가 마스크에 섞여 FDR 통과 신호를 만들었다. 마스크를 더 보수적으로 만들면 달라질 수 있다.

**제안하는 다음 단계.** 같은 연구의 scRNA-seq(GSE325488) 또는 Allen/Tasic 참조로 스팟 deconvolution, 층 경계 민감도 분석, 조직학적 수동 주석과의 비교, CIPN 통증 표현형이 확인된 모델의 피질 데이터가 공개되면 교체.

---

## 4. 재현 방법과 저장소 구조

```powershell
pip install -r requirements.txt
python scripts/01_download_geo.py       # GEO 원시 파일 (약 171 MB, 3분 내외, 무결성 검증 포함)
python scripts/02_assign_layers.py      # layer 주석 -> data/processed/spot_layers.csv
python scripts/03_qc_layers.py          # 마커 깊이 프로파일 QC
python scripts/04_layer_de.py           # pseudobulk DE
python scripts/05_figures.py            # Fig. 1-5
python scripts/06_summary_stats.py      # 본문 표(T1-T9) -> data/processed/summary/
python scripts/07_anatomy_figure.py     # Fig. 6 (해부학 + layer 오버레이)
python scripts/check_integrity.py       # data/ 아래 모든 gz 파일 검증
```

`scripts/timed.ps1` 로 감싸서 실행하면 소요 시간이 `docs/command_timing_log.md` 에 누적됩니다.

```powershell
.\scripts\timed.ps1 -Label "layer 할당" -Command "python scripts/02_assign_layers.py"
```

테스트 환경: Windows 11, Python 3.11, numpy 2.4 / pandas 2.3 / scipy 1.17 / scikit-learn 1.9 / matplotlib 3.10.

```
cipn_cortex_layer_seq/
├─ README.md · VERSION · CHANGELOG.md · WORK_LOG.md
├─ scripts/        01~07 분석 스크립트, common.py, check_integrity.py, timed.ps1
├─ data/
│  ├─ raw/         (gitignore) GEO 원시 데이터, 읽기 전용
│  └─ processed/   spot_layers, pseudobulk, DE 결과, summary/ (본문 표 T1–T9)
├─ figures/        Fig. 1–6, QC
├─ docs/           session_log.md, chat_log.md, command_timing_log.md
└─ Archive/        이전 README, 탐색 단계 스크립트
```

| 파일 | 내용 |
|---|---|
| `data/processed/spot_layers.csv` | 스팟별 layer, 정규화 깊이, 피질 여부 |
| `data/processed/pseudobulk_counts.csv.gz` | 절편 × layer pseudobulk 원시 카운트 (열 이름 `절편\|layer`) |
| `data/processed/pseudobulk_summary.csv` | 절편 × layer 스팟 수, UMI 합 |
| `data/processed/layer_de_all.csv.gz` | 5개 층 전체 DE 결과 (log2FC, t_mod, p, fdr, concordant4, tech_flag) |
| `data/processed/layer_de_{L1,L23,L4,L5,L6}.csv` | 층별 DE 결과 |
| `data/processed/summary/T1–T9*.csv` | 본문 표의 원 수치 |
| `docs/session_log.md` | 이 세션의 요청, 응답, 명령을 시각과 함께 기록한 로그 |
| `docs/chat_log.md` | 대화 요약 기록 |
| `docs/command_timing_log.md` | 모든 명령의 시작/종료 시각과 소요 시간 |

---

## 5. 인용, 참고문헌, 라이선스

- 원 데이터와 논문: GEO GSE325554; *Aging Cell* 2023;22(7):e13832 (PMID 37243381). 데이터 이용은 NCBI GEO 정책을 따릅니다.
- Wang Q *et al.* The Allen Mouse Brain Common Coordinate Framework: a 3D reference atlas. *Cell* 2020;181:936–953.
- Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Stat Appl Genet Mol Biol* 2004;3:Article 3. (moderated t의 아이디어)
- 이 저장소의 코드와 분석 결과물은 연구·교육 목적의 탐색적 자료이며, 임상적 결론의 근거로 사용할 수 없습니다.
