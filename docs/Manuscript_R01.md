# Layer-resolved cortical transcriptional changes after paclitaxel exposure in mice: a re-analysis of public Visium spatial transcriptomics data

*Manuscript draft R01 · repository version v0.3.0 · 3 December 2026*

> **Scope and caveats.** The only public rodent dataset we found that combines cortical layer resolution with an anticancer-drug arm is a paclitaxel "chemobrain" model, not a chemotherapy-induced peripheral neuropathy (CIPN) pain cohort. Each group contains two sections (n = 2). All statistics are exploratory and are intended for hypothesis generation only. Cortical layers were inferred by a rule-based depth model and were not compared against histological annotation.

---

## 1. Methods

### 1.1 Data source and samples

Spatial transcriptomics data were obtained from the NCBI Gene Expression Omnibus (GEO) under accession GSE325554 [1]. The series is linked to a published study of paclitaxel-induced cognitive impairment ("chemobrain") in mice [2]. The experiments used transgenic p16-3MR mice [3], which allow the detection and selective elimination of senescent cells. According to the GEO record, mice received paclitaxel (5 mg/kg/day, two cycles of five days) or vehicle, and brains were collected six months after treatment. Coronal brain sections were profiled with the 10x Genomics Visium platform, a spatially barcoded whole-transcriptome method [4]. Visium spots are 55 µm in diameter with a centre-to-centre spacing of about 100 µm; in the full-resolution image this corresponds to 49.7 px (about 24.2 px in the high-resolution image, scale factor 0.486).

We analysed two vehicle-treated (Ctrl1, GSM9608398; Ctrl2, GSM9608399) and two paclitaxel-treated (PTX1, GSM9608400; PTX2, GSM9608401) hemisphere sections. The senolytic arms (paclitaxel plus ganciclovir or ABT263) were outside the scope of this analysis and were excluded. Raw files were downloaded to a temporary directory, checked against the reported content length and by complete gzip decompression, and only then moved into place.

### 1.2 Spot-level preprocessing

Unique molecular identifier (UMI) counts of each spot were normalised to 10,000 counts per spot and log1p-transformed. For mask construction, signals were lightly smoothed over the nearest neighbours within 1.15 spot pitches (0.5 × own value + 0.5 × mean of neighbours).

### 1.3 Neocortex mask and layer assignment

Layers were assigned by a rule-based pipeline that does not rely on manual regions of interest.

1. **Cortex mask.** Spots with smoothed *Slc17a7* ≥ 1.6 and smoothed *Hpca* < 2.4 were treated as cortex-like (excitatory-neuron-rich tissue that is not hippocampus).
2. **Pial surface.** Tissue spots touching the exterior of the capture grid, found by flood-filling from outside the grid, and lying within 2.5 spot pitches of the mask, were defined as pia. Enclosed tissue tears were ignored.
3. **Layer 1 rescue.** Spots outside the mask but within 1.05 pitches of pia and within 1.2 pitches of the mask were added to the cortex, because layer 1 contains few *Slc17a7*-positive cells.
4. **Normalised depth.** depth = (D_pia + 0.5) / T_local, clipped to [0, 1], where D_pia is the distance to the nearest pia spot in pitches. T_local is the local cortical thickness, defined as the distance from a pia spot to the nearest non-cortical tissue spot, median-smoothed over pia spots within 6 pitches (minimum 3 pitches); each spot inherits the value of its nearest pia spot. Only spots with D_pia ≤ 13 pitches and D_pia + 0.5 ≤ 1.15 T_local were retained.
5. **Layer bins.** L1, 0–0.10; L2/3, 0.10–0.30; L4, 0.30–0.45; L5, 0.45–0.72; L6, 0.72–1.0. The relative layer thicknesses were taken as a starting point from the Allen Mouse Brain Common Coordinate Framework [5]. The L4 boundaries were tuned to the peak of *Rorb* expression (about 0.35) seen in the marker–depth profiles. **Because this tuning used the same data that the profiles were drawn from, it introduces a circular element for the L4 boundaries.**

Global clustering (k-means, k = 12) and manual region-of-interest selection were also tried during development; both were discarded because the anatomical level differed between sections (clustering) or because of limited reproducibility (manual selection).

### 1.4 Validation of the layer annotation

Mean expression of commonly used layer markers (*Ndnf*, *Reln*, *Cux2*, *Calb1*, *Rasgrf2*, *Rorb*, *Bcl11b*, *Fezf2*, *Crym*, *Pcp4*, *Foxp2*, *Tle4*, *Ntsr1*, *Nr4a2*; see for example [6]) was plotted against normalised depth in bins of 0.05, and the position of each marker's peak was recorded.

### 1.5 Pseudobulk differential expression (PTX vs Ctrl)

Spot-level tests were not used, because spots from the same section are not independent replicates (pseudoreplication) [7,8]. Instead, raw UMI counts were summed over all retained spots of one layer in one section (pseudobulk; four pseudobulk profiles per layer). Gene symbols that mapped to more than one Ensembl identifier (40 symbols) were summed.

For each layer, counts per million (CPM) were computed per pseudobulk profile and transformed as log2(CPM + 2). Genes with mean CPM < 2 across the four profiles were not tested (about 12,600–12,800 genes were tested per layer). The log2 fold change (log2FC) was the mean of the two PTX profiles minus the mean of the two Ctrl profiles. Gene-wise variances (pooled within-group, 2 degrees of freedom) were shrunk towards the median variance of genes of similar mean expression (20 quantile bins of mean log-CPM), giving a moderated t-statistic with a prior degrees of freedom d0 fixed at 4 and a total of 6 degrees of freedom. This is a simplified version of the empirical Bayes moderation of Smyth [9]; d0 was **not** estimated from the data, and the procedure is not a full limma-voom analysis.

*Concordance* was defined as the same sign of log2FC in all four PTX-versus-Ctrl section pairs. P values were adjusted within each layer by the Benjamini–Hochberg procedure [10], implemented in statsmodels [11]. For exploratory purposes, a gene was called a *candidate* if the nominal P < 0.01, the change was concordant, and |log2FC| > 0.5. Genes matching likely technical or non-cortical signals (blood *Hba*/*Hbb*, choroid plexus *Ttr*, mitochondrial *mt-*, *Gm\**/*\*Rik*, *Malat1*, *Neat1*, *Xist*, *Tsix*, *Snhg\**, and the habenular markers *Gpr151* and *Gng8*) were flagged (`tech_flag`); flagged genes remain in the result tables and are excluded only from counts labelled "clean" and from top-gene displays.

### 1.6 Gene panels and summary statistics

Functional panels were defined in advance: immediate early genes (IEG)/neuronal activity, synaptic/excitatory, GABAergic, oxidative phosphorylation (OXPHOS), glia/inflammation, oligodendrocyte/myelin, and senescence/stress. For each layer we computed the median log2FC of the panel genes that passed the expression filter, the numbers of increased and decreased genes, and the number of concordant genes. Panels contain only genes that were tested (for example, *Atf3* was tested only in L5 and L6).

### 1.7 Noise benchmark

To judge the size of the treatment effect, we computed the spread of log2FC between two sections *of the same group* (Ctrl1 − Ctrl2 and PTX1 − PTX2). If the within-group variance is σ², the variance of a same-group pair difference is 2σ² and that of the 2-versus-2 mean contrast is σ²; therefore, in the absence of any treatment effect, the standard deviation (SD) of the PTX − Ctrl log2FC should equal the pooled within-group σ. The ratio of the observed SD to this expected value was used as an index of effect size.

### 1.8 Software and data availability

Analyses were run in Python 3.11 with NumPy [12], SciPy [13], statsmodels [11], pandas, scikit-learn, and Pillow; figures were drawn with Matplotlib [14]. All code, processed tables, figures, and logs (including a time-stamped log of every command run) are available in the repository `crewera/cipn_cortex_layer_seq`. Raw data are available from GEO [1]. Because compressed files written directly to a cloud-synchronised folder were occasionally corrupted, output files were written to a temporary directory, verified by full decompression, and then moved (`safe_to_csv_gz`; integrity check `check_integrity.py`).

---

## 2. Results

### 2.1 Dataset and layer annotation

**Table 1. Section quality control and number of cortical spots.**

| Section | Group | Tissue spots | Median UMI per spot | Median genes per spot | Cortical spots (fraction) | Median cortical thickness, pitches (≈ mm) |
|---|---|---|---|---|---|---|
| Ctrl1 | Ctrl | 2,453 | 7,258 | 2,957 | 623 (25.4%) | 6.0 (0.60) |
| Ctrl2 | Ctrl | 2,700 | 12,272 | 4,001 | 910 (33.7%) | 6.8 (0.68) |
| PTX1 | PTX | 2,636 | 15,365 | 4,725 | 817 (31.0%) | 7.0 (0.70) |
| PTX2 | PTX | 2,770 | 13,308 | 4,352 | 979 (35.3%) | 10.6 (1.06) |

**Table 2. Number of spots (left) and pseudobulk UMI totals (right) per layer.**

| Section | L1 | L2/3 | L4 | L5 | L6 | | L1 | L2/3 | L4 | L5 | L6 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Ctrl1 | 86 | 125 | 76 | 148 | 188 | | 0.51 M | 1.18 M | 0.98 M | 1.73 M | 1.86 M |
| Ctrl2 | 145 | 208 | 140 | 190 | 227 | | 1.33 M | 3.14 M | 2.53 M | 3.10 M | 3.71 M |
| PTX1 | 94 | 180 | 114 | 197 | 232 | | 1.28 M | 3.91 M | 3.12 M | 4.99 M | 4.71 M |
| PTX2 | 93 | 261 | 137 | 254 | 234 | | 0.86 M | 4.83 M | 2.84 M | 4.93 M | 3.51 M |

In three of the four sections the estimated cortical thickness (0.60–0.70 mm) was smaller than the roughly 1 mm commonly expected for adult mouse neocortex, suggesting that sections were cut obliquely or that the mask was conservative. In Ctrl1 the top of the tissue was truncated at the border of the capture area, and this section had the fewest cortical spots.

![Fig. 1](../figures/fig1_layer_annotation.png)

**Fig. 1.** Layer annotation maps of the four sections and the layer-marker heat map.

**Table 3. Depth of the peak of marker expression (normalised depth, pia = 0, white-matter border = 1).**

| Expected layer | Marker (depth of peak) |
|---|---|
| L1 | *Ndnf* (0.05), *Reln* (0.25) |
| L2/3 | *Cux2* (0.25), *Calb1* (0.25), *Rasgrf2* (0.25), *Satb2* (0.95) |
| L4 | *Rorb* (0.35) |
| L5 | *Fezf2* (0.65), *Bcl11b* (0.75), *Crym* (0.75), *Pcp4* (0.75) |
| L6 | *Foxp2* (0.85), *Ntsr1* (0.85), *Tle4* (0.95), *Nr4a2* (0.95) |

Markers of L2/3, L4, and L6 peaked within the expected layers. Several L5 markers (*Bcl11b*, *Crym*, *Pcp4*) peaked at 0.75, just inside the L5/L6 boundary (0.72), so **part of the L5 signal may have been assigned to L6**. *Satb2* is broadly expressed across layers and was not expected to peak in L2/3.

![Fig. 6](../figures/fig6_anatomy_layer_overlay.png)

**Fig. 6.** Estimated layers overlaid on the haematoxylin–eosin image of section PTX2 (left) and a schematic cortical column (right). Chips show the median log2FC (PTX vs Ctrl) of the IEG, synaptic, OXPHOS, and myelin panels in each layer.

### 2.2 Layer-wise differential expression

**Table 4. Summary of PTX vs Ctrl differential expression per layer.**

| Layer | Genes tested | Concordant | Candidates up / down | Candidates up / down (clean) | Nominal P < 0.01 (expected ≈ 1%) | P < 0.05 (expected ≈ 5%) | FDR < 0.1 |
|---|---|---|---|---|---|---|---|
| L1 | 12,785 | 4,632 | 30 / 11 | 25 / 11 | 41 (≈128) | 571 (≈639) | 1 (*Ttr*) |
| L2/3 | 12,629 | 5,208 | 98 / 27 | 87 / 20 | 162 (≈126) | 1,094 (≈631) | 0 |
| L4 | 12,598 | 4,737 | 65 / 61 | 60 / 56 | 145 (≈126) | 899 (≈630) | 0 |
| L5 | 12,646 | 4,983 | 142 / 59 | 125 / 51 | 250 (≈126) | 1,156 (≈632) | 3 (*Gng8*, *Gm5741*, *Gpr151*) |
| L6 | 12,647 | 4,972 | 134 / 53 | 125 / 50 | 232 (≈126) | 1,156 (≈632) | 2 (*Ttr*, *Hbb-bs*) |

![Fig. 2](../figures/fig2_volcano_by_layer.png)

**Fig. 2.** Volcano plots of PTX vs Ctrl for each layer.

Only six gene–layer combinations passed FDR < 0.1 (one in L1, three in L5, two in L6). All six were blood (*Hbb-bs*), choroid plexus (*Ttr*), habenular (*Gpr151*, *Gng8*), or predicted (*Gm5741*) genes, consistent with non-cortical spots leaking into the mask, and we did not interpret them biologically.

The number of genes with nominal P < 0.01 was lower than expected by chance in L1 (41 vs about 128), about 1.1–1.3 times the expected number in L2/3 and L4, and **about 1.8–2.0 times the expected number in L5 and L6**. At P < 0.05, L2/3, L5, and L6 each contained about 1.7–1.8 times the expected number. This pattern is compatible with a treatment-related signal in L2/3 and the deep layers, but it does not identify individual genes. Nominally significant genes were skewed towards increases (for example, in L5 at P < 0.01, 176 up vs 74 down; in L6, 166 up vs 66 down). Because CPM normalisation is compositional, a decrease in one group of highly expressed genes (for example, neurite and synaptic genes) can raise the apparent expression of the rest, and the upward skew cannot be separated from this effect. For the top genes of each layer (Table 5), nominal P values were around 10⁻⁴ and FDR values ranged from 0.27 to 0.78.

**Table 5. Genes with the smallest nominal P in each layer (log2FC; flagged genes omitted).**

| Layer | Increased | Decreased |
|---|---|---|
| L1 | *Bmyc* (+0.80), *A2ml1* (+1.39), *Tram1l1* (+1.01), *Mrps36* (+0.74), *Slc38a2* (+0.68) | *Cdk5r2* (−1.02), *Twsg1* (−1.15), *Agt* (−1.81), *Ankrd12* (−1.09), *Sgsm2* (−0.66) |
| L2/3 | *Tac2* (+1.55), *Ly6c1* (+0.91), *Pkd1* (+0.75), *Clk3* (+0.77), *Arl6ip5* (+0.61) | *Nfib* (−0.62), *Ddn* (−0.78), *Ids* (−0.49), *Stum* (−0.61), *Sowaha* (−0.67) |
| L4 | *Neurod6* (+1.05), *Syt2* (+1.34), *Ovol2* (+1.27), *Ccdc136* (+0.61), *Tmem25* (+0.74) | *Ddn* (−0.87), *Cplx2* (−0.75), *Nptxr* (−0.66), *Stum* (−0.94), *Hpcal4* (−0.76) |
| L5 | *Pou3f1* (+1.14), *Pvalb* (+0.88), *Cox6a2* (+0.80), *Enpp2* (+0.59), *Gng11* (+0.79) | *Stum* (−0.91), *Nptxr* (−0.78), *Ddn* (−0.75), *Camk2d* (−0.76), *Myh7* (−1.42) |
| L6 | *Mag* (+1.09), *Trbc2* (+1.00), *Mal* (+0.91), *Mog* (+1.13), *Enpp2* (+0.95) | *Stum* (−1.03), *Cpne6* (−0.73), *Rab3c* (−0.66), *Ddn* (−0.65), *Phyhip* (−0.74) |

![Fig. 4](../figures/fig4_cortical_column_schematic.png)

**Fig. 4.** Schematic cortical column showing the top changed genes in each layer.

### 2.3 Changes at the level of functional gene panels

**Table 6. Median log2FC of each panel by layer (number of increased / decreased genes).**

| Panel (genes) | L1 | L2/3 | L4 | L5 | L6 |
|---|---|---|---|---|---|
| IEG / neuronal activity (11) | −0.26 (4/7) | −0.33 (2/9) | −0.35 (1/10) | −0.52 (1/10) | −0.47 (1/10) |
| Synaptic / excitatory (12) | −0.34 (2/10) | −0.32 (2/10) | −0.47 (1/11) | −0.53 (1/11) | −0.35 (1/11) |
| GABAergic (7) | +0.34 (7/0) | +0.19 (5/2) | +0.31 (7/0) | +0.10 (5/2) | +0.30 (5/2) |
| OXPHOS (7) | +0.33 (7/0) | +0.28 (7/0) | +0.30 (7/0) | +0.39 (7/0) | +0.33 (7/0) |
| Oligodendrocyte / myelin (5) | +0.47 (5/0) | +0.59 (5/0) | +0.52 (5/0) | +0.58 (5/0) | +0.73 (5/0) |
| Glia / inflammation (6) | −0.05 (2/4) | +0.07 (3/3) | −0.02 (3/3) | −0.09 (2/4) | +0.11 (5/1) |
| Senescence / stress (4–5) | +0.29 (3/1) | −0.03 (1/3) | +0.23 (3/1) | −0.06 (2/3) | +0.16 (4/1) |

![Fig. 3](../figures/fig3_panel_heatmap.png)

**Fig. 3.** Layer-wise log2FC of the functional gene panels.

- **IEG and synaptic genes decreased in all five layers**, with larger magnitudes in the deeper layers (L4–L6). *Npas4* ranged from −0.81 to −1.18 across layers (concordant in all five layers; nominal P 0.03–0.09). *Ddn* ranged from −0.64 to −0.87 (concordant in all five layers; P ≤ 0.001 in L2/3–L6). *Nptxr* became more negative with depth, from −0.21 in L1 to −0.87 in L6 (P ≤ 0.007 in L4–L6). In contrast, *Egr1* increased in L1, L2/3, L4, and L6 (+0.28 to +0.40), and the directions of *Arc* and *Fos* were inconsistent across layers. The decrease of the IEG panel is therefore driven by a subset of genes such as *Npas4* rather than by all IEGs.
- **OXPHOS and myelin genes increased in every layer** (all seven OXPHOS genes increased in all five layers). The myelin increase (*Plp1*, *Mog*, *Mbp*, *Mag*, *Mobp*) was largest in L6 (+0.73), which could reflect proximity to the white matter, differences in the anatomical level of the sections, or error in the layer boundary.
- **GABAergic genes** tended to increase, but apart from *Pvalb* (L4 +0.76, L5 +0.88 with P < 0.001, L6 +1.11) individual evidence was weak. *Sst* increased in L1 (+1.32) and L4 (+0.63) but was unchanged elsewhere. Expression levels were low, so these estimates are uncertain.
- **The glia/inflammation panel showed no consistent change** (median −0.09 to +0.11, with mixed directions). *Aif1*, *Gfap*, and *Cd68* were tested in all layers without a consistent direction. Among senescence/stress genes, *Cdkn1a* differed in direction between layers (+0.38 in L1 to −0.06 in L5; all P > 0.1), and *Atf3*, tested only in L5 and L6, decreased (−0.29 and −0.82; not concordant). *Cdkn2a*, *Tnf*, *Il1b*, *Il6*, *Ccl2*, *Lcn2*, and *Gdf15* did not reach the expression threshold (mean CPM < 2) and **could not be tested**.
- *Npy* increased in every layer (L1 +2.08; +0.54 to +0.80 elsewhere; P = 0.002 in L4 and P < 0.001 in L6). *Cartpt* increased in L1 and L2/3 (about +1.4) but changed in the opposite direction in L5 and L6 (about −0.3).

![Fig. 5](../figures/fig5_spatial_selected_genes.png)

**Fig. 5.** Spatial expression of *Npas4*, *Fos*, *Nptxr*, and *Mag* in each section. These maps retain spot-level variation and can be used to check whether the layer means are driven by particular regions or sections.

### 2.4 Consistency across layers

**Table 7. Spearman correlation of log2FC between layers** (genes with mean CPM ≥ 20 in all five layers; irrespective of concordance or technical flag).

| | L1 | L2/3 | L4 | L5 | L6 |
|---|---|---|---|---|---|
| L1 | 1.00 | 0.41 | 0.34 | 0.34 | 0.31 |
| L2/3 | 0.41 | 1.00 | 0.48 | 0.51 | 0.44 |
| L4 | 0.34 | 0.48 | 1.00 | 0.49 | 0.46 |
| L5 | 0.34 | 0.51 | 0.49 | 1.00 | 0.54 |
| L6 | 0.31 | 0.44 | 0.46 | 0.54 | 1.00 |

Correlations between layers were positive (0.31–0.54) and highest between the adjacent deep layers L5 and L6. This is compatible with a treatment effect that spans layers, but it is equally compatible with variation shared between layers because all layers come from the same four sections; the design cannot separate the two.

Among genes that were concordant and reached P < 0.05 in four or five layers (mean CPM ≥ 20, not flagged), the largest decreases were seen for *Lars2* (mean −2.09 over five layers), *Cdr1os* (−1.00), *Stum* (−0.87), *Agap2* (−0.85), *Cdk5r2* (−0.78), and *Ddn* (−0.74), and the largest increases for *Npy* (+1.07), *Gng11* (+0.75), *Enpp2* (+0.67), and *Plp1* (+0.59) (`data/processed/summary/T6_pan_layer_genes.csv`). *Lars2* decreased by almost the same amount in all five layers (−1.98 to −2.28; all concordant, P 0.01–0.04); a large change that does not vary with layer may reflect a section-level effect rather than layer-specific biology, although we did not test this.

### 2.5 Effect size relative to between-section variability

**Table 8. Noise benchmark.**

| Layer | SD, Ctrl1 − Ctrl2 | SD, PTX1 − PTX2 | SD, PTX − Ctrl (observed) | Expected SD without treatment effect | Observed / expected |
|---|---|---|---|---|---|
| L1 | 0.677 | 0.505 | 0.438 | 0.422 | 1.04 |
| L2/3 | 0.445 | 0.269 | 0.292 | 0.260 | 1.12 |
| L4 | 0.483 | 0.311 | 0.312 | 0.287 | 1.09 |
| L5 | 0.403 | 0.253 | 0.289 | 0.238 | 1.21 |
| L6 | 0.395 | 0.276 | 0.281 | 0.241 | 1.17 |

**The spread of the PTX-versus-Ctrl log2FC (SD 0.28–0.44) was only 1.04–1.21 times the spread expected with no treatment effect.** The difference between the two control sections (SD 0.40–0.68) was larger than the PTX − Ctrl contrast in every layer. Thus, in this dataset, between-section variation is as large as or larger than the treatment effect. Only L5 (1.21) and L6 (1.17) showed a modest excess, which agrees with the larger number of nominally significant genes in these layers (Table 4), but the excess (about 20%) is small.

---

## 3. Discussion

**Summary of findings.** In this re-analysis of public Visium data from paclitaxel-treated mice six months after exposure, no individual gene survived multiple-testing correction in a cortical layer, apart from signals that most likely originate outside the cortex. At the level of gene panels, however, we observed lower expression of an activity-regulated gene subset and of synaptic genes, and higher expression of OXPHOS and myelin genes, in the same direction across all five layers. In L5 and L6 the number of nominally significant genes was about twice the chance expectation, whereas L1 showed no excess. Overall, the treatment-related shift in the log2FC distribution exceeded the between-section noise by only about 4–21%.

**Relation to CIPN.** Cognitive impairment is a recognised sequela of cancer and its treatment [15], and paclitaxel is a well-known cause of CIPN [16], but the dataset analysed here was generated to study cognitive impairment. No peripheral neuropathy or pain phenotype is reported for these animals, so our results cannot be taken as the cortical correlate of CIPN. In rodents, glutamatergic neurons in layer II/III of the medial prefrontal cortex have been implicated in paclitaxel-induced neuropathic pain and anxiety [17]. Our finding that nominal signals were present in L2/3 and in the deep layers, but not in L1, may be of interest in this context; however, the coronal sections analysed here were not selected to contain the prefrontal cortex, their cortical areas were not annotated, and the present data cannot address pain circuitry.

**Possible biological interpretation (hypothesis only).** *Npas4* is an activity-regulated transcription factor that controls inhibitory synapse development and excitatory–inhibitory balance in a cell-type-specific manner [18,19]. Its lower expression in all five layers, together with lower expression of other synaptic genes, would be compatible with reduced chronic neuronal activity or altered synaptic maturation after paclitaxel. Several of the most consistent decreases (*Ddn*, *Nptxr*, *Camk2d*, *Syngap1*) concern synaptic function. *Nptxr* encodes the neuronal pentraxin receptor, and pentraxins regulate excitatory synapses onto parvalbumin-expressing interneurons [20,21]; the increase of *Pvalb* in the deeper layers is noteworthy in this respect, but it rests on low expression and a small sample, and we could not determine whether it reflects more interneurons, higher expression per cell, or a section-level difference. The consistent increase of myelin-gene expression, which was largest in L6, resembles the persistent glial dysregulation, including the oligodendrocyte lineage, that has been described in a methotrexate model of chemotherapy-related cognitive impairment [22]. In our data, however, this change is also the one most vulnerable to artefacts from the proximity of L6 to the white matter. We emphasise that all of these interpretations are speculative and cannot be tested with n = 2.

**Senescence, the original hypothesis, could not be assessed.** The study that produced the data focused on senescence, in particular *Cdkn2a* [2]. In the pseudobulk profiles of this analysis, *Cdkn2a* and inflammatory genes such as *Tnf*, *Il1b*, *Il6*, *Ccl2*, *Lcn2*, and *Gdf15* were expressed below the threshold and could not be tested, and the senescence/stress and glia/inflammation panels that could be tested showed no consistent change. Absence of a detectable change in these genes in Visium data is not evidence of absence, because capture efficiency for low-abundance transcripts is limited.

**Limitations.**

1. *Model.* The model is chemobrain rather than CIPN, and sections were collected six months after treatment, which differs from an acute CIPN setting.
2. *Sample size and statistics.* With n = 2 per group, within-group variance estimates are unstable (2 degrees of freedom; the prior degrees of freedom was fixed). Calibration of the P values was not verified, so the comparison with chance expectations should be read qualitatively.
3. *Anatomy.* Sections differ in bregma level and cortical area, and the estimated cortical thickness was short in three sections, which can affect layer proportions.
4. *Layer definition.* Layers were assigned by a rule-based depth model. The L4 boundaries were tuned using marker expression from the same data, and L5 markers peaked near the L5/L6 boundary, so this boundary is uncertain. We did not perform a sensitivity analysis shifting the layer boundaries (for example by ±0.05).
5. *Normalisation.* CPM normalisation is compositional, and trimmed-mean-type size factors [23] were not applied; this may contribute to the upward skew of the nominally significant genes. Total UMI per spot differed about twofold between sections (median 7.3 k to 15.4 k).
6. *Cell composition.* Visium spots (55 µm) contain several cells and mix signals from neighbouring layers; changes in cell composition cannot be distinguished from changes in expression per cell. Reference-based deconvolution, such as RCTD [24] or cell2location [25], was not performed.
7. *Untested genes.* Genes central to the original hypothesis (senescence and inflammation) were below the expression threshold.
8. *Contamination.* Blood, choroid plexus, and habenular signals entered the mask and produced the only FDR-significant results; a more conservative mask could change the picture.

**Future work.** The most informative next steps are (i) deconvolution using a single-cell reference, such as the single-cell data of the same study, (ii) a sensitivity analysis of the layer boundaries, (iii) comparison with histology-based manual annotation, and (iv) replication in a dataset with more animals per group, ideally from a model with a verified peripheral neuropathy phenotype.

---

## References

1. Csiszar A, Ungvari Z, Patai R, Gautam T, Kiss T. Accelerated cerebromicrovascular senescence contributes to cognitive decline in a mouse model of paclitaxel (Taxol)-induced chemobrain [Spatial Transcriptomics] [Internet]. Bethesda (MD): NCBI Gene Expression Omnibus; 2026 [cited 2026 Dec 3]. Accession No.: GSE325554. Available from: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554
2. Ahire C, Nyul-Toth A, DelFavero J, Gulej R, Faakye JA, Tarantini S, et al. Accelerated cerebromicrovascular senescence contributes to cognitive decline in a mouse model of paclitaxel (Taxol)-induced chemobrain. Aging Cell. 2023;22(7):e13832. doi:10.1111/acel.13832
3. Demaria M, Ohtani N, Youssef SA, Rodier F, Toussaint W, Mitchell JR, et al. An essential role for senescent cells in optimal wound healing through secretion of PDGF-AA. Dev Cell. 2014;31(6):722-33. doi:10.1016/j.devcel.2014.11.012
4. Ståhl PL, Salmén F, Vickovic S, Lundmark A, Navarro JF, Magnusson J, et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. Science. 2016;353(6294):78-82. doi:10.1126/science.aaf2403
5. Wang Q, Ding SL, Li Y, Royall J, Feng D, Lesnar P, et al. The Allen Mouse Brain Common Coordinate Framework: a 3D reference atlas. Cell. 2020;181(4):936-53.e20. doi:10.1016/j.cell.2020.04.007
6. Tasic B, Yao Z, Graybuck LT, Smith KA, Nguyen TN, Bertagnolli D, et al. Shared and distinct transcriptomic cell types across neocortical areas. Nature. 2018;563(7729):72-8. doi:10.1038/s41586-018-0654-5
7. Squair JW, Gautier M, Kathe C, Anderson MA, James ND, Hutson TH, et al. Confronting false discoveries in single-cell differential expression. Nat Commun. 2021;12(1):5692. doi:10.1038/s41467-021-25960-2
8. Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. Nat Commun. 2021;12(1):738. doi:10.1038/s41467-021-21038-1
9. Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol. 2004;3:Article3. doi:10.2202/1544-6115.1027
10. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x
11. Seabold S, Perktold J. Statsmodels: econometric and statistical modeling with Python. In: Proceedings of the 9th Python in Science Conference; 2010. p. 92-6. doi:10.25080/Majora-92bf1922-011
12. Harris CR, Millman KJ, van der Walt SJ, Gommers R, Virtanen P, Cournapeau D, et al. Array programming with NumPy. Nature. 2020;585(7825):357-62. doi:10.1038/s41586-020-2649-2
13. Virtanen P, Gommers R, Oliphant TE, Haberland M, Reddy T, Cournapeau D, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat Methods. 2020;17(3):261-72. doi:10.1038/s41592-019-0686-2
14. Hunter JD. Matplotlib: a 2D graphics environment. Comput Sci Eng. 2007;9(3):90-5. doi:10.1109/MCSE.2007.55
15. Wefel JS, Kesler SR, Noll KR, Schagen SB. Clinical characteristics, pathophysiology, and management of noncentral nervous system cancer-related cognitive impairment in adults. CA Cancer J Clin. 2015;65(2):123-38. doi:10.3322/caac.21258
16. Colvin LA. Chemotherapy-induced peripheral neuropathy: where are we now? Pain. 2019;160 Suppl 1:S1-10. doi:10.1097/j.pain.0000000000001540
17. Cao J, Liu X, Liu JX, Zhao S, Guo YX, Wang GY, et al. Inhibition of glutamatergic neurons in layer II/III of the medial prefrontal cortex alleviates paclitaxel-induced neuropathic pain and anxiety. Eur J Pharmacol. 2022;936:175351. doi:10.1016/j.ejphar.2022.175351
18. Lin Y, Bloodgood BL, Hauser JL, Lapan AD, Koon AC, Kim TK, et al. Activity-dependent regulation of inhibitory synapse development by Npas4. Nature. 2008;455(7217):1198-204. doi:10.1038/nature07319
19. Spiegel I, Mardinly AR, Gabel HW, Bazinet JE, Couch CH, Tzeng CP, et al. Npas4 regulates excitatory-inhibitory balance within neural circuits through cell-type-specific gene programs. Cell. 2014;157(5):1216-29. doi:10.1016/j.cell.2014.03.058
20. Chang MC, Park JM, Pelkey KA, Grabenstatter HL, Xu D, Linden DJ, et al. Narp regulates homeostatic scaling of excitatory synapses on parvalbumin-expressing interneurons. Nat Neurosci. 2010;13(9):1090-7. doi:10.1038/nn.2621
21. Pelkey KA, Barksdale E, Craig MT, Yuan X, Sukumaran M, Vargish GA, et al. Pentraxins coordinate excitatory synapse maturation and circuit integration of parvalbumin interneurons. Neuron. 2015;85(6):1257-72. doi:10.1016/j.neuron.2015.02.020
22. Gibson EM, Nagaraja S, Ocampo A, Tam LT, Wood LS, Pallegar PN, et al. Methotrexate chemotherapy induces persistent tri-glial dysregulation that underlies chemotherapy-related cognitive impairment. Cell. 2019;176(1-2):43-55.e13. doi:10.1016/j.cell.2018.10.049
23. Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biol. 2010;11(3):R25. doi:10.1186/gb-2010-11-3-r25
24. Cable DM, Murray E, Zou LS, Goeva A, Macosko EZ, Chen F, et al. Robust decomposition of cell type mixtures in spatial transcriptomics. Nat Biotechnol. 2022;40(4):517-26. doi:10.1038/s41587-021-00830-w
25. Kleshchevnikov V, Shmatko A, Dann E, Aivazidis A, King HW, Li T, et al. Cell2location maps fine-grained cell types in spatial transcriptomics. Nat Biotechnol. 2022;40(5):661-71. doi:10.1038/s41587-021-01139-4
