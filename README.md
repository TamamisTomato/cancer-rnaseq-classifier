# Cancer type classification from RNA-seq, with SHAP marker discovery

Predicting which of five cancers a tumour came from using only its gene expression profile, then explaining **which genes drive each prediction** and checking them against established clinical markers.

**Data:** 801 tumours from The Cancer Genome Atlas (TCGA), 20,531 genes, 5 cancer types.
**Tools:** Python, scikit-learn, XGBoost, SHAP, UMAP, pandas, matplotlib.

---

## Highlights

- **98.8% accuracy on a held-out test set** (159 of 161 patients, macro F1 = 0.989) with XGBoost.
- **The model rediscovered known clinical markers.** The top SHAP genes for each cancer are the markers pathologists stain for: KLK3 (PSA), NKX3-1 and HOXB13 for prostate; NKX2-1 (TTF-1) and surfactant genes for lung; CDH17 for colon; PAX8 and CDH16 for kidney; TRPS1 and GATA3 for breast.
- **Recovered the real gene names** for this dataset, which is usually published with anonymised `gene_XX` columns. The mapping was verified statistically: Spearman r = 0.96 at the correct alignment vs 0.39 when shifted by one gene.
- **Explained both test errors:** two lung tumours that have lost their lung identity (almost no TTF-1).
- **Found the basal-like breast cancer subtype without subtype labels:** UMAP splits breast tumours into two groups, and the smaller one (48 patients) has low ESR1/PGR and high FOXC1/KRT5.

![UMAP of all patients](figures/umap_patients.png)

---

## Data

[UCI: gene expression cancer RNA-Seq](https://archive.ics.uci.edu/dataset/401/gene+expression+cancer+rna+seq), a random extraction from the TCGA Pan-Cancer HiSeq data.

| Cancer type | Code | Patients | Share |
|---|---|---|---|
| Breast invasive carcinoma | BRCA | 300 | 37.5% |
| Kidney renal clear cell carcinoma | KIRC | 146 | 18.2% |
| Lung adenocarcinoma | LUAD | 141 | 17.6% |
| Prostate adenocarcinoma | PRAD | 136 | 17.0% |
| Colon adenocarcinoma | COAD | 78 | 9.7% |

Values are already log2-transformed (range 0 to 20.8). 267 genes are zero in every patient.

---

## Method

1. **Stratified 80/20 split** (640 train / 161 test). The test set was not touched until the final evaluation.
2. **Feature selection:** kept the 2,000 most variable genes, with variance computed on the **training set only** to avoid leakage.
3. **Models**, compared with stratified 5-fold cross-validation on the training set:
   - a dummy baseline (always predicts BRCA)
   - logistic regression (scaler inside the pipeline)
   - Random Forest (`class_weight="balanced"`)
   - XGBoost
4. **One final evaluation** of each model on the test set.
5. **Explainability:** SHAP `TreeExplainer` on XGBoost. Gives the top 10 genes per cancer type by mean |SHAP|, with log2 fold change vs the other four cancers.
6. **Gene name recovery:** see below.
7. **Visualisation:** standardise, PCA to 50 components, then UMAP (visualisation only, not used for training).

---

## Results

### Cross-validation (training set, 5 folds)

| Model | Accuracy | Macro F1 |
|---|---|---|
| Dummy (always BRCA) | 0.375 | 0.109 |
| Logistic regression | 0.998 ± 0.003 | 0.998 ± 0.003 |
| Random Forest | 0.997 ± 0.004 | 0.997 ± 0.003 |
| XGBoost | 0.998 ± 0.003 | 0.999 ± 0.003 |

The three real models are statistically tied, since the differences are smaller than the standard deviations. XGBoost was kept as the main model because SHAP's `TreeExplainer` gives fast, exact explanations for tree models. The dummy row shows why accuracy alone misleads on imbalanced data: 37.5% accuracy, but a macro F1 of only 0.109.

### Held-out test set (XGBoost)

Accuracy **0.988**, macro F1 **0.989**. Scores for all models are in `results/test_results.csv`.

![Confusion matrix](figures/confusion_matrix_xgb.png)

The only errors are 2 lung adenocarcinomas predicted as breast cancer. COAD, the smallest class, was classified perfectly (16/16).

### Top genes per cancer type, checked against the literature

| Cancer | Top SHAP genes | Known role |
|---|---|---|
| PRAD | KLK3, ACPP, HOXB13, KLK4, NKX3-1 | PSA, prostatic acid phosphatase, NKX3.1 and HOXB13: standard prostate-origin stains |
| LUAD | SFTPB, NKX2-1, SFTA3, SFTPA1, SFTPC | TTF-1 and surfactant proteins: lung adenocarcinoma markers |
| COAD | CDH17, CDX1, NOX1 | CDH17 is restricted to intestinal epithelium and is positive in ~96% of colorectal cancers |
| KIRC | FXYD2, CDH16, PAX8 | Kidney-specific genes. PAX8 + CDH16 together are 96.8% specific for renal origin |
| BRCA | TRPS1, GATA3, SCGB2A2 (mammaglobin) | TRPS1 was itself identified as a breast-specific marker by mining TCGA |

![Top SHAP genes](figures/shap_global_top15.png)

Breast cancer is also recognised by what it **lacks**: HNF1B (−8.6 log2FC) and TCF21 (−6.3) are among its top genes and are much lower in breast tumours.

**Interpretation:** these are mainly **tissue-of-origin** genes, not cancer drivers. The model identifies a tumour by the organ it came from, which is what pathologists do with a tumour of unknown origin. Finding cancer drivers would need tumour-vs-normal comparisons (see Limitations).

Full tables: `results/top10_genes_per_class.csv`, `results/marker_validation.csv`. Per-class plots: `figures/shap_beeswarm_*.png`.

### Recovering the gene names

The UCI release replaces gene names with `gene_0` to `gene_20530` but keeps the original column order. All TCGA RNASeqV2 files share one list of 20,531 genes, so the list was taken from a small TCGA cohort file (CHOL, Broad GDAC Firehose).

To verify the alignment, I correlated each gene's mean expression in this dataset with its mean in the CHOL file at different offsets:

| Shift | −2 | −1 | **0** | +1 | +2 |
|---|---|---|---|---|---|
| Spearman r | 0.319 | 0.391 | **0.960** | 0.390 | 0.317 |

Only the correct alignment gives a high correlation. A second check: before mapping, gene IDs that sat next to each other had the same role (gene_9176/9177 both prostate, gene_15895–15898 all lung). They turned out to be gene families with alphabetically adjacent names: KLK3/KLK4 and SFTA3/SFTPA1/SFTPB.

### Error analysis

| | NKX2-1 (TTF-1) | SFTPB | SFTPA1 | TRPS1 | GATA3 | SCGB2A2 |
|---|---|---|---|---|---|---|
| sample_507 (LUAD → BRCA) | 0.5 | 3.2 | 2.1 | 9.0 | 9.2 | 0.5 |
| sample_129 (LUAD → BRCA) | 1.0 | 7.6 | 3.2 | 9.9 | 8.6 | 3.2 |
| median LUAD | 11.5 | 16.7 | 13.3 | 8.3 | 6.2 | 0.0 |
| median BRCA | 0.0 | 0.8 | 0.0 | 13.1 | 13.4 | 10.2 |

Both misclassified lung tumours have almost no TTF-1 and low surfactant genes, so the lung markers the model relies on are missing. Their breast markers are in between the two types. TTF-1-negative lung adenocarcinomas are a known diagnostic difficulty in pathology too.

### Basal-like breast cancer, found without labels

UMAP splits the 300 breast tumours into two clusters. Comparing them (KMeans, k = 2, median log2 expression):

| | ESR1 | PGR | ERBB2 | GATA3 | FOXC1 | KRT5 |
|---|---|---|---|---|---|---|
| Large cluster (252) | 13.2 | 10.2 | 12.9 | 13.6 | 6.8 | 9.4 |
| Small cluster (48) | 6.5 | 4.2 | 11.8 | 9.4 | 11.1 | 12.4 |

The small cluster has about 100× lower oestrogen receptor (ESR1), low progesterone receptor (PGR), similar HER2 (ERBB2) and high basal markers (FOXC1, KRT5). That is the profile of the basal-like / triple-negative subtype.

---

## Limitations

- **The task is easy.** The five cancers come from different organs, so the classes are well separated (see UMAP). Near-perfect accuracy is expected and isn't the main contribution.
- **These are tissue markers, not cancer drivers.** There are no normal-tissue samples, so the genes found separate organs, not cancer from healthy tissue. For example, FXYD2 is high in KIRC vs other cancers but is reported to be downregulated in clear cell RCC vs normal kidney.
- **One small dataset.** 801 samples, one sequencing platform and one TCGA data freeze. There's no external validation cohort.
- **No hyperparameter tuning.** Reasonable defaults were used, because all models were already at ceiling.
- **Error explanations and the BRCA subtype are hypotheses** based on marker genes, not confirmed with clinical or pathology data.

---

## Reproduce

```bash
conda env create -f environment.yml
conda activate cancer-rnaseq
```

1. Download `TCGA-PANCAN-HiSeq-801x20531.tar.gz` from the [UCI page](https://archive.ics.uci.edu/dataset/401/gene+expression+cancer+rna+seq).
2. Extract it into `data/`, so you have `data/TCGA-PANCAN-HiSeq-801x20531/data.csv` and `labels.csv`.
3. Run the notebooks in order. Notebook 03 downloads the TCGA gene list (about 4 MB) automatically.

## Repository structure

```
notebooks/
  01_load_and_explore.ipynb   exploration, stratified split, variance filter
  02_models.ipynb             baselines, Random Forest, XGBoost, CV and test evaluation
  03_explain_shap.ipynb       SHAP, gene name recovery, marker check, UMAP, error analysis
figures/                      all plots used in this README
results/                      CSV tables (scores, top genes, gene name map, analyses)
data/                         not tracked; see "Reproduce"
```

## References

- Dataset: Fiorini, S. (2016). gene expression cancer RNA-Seq. UCI Machine Learning Repository. https://doi.org/10.24432/C5R88H
- Prostate markers: https://doi.org/10.3390/ijms18061151
- Lung markers (TTF-1, surfactant proteins, napsin): https://doi.org/10.1038/sj.bjc.6600879
- CDH17 in colorectal cancer: https://doi.org/10.1038/modpathol.2008.107
- PAX8 and CDH16 in renal tumours: https://doi.org/10.1007/s00428-024-03872-y
- FXYD2 in renal tumours: https://doi.org/10.1038/modpathol.2012.202
- TRPS1 as a breast marker: https://doi.org/10.1038/s41379-020-00692-8

---

*Author: Tamam Alhendi, Big Data Analysis, Astana IT University*
