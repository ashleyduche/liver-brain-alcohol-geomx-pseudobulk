# Pseudobulk Analysis of Alcohol Effects in Liver and Brain GeoMx Data

This repository runs a pseudobulk differential gene expression analysis of GeoMx spatial transcriptomics counts, comparing alcohol-treated and control mice within each tissue region. The resulting DEGs are compared with the DEG lists reported in the publication "Hepatic and Brain Spatial Gene Expression Changes in Intragastric Alcohol Fed APP/PS1 Alzheimer's Disease Mouse Model."

- **Pseudobulk samples.** In each region, the ROIs from each mouse are summed into one sample, which gives two alcohol-treated and two control samples per region.
- **Test.** After QC of the ROIs, mice, and genes, DESeq2 tests each region separately.
- **Cutoffs.** DEGs use the same cutoffs as the published analysis, an adjusted p-value ≤ 0.01 and an |log2 fold change| > 0.32.

## Data

- **Source.** NanoString GeoMx Whole Transcriptome Atlas counts from GEO [GSE324193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324193).
- **Mice.** Four APP/PS1 mice, two chronically fed alcohol for 5 weeks (6868, 6870) and two controls (6876, 6880).
- **Regions.** ROIs were collected from six regions in each mouse: the plaque-bearing and plaque-free cortex, the plaque-bearing and plaque-free hippocampus, and the periportal and perivenous liver.

> **This is an exploratory analysis.** Each group has only two mice. With fewer than three samples per group, the analysis is underpowered, so the genes found here require further validation.

## Why Pseudobulk

- ROIs from the same mouse share correlated gene expression, which DESeq2 does not account for when they are treated as independent samples.
- Treating them as independent introduces pseudoreplication, which inflates significance and produces artificially small p-values.
- Summing raw counts across each mouse's ROIs makes the mouse the biological replicate, so differential expression is assessed across animals rather than ROIs.

## Steps

Each step is its own script in `R/`, and `run_pipeline.R` runs them in order.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_read_data.R` | Loads the GEO metadata and raw counts |
| 2 | `02_roi_qc.R` | Checks each ROI’s total counts and whether its gene signal (Q3) is above its LOQ |
| 3 | `03_make_pseudobulk.R` | Sums raw counts of ROIs from each mouse |
| 4 | `04_sample_qc.R` | Checks each tissue-specific ROI type across all mice using PCA and sample correlation |
| 5 | `05_gene_filter.R` | Removes genes that are not above the LOQ in ≥2 mice |
| 6 | `06_deseq2_test.R` | Compares control and alcohol-treated samples using DESeq2 and checks the model fit |
| 7 | `07_compare_paper_lists.R` | Compares pseudobulk DEGs with the published DEG lists |
| 8 | `08_publication_figures.R` | Draws the main comparison figures |

**Step 1. Read data**
- Finds the metadata header row and extracts the mouse ID from each sample name.
- Removes the `NegProbe-WTX` row from the gene counts and keeps it for calculating the LOQ.

**Step 2. ROI QC**
- The negative control probes (NegProbe-WTX) measure nonspecific binding and set each ROI’s limit of quantification (LOQ).
- ROIs are removed if their upper quartile (Q3) count does not exceed the LOQ, which indicates poor signal.
- ROIs whose library size or Q3 to LOQ ratio is more than 3 robust z-scores from other ROIs of the same type are flagged but kept.

**Step 3. Pseudobulk**
- Raw counts are summed, not averaged, across each mouse’s ROIs, giving four samples per ROI type.
- Negative probe counts are summed the same way to give each mouse its own LOQ per ROI type.

**Step 4. Sample QC**
- Counts are transformed with `rlog(blind = TRUE)`, the transform recommended for small designs.
- PCA uses the 500 most variable genes, and a pair of mice is flagged if their Pearson correlation is below 0.8.
- With two mice per group, no mouse is removed on these plots alone.

**Step 5. Gene filter**
- Genes are removed if their summed counts are not above background noise (LOQ) in at least 2 mice.

**Step 6. DESeq2**
- The model has group as its only term, with median-of-ratios normalization and the Wald test.
- `results()` uses `alpha = 0.01` so independent filtering is tuned to the DEG cutoff.
- DEGs use the unshrunken fold change to match the published cutoff. Shrunken fold changes from `lfcShrink(type = "apeglm")` are used for MA plots and ranking.
- A p-value histogram, dispersion plot, MA plot, and volcano plot are saved for every ROI type.

**Step 7. Comparison**
- Records the log2 fold changes and adjusted p-values from both analyses for every gene in either list.

## Quality Control

**ROIs**
- All 72 ROIs passed, and every ROI's Q3 count is above its LOQ.
- Q3 is about 3 times the LOQ in the liver but only 1.3 to 1.5 times the LOQ in the brain, so the brain data are closer to the noise floor.
- Eleven ROIs were flagged for an unusual library size or Q3 to LOQ ratio. Six are brain ROIs from mouse 6870, which has smaller libraries in every brain ROI type.
- This is a difference across the whole mouse rather than a failed ROI. DESeq2's size factors correct for it, so these ROIs were kept.

**Mice**
- The four mice in each ROI type correlate highly (Pearson r ≥ 0.974), so no sample failed.
- In the plaque-bearing hippocampus, alcohol and control mice separate on the first principal component.
- In the other ROI types, the groups separate less cleanly, and mouse 6868 often sits apart from the other three.

**Gene filter**
- Bulk RNA-seq commonly removes genes with many zeros or fewer than 10 counts in most samples. Both rules assume an unexpressed gene has a count near 0.
- This is not true for GeoMx. Every probe binds some RNA nonspecifically, so every gene collects background counts even where it is not expressed.
- In these data no gene has a zero count in any ROI, and after summing every gene has more than 20 counts in every mouse. Both rules would keep every gene, including genes that are only background.
- The LOQ solves this. It is the count a gene must exceed before its signal can be distinguished from background.
- The LOQ comes from the negative control probes, which target sequences not in the mouse genome, so their counts measure nonspecific binding alone.
- Each mouse's LOQ for a region is the sum of its ROIs' negative probe counts in that region. A gene is kept when it is above the LOQ in at least 2 mice, the size of the smallest group.

| ROI type | Genes | Kept | Removed |
|---|---|---|---|
| Plaque-bearing cortex | 19962 | 12464 | 7498 |
| Plaque-free cortex | 19962 | 16272 | 3690 |
| Plaque-bearing hippocampus | 19962 | 13555 | 6407 |
| Plaque-free hippocampus | 19962 | 12707 | 7255 |
| Periportal liver | 19962 | 16784 | 3178 |
| Perivenous liver | 19962 | 15434 | 4528 |

- The filter also reduces the number of tests the multiple testing correction must account for.
- Compared with a run on all genes, it gave more small p-values in every ROI type, more DEGs in the cortex and liver, and about the same number in the plaque-bearing hippocampus.

**Model checks**
- If no gene were truly changed, p-values would be uniform between 0 and 1. Truly changed genes add an excess near 0.
- The plaque-bearing hippocampus shows this expected pattern, a strong excess near 0 above a flat distribution.
- The other ROI types are skewed toward 1, with a small excess near 0 in the perivenous liver. A skew toward 1 means the test is conservative.
- With two mice per group, DESeq2 has little information to estimate each gene's variability. This points to low power rather than inflated false positives.
- The gene-wise dispersions follow the fitted mean-dispersion trend, and the MA plots are centered on 0, so normalization did not shift the fold changes.

## Results

| ROI type | Genes tested | Genes with an adjusted p-value | DEGs | Up in alcohol | Down in alcohol |
|---|---|---|---|---|---|
| Plaque-bearing cortex | 12464 | 12464 | 2 | 0 | 2 |
| Plaque-free cortex | 16272 | 16272 | 0 | 0 | 0 |
| Plaque-bearing hippocampus | 13555 | 13555 | 709 | 669 | 40 |
| Plaque-free hippocampus | 12707 | 12707 | 0 | 0 | 0 |
| Periportal liver | 16784 | 10601 | 11 | 4 | 7 |
| Perivenous liver | 15434 | 7056 | 27 | 10 | 17 |

## Comparison With the Published DEG Lists

| ROI type | Published DEGs | Pseudobulk DEGs | In both | Published only | Pseudobulk only |
|---|---|---|---|---|---|
| Plaque-bearing hippocampus | 97 | 709 | 69 | 28 | 640 |
| Periportal liver | 189 | 11 | 11 | 178 | 0 |
| Perivenous liver | 802 | 27 | 26 | 776 | 1 |

![What the pseudobulk analysis found for the published DEGs](results/figures/fig5_published_degs_in_pseudobulk.png)

**Reading Figure 5.** Each bar is one published DEG list.
- **Purple** genes were also found by the pseudobulk analysis.
- **Dark gray** genes changed in the same direction but did not reach the cutoff with only four mice.
- **Light gray** genes changed in the same direction, but DESeq2 set them aside before adjusting the p-values, so they have no adjusted p-value.
- **The orange number** counts genes found by the pseudobulk analysis that are not on the published list.

**Plaque-bearing hippocampus**
- The pseudobulk analysis finds 69 of the 97 published DEGs and 640 more.
- Both alcohol mice change in the same direction for hundreds of genes, so combining each mouse's ROIs gives a strong signal.

**Liver**
- The pseudobulk analysis finds 11 of the 189 periportal DEGs and 26 of the 802 perivenous DEGs.
- Every periportal pseudobulk DEG and all but 1 perivenous pseudobulk DEG are published DEGs.
- Many of the other published liver DEGs change strongly in one alcohol mouse and only slightly in the other, especially in the perivenous liver where mouse 6868 drives much of the change.

**Direction and size**
- Every published DEG that was tested changes in the same direction in the pseudobulk analysis.
- Fold changes from the two analyses correlate at 0.999 or higher in all three ROI types.
- The analyses agree on what alcohol does to these genes but differ in certainty, because four mice give less evidence than many ROIs.
- Only 1 published DEG, in the perivenous liver, was removed by the LOQ filter.

## Figures

- Saved as PDF files for a journal and as 300 dpi PNG files for viewing.
- Widths match journal columns, 3.5 inches for one column and 7 inches for two.
- Heatmaps are drawn with ComplexHeatmap, where red means higher and blue means lower.

| Figure | What it shows |
|---|---|
| `fig1_deg_overlap` | Genes found in both lists, the published list only, and the pseudobulk list only |
| `fig2_paper_degs_effect_and_significance` | The fold change and significance of each published DEG in both analyses |
| `fig3_log2FC_heatmaps` | Fold changes from both analyses for every gene in either list. A gray cell in the published column means the gene is not in the published list |
| `fig4_pseudobulk_expression_heatmaps` | rlog expression of the same genes in each mouse, scaled per gene |
| `fig5_published_degs_in_pseudobulk` | What the pseudobulk analysis found for every published DEG |

The supplementary figures in `results/figures/supplementary/` show the QC and model checks.

| Figure | What it shows |
|---|---|
| `figS1_roi_qc` | Library size per ROI and Q3 count against the LOQ |
| `figS2_sample_pca` | PCA of the four mice in each ROI type |
| `figS3_sample_correlation` | Correlation between mice in each ROI type |
| `figS4_gene_filter` | Gene counts relative to the LOQ and genes kept by the filter |
| `figS5_pvalue_histograms` | DESeq2 p-value histograms |
| `figS6_dispersion` | DESeq2 dispersion estimates |
| `figS7_MA_plots` | Shrunken fold change against mean count |
| `figS8_volcano_plots` | Fold change against adjusted p-value, with DEGs in red and blue |

## Running the Pipeline

The analysis was run with R 4.3.3, DESeq2 1.42.1, apeglm, and ComplexHeatmap 2.18.0.

```bash
git clone https://github.com/ashleyduche/liver-brain-alcohol-geomx-pseudobulk.git
cd liver-brain-alcohol-geomx-pseudobulk
```

```bash
Rscript -e 'install.packages(c("tidyverse", "readxl", "yaml", "circlize", "BiocManager"), repos = "https://cloud.r-project.org"); BiocManager::install(c("DESeq2", "apeglm", "ComplexHeatmap"), update = FALSE, ask = FALSE)'
```

```bash
Rscript run_pipeline.R
```

- **Settings** live in `config.yml`, including data paths, QC thresholds, the LOQ filter, the DEG cutoffs, and the ROI types.
- **Published DEG lists** are in `data/published_deg_lists/`, one file per ROI type with the gene, log2 fold change, and adjusted p-value.
- **Outputs** are saved in `results/`.

| Folder or file | Contents |
|---|---|
| `qc/` | ROI QC, sample QC, zero count assessment, and gene filter summary tables |
| `pseudobulk_counts/` | Summed counts for each ROI type, with one column per mouse |
| `dge_tables/` | Every tested gene with its log2 fold change, shrunken log2 fold change, p-value, and adjusted p-value |
| `deg_lists/` | The DEGs for each ROI type |
| `deg_summary.csv` | The number of DEGs in each ROI type |
| `comparison/` | Gene-level comparisons with the published lists and an overlap summary |
| `figures/` | The main and supplementary figures |
| `sessionInfo.txt` | R and package versions from the last run |

## Related Repositories

- The [original analysis](https://github.com/ashleyduche/liver-brain-alcohol-dge-pipeline) produced the published DEG lists.
- The [animal-aware analysis](https://github.com/ashleyduche/liver-brain-alcohol-geomx-animal-aware) runs a pseudobulk model alongside two ROI-level models and adds a label-swap check and a filter check.

## References

- Crowell HL, Soneson C, Germain PL, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. *Nature Communications*. 2020.
- Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. *Bioinformatics*. 2016.
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014.
- Squair JW, Gautier M, Kathe C, et al. Confronting false discoveries in single-cell differential expression. *Nature Communications*. 2021.
- Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics*. 2019.
