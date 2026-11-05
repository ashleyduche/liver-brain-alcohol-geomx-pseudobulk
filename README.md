# Pseudobulk Analysis of Alcohol Effects in Liver and Brain GeoMx Data

This repository runs a pseudobulk differential gene expression analysis of GeoMx spatial transcriptomics counts, comparing alcohol-treated and control mice within each tissue region. In each region, the ROIs from each mouse are summed into a single pseudobulk sample, which gives two alcohol-treated and two control pseudobulk samples per region. After quality control of the ROIs, mice, and genes, DESeq2 tests each region separately for genes that differ between the alcohol-treated and control pseudobulk samples. The DEGs from each region are then compared with the DEG lists reported in the publication "Hepatic and Brain Spatial Gene Expression Changes in Intragastric Alcohol Fed APP/PS1 Alzheimer's Disease Mouse Model."

The DEGs use the same cutoffs as the published analysis, an adjusted p-value ≤ 0.01 and an |log2 fold change| > 0.32.

The published NanoString GeoMx Whole Transcriptome Atlas counts can be accessed from GEO [GSE324193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324193). The study includes four APP/PS1 mice, with two chronically fed alcohol for 5 weeks (6868,6870) and two control mice (6876,6880). Each mouse contributes two to four ROIs to each of six regions. These are the plaque-bearing and plaque-free cortex, the plaque-bearing and plaque-free hippocampus, and the periportal and perivenous liver.

> **This is an exploratory analysis.** Each group has only two mice. Due to having less than three samples per group, this analysis is considered underpowered, so the genes found here are best treated as candidates for further validation.

## Why Pseudobulk

ROIs taken from the same mouse tend to be more similar to each other than to ROIs from other mice, so they are not independent samples. Treating each ROI as its own sample counts the same mouse several times, which is called pseudoreplication and can make p-values smaller than they should be. Summing the raw counts of the ROIs from each mouse makes the mouse the sample. The test then compares the two alcohol-treated mice with the two control mice, so a gene is only significant when its change is consistent across mice.

## Steps

Each step is its own script in `R/`, and `run_pipeline.R` runs them in order.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_read_data.R` | Reads the GEO metadata and raw counts and checks that the counts are raw integers |
| 2 | `02_roi_qc.R` | Checks the library size and signal over background of every ROI |
| 3 | `03_make_pseudobulk.R` | Sums the raw counts of the ROIs from each mouse |
| 4 | `04_sample_qc.R` | Checks the four mice in each ROI type with PCA and sample correlation |
| 5 | `05_gene_filter.R` | Checks zero counts and removes genes at or below the LOQ |
| 6 | `06_deseq2_test.R` | Tests alcohol against control with DESeq2 and checks the model |
| 7 | `07_compare_paper_lists.R` | Compares the pseudobulk DEGs with the published DEG lists |
| 8 | `08_publication_figures.R` | Draws the main comparison figures |

**Step 1.** The metadata sheet starts with notes, so the script finds the `*library name` header row and reads the table from there. The mouse ID is part of every sample name, and the script pulls it out. The `NegProbe-WTX` row measures background rather than a gene, so it is set aside. DESeq2 needs raw integer counts, and the script stops if any count is not a whole number.

**Step 2.** GeoMx measures background with negative control probes, which target sequences that are not present in the mouse genome. Any counts they collect come from nonspecific binding, so the `NegProbe-WTX` count of an ROI is its background. In GeoMx analysis this background sets the limit of quantification (LOQ), the count a gene must exceed to be distinguished from noise. Each ROI's library size and upper quartile (Q3) count are compared with its LOQ. An ROI is removed only if its Q3 count is not above its LOQ, which would be a technical failure. ROIs that are more than 3 robust z-scores from the others of their type are flagged for a closer look but kept.

**Step 3.** For each ROI type, the raw counts of the ROIs from each mouse are added together, which gives four samples per ROI type. Counts are summed rather than averaged, as recommended for pseudobulk. The negative probe counts are summed the same way, which gives each mouse its own LOQ for that ROI type.

**Step 4.** The four mice in each ROI type are transformed with `rlog(blind = TRUE)`, the transform recommended for small designs. The script draws a PCA of the 500 most variable genes and computes the Pearson correlation between mice. A pair of mice is flagged if their correlation is below 0.8. With two mice per group, a mouse is not removed on these plots alone.

**Step 5.** The script first counts zero counts per gene. It then keeps a gene when its summed count is above the mouse's summed LOQ in at least 2 mice, which is the size of the smallest group.

**Step 6.** DESeq2 fits a model with group as its only term, using its default median-of-ratios normalization and the Wald test. `results()` is run with `alpha = 0.01` so that DESeq2's independent filtering is tuned to the same cutoff used to call DEGs. A DEG has an adjusted p-value of at most 0.01 and an absolute log2 fold change above 0.32. Shrunken fold changes from `lfcShrink(type = "apeglm")` are saved for the MA plots and for ranking, while DEGs use the unshrunken fold change to match the published cutoff. The script saves a p-value histogram, a dispersion plot, an MA plot, and a volcano plot for every ROI type.

**Step 7.** For every gene in the published list or the pseudobulk list, the script records both fold changes, both adjusted p-values, and the reason a published DEG is not a pseudobulk DEG.

## Quality Control

**ROIs.** All 72 ROIs passed, and none were removed. Every ROI's Q3 count is above its LOQ. The Q3 count is about 3 times the LOQ in the liver ROIs and only 1.3 to 1.5 times the LOQ in the brain ROIs, so the brain data are closer to the noise floor. Eleven ROIs were flagged for an unusual library size or Q3 to LOQ ratio. Six of them are brain ROIs from mouse 6870, which has smaller libraries in every brain ROI type. This is a difference across the whole mouse rather than a single failed ROI, and DESeq2's size factors correct for it, so these ROIs were kept.

**Mice.** The four mice in each ROI type correlate with each other at 0.974 or higher, well above the 0.8 warning level, so no mouse looks like a failed sample. In the plaque-bearing hippocampus, the alcohol and control mice separate on the first principal component. In the other ROI types the groups do not separate as cleanly, and mouse 6868 often sits apart from the other three.

**Gene filter.** Bulk RNA-seq analyses commonly remove genes with many zero counts, or genes with fewer than 10 counts in most samples, because such genes are expressed too lowly to test reliably. Both rules assume that a gene that is not expressed has a count near 0, which is not true for GeoMx data. GeoMx measures RNA with probes that hybridize to the tissue, and every probe also binds a small amount of RNA nonspecifically. As a result, every gene collects background counts, even where it is not expressed. In these data no gene has a zero count in any ROI, and after the ROIs are summed every gene has more than 20 counts in every mouse. Both rules would therefore keep every gene, including genes whose counts are only background.

GeoMx analysis handles this with the limit of quantification (LOQ). The LOQ is the count a gene must exceed before its signal can be distinguished from background. It is estimated from the negative control probes, which target sequences that are not in the mouse genome, so their counts measure nonspecific binding alone. The GEO counts include one summarized negative probe count per ROI, and each mouse's LOQ for a region is the sum of these counts across its ROIs in that region. A gene was kept when its count was above the LOQ in at least 2 mice, which is the size of the smallest group.

| ROI type | Genes | Kept | Removed |
|---|---|---|---|
| Plaque-bearing cortex | 19962 | 12464 | 7498 |
| Plaque-free cortex | 19962 | 16272 | 3690 |
| Plaque-bearing hippocampus | 19962 | 13555 | 6407 |
| Plaque-free hippocampus | 19962 | 12707 | 7255 |
| Periportal liver | 19962 | 16784 | 3178 |
| Perivenous liver | 19962 | 15434 | 4528 |

Removing genes at or below the LOQ also reduces the number of tests that the multiple testing correction must account for. Compared with a run on all genes, the filter gave more small p-values in every ROI type, more DEGs in the cortex and the liver, and about the same number of DEGs in the plaque-bearing hippocampus.

**Model checks.** If no gene were truly changed, the p-values would follow a uniform distribution between 0 and 1, and their histogram would be flat. Genes that are truly changed add an excess of p-values near 0. The plaque-bearing hippocampus shows this expected pattern, with a strong excess near 0 above an otherwise flat distribution. In the other ROI types the distribution is skewed toward 1, with a small excess near 0 in the perivenous liver. A skew toward 1 means the test is conservative. With only two mice per group, DESeq2 has little information to estimate each gene's variability, so the test has low power and few genes reach significance. This pattern points to low power rather than to inflated false positives.

The dispersion plots show that the gene-wise variability estimates follow the fitted mean-dispersion trend that DESeq2 uses to share information across genes. The MA plots are centered on a log2 fold change of 0, which shows that the median-of-ratios normalization did not shift the fold changes up or down.

## Results

The table below gives the number of pseudobulk DEGs in each ROI type.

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

**In plain terms.** Each bar in Figure 5 is one of the published DEG lists. Purple genes were also found by the pseudobulk analysis. Dark gray genes changed in the same direction but did not reach the cutoff with only four mice. Light gray genes also changed in the same direction, but DESeq2 set them aside before adjusting the p-values, so they never got an adjusted p-value. The orange number counts genes that the pseudobulk analysis found but that are not on the published list.

**Plaque-bearing hippocampus.** The pseudobulk analysis finds 69 of the 97 published DEGs and 640 more. Both alcohol mice change in the same direction for hundreds of genes, so combining the ROIs from each mouse gives a strong signal.

**Liver.** The pseudobulk analysis finds 11 of the 189 periportal DEGs and 26 of the 802 perivenous DEGs. Every periportal pseudobulk DEG is a published DEG, and all but 1 perivenous pseudobulk DEG is a published DEG. The other published liver DEGs did not reach the cutoff. Many of them change strongly in one alcohol mouse and only slightly in the other, especially in the perivenous liver where mouse 6868 drives much of the change.

**Direction and size.** Every published DEG that was tested changes in the same direction in the pseudobulk analysis, and the fold changes from the two analyses have a correlation of 0.999 or higher in all three ROI types. The two analyses agree on what alcohol does to these genes. They differ in how sure they can be, because four mice give less evidence than many ROIs. Only 1 published DEG, in the perivenous liver, was removed by the LOQ filter.

## Figures

The figures are saved as PDF files for a journal and as 300 dpi PNG files for viewing. Their widths match journal columns, with 3.5 inches for one column and 7 inches for two. The heatmaps are drawn with ComplexHeatmap, where red means higher and blue means lower.

| Figure | What it shows |
|---|---|
| `fig1_deg_overlap` | Genes found in both lists, the published list only, and the pseudobulk list only |
| `fig2_paper_degs_effect_and_significance` | The fold change and significance of each published DEG in both analyses |
| `fig3_log2FC_heatmaps` | Fold changes from both analyses for every gene in either list |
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

In Figure 3, a gray cell in the published column means the gene is not in the published list.

## Running the Pipeline

Clone the repository and install the packages. The analysis was run with R 4.3.3, DESeq2 1.42.1, apeglm, and ComplexHeatmap 2.18.0.

```bash
git clone https://github.com/ashleyduche/liver-brain-alcohol-geomx-pseudobulk.git
cd liver-brain-alcohol-geomx-pseudobulk
```

```bash
Rscript -e 'install.packages(c("tidyverse", "readxl", "yaml", "circlize", "BiocManager"), repos = "https://cloud.r-project.org"); BiocManager::install(c("DESeq2", "apeglm", "ComplexHeatmap"), update = FALSE, ask = FALSE)'
```

Then run the whole pipeline from the project folder.

```bash
Rscript run_pipeline.R
```

The settings live in `config.yml`. They include the data paths, the QC thresholds, the LOQ filter, the adjusted p-value and fold change cutoffs, and the ROI types. The outputs are saved in `results/`.

The published DEG lists are saved in `data/published_deg_lists/`, with one file per ROI type. Each file has the gene, its log2 fold change, and its adjusted p-value from the published analysis.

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

The [original analysis](https://github.com/ashleyduche/liver-brain-alcohol-dge-pipeline) produced the published DEG lists. The [animal-aware analysis](https://github.com/ashleyduche/liver-brain-alcohol-geomx-animal-aware) runs a pseudobulk model alongside two ROI-level models and adds a label-swap check and a filter check.

## References

Crowell HL, Soneson C, Germain PL, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. *Nature Communications*. 2020.

Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. *Bioinformatics*. 2016.

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014.

Squair JW, Gautier M, Kathe C, et al. Confronting false discoveries in single-cell differential expression. *Nature Communications*. 2021.

Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics*. 2019.
