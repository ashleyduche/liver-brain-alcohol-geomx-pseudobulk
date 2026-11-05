# Pseudobulk Analysis of Alcohol Effects in Liver and Brain GeoMx Data

This repository runs one analysis, step by step. It sums the GeoMx ROIs from each mouse into a single pseudobulk sample and tests alcohol against control with DESeq2. It then compares the resulting DEGs with the published DEG lists for the plaque bearing hippocampus, the periportal liver, and the perivenous liver.

The published analysis also used DESeq2. Using the same tool and the same DESeq2 settings here means the main difference between the two analyses is the sample. The published analysis treats each ROI as a sample, and this analysis treats each mouse as a sample. edgeR is run on the same counts as a check.

The data are the published NanoString GeoMx Whole Transcriptome Atlas counts from GEO [GSE324193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324193). The study includes four APP/PS1 mice. Mice 6868 and 6870 were fed alcohol, and mice 6876 and 6880 are controls. Each mouse contributes several ROIs to each of six ROI types across the cortex, the hippocampus, and the liver.

> **This is an exploratory analysis.** Each group has only two animals, so the genes found here are best treated as candidates for further validation.

## Why Pseudobulk

ROIs taken from the same mouse share that mouse's genetics, diet, and handling, so they are not independent of each other. Summing the ROIs from each mouse makes the mouse the sample. The test then compares the two alcohol mice with the two control mice, and the variation between mice sets the p values. This is the approach recommended for spatial and single cell data when several measurements come from each animal.

## Steps

Each step is its own script in `R/`, and `run_pipeline.R` runs them in order.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_read_data.R` | Reads the GEO metadata and raw counts and lines the samples up |
| 2 | `02_roi_qc.R` | Sets each ROI's limit of quantification (LOQ) and removes low quality ROIs |
| 3 | `03_make_pseudobulk.R` | Keeps genes above the LOQ and sums the ROIs of each mouse |
| 4 | `04_deseq2_test.R` | Tests alcohol against control with DESeq2 and saves the DEG lists |
| 5 | `05_compare_paper_lists.R` | Compares the pseudobulk DEGs with the published DEG lists |
| 6 | `06_publication_figures.R` | Draws the comparison figures |
| 7 | `07_edger_check.R` | Runs edgeR on the same pseudobulk counts and compares it with DESeq2 |

**Step 1.** The metadata sheet starts with notes, so the script finds the `*library name` header row and reads the table from there. The mouse ID is part of every sample name, and the script pulls it out with a regular expression.

**Step 2.** GeoMx measures background with negative control probes. The LOQ for each ROI is the larger of 2 and its `NegProbe-WTX` count, so any count above the LOQ is above background. An ROI is removed when fewer than 10% of genes are above its LOQ. No ROIs were removed.

**Step 3.** For each ROI type, a gene is kept when it is above the LOQ in at least 10% of that type's ROIs. The counts of the ROIs from each mouse are then added together, which gives four pseudobulk samples per ROI type. These counts are saved in `results/pseudobulk_counts/`.

**Step 4.** DESeq2 fits a model with group as its only term, using its default median of ratios normalization and the Wald test. The results are taken with `results()` at its default settings, as in the published analysis. DESeq2 then removes low count genes through independent filtering, and those genes keep a p value but get no adjusted p value. A DEG has an adjusted p value of at most 0.01 and an absolute log2 fold change above 0.32, which are the cutoffs used in the published analysis. The variance stabilized expression from `vst()` is saved for the expression heatmaps.

**Step 5.** The published DEG lists in `data/paper_gene_lists/glist_all.xlsx` are compared with the pseudobulk DEGs. For every gene in either list, the script records both fold changes, both adjusted p values, and the reason a published DEG is not a pseudobulk DEG.

**Step 7.** edgeR is run on the same summed counts with upper quartile (Q3) normalization and the quasi likelihood F test using `robust = TRUE`. The same DEG cutoffs are used, so any difference comes from the tool.

## Results

The table below gives the number of pseudobulk DEGs from DESeq2 in each ROI type.

| ROI type | Genes in the model | Genes with an adjusted p value | DEGs | Up in alcohol | Down in alcohol |
|---|---|---|---|---|---|
| Plaque bearing cortex | 15570 | 15570 | 1 | 0 | 1 |
| Plaque free cortex | 18549 | 18549 | 0 | 0 | 0 |
| Plaque bearing hippocampus | 16624 | 14368 | 700 | 668 | 32 |
| Plaque free hippocampus | 17024 | 17024 | 0 | 0 | 0 |
| Periportal liver | 19303 | 11070 | 8 | 2 | 6 |
| Perivenous liver | 18235 | 12578 | 10 | 1 | 9 |

## Comparison With the Published DEG Lists

| ROI type | Published DEGs | Pseudobulk DEGs | In both | Published only | Pseudobulk only |
|---|---|---|---|---|---|
| Plaque bearing hippocampus | 97 | 700 | 66 | 31 | 634 |
| Periportal liver | 189 | 8 | 8 | 181 | 0 |
| Perivenous liver | 802 | 10 | 10 | 792 | 0 |

The two analyses agree on the size and direction of the alcohol effect. Every published DEG was also tested in the pseudobulk model, and every one of them changes in the same direction. The log2 fold changes from the two analyses have a correlation of at least 0.999 in all three ROI types. In both liver ROI types, every pseudobulk DEG is also a published DEG.

The lists differ because of significance rather than effect size. With two mice per group, a gene needs a consistent change in both alcohol mice to pass the adjusted p value cutoff. Of the published only genes, 31 hippocampal, 181 periportal, and 784 perivenous genes were tested and had an adjusted p value above 0.01. The other 8 perivenous genes were removed by DESeq2 independent filtering. No published DEG was removed by the LOQ filter.

In the liver, many published DEGs change strongly in one alcohol mouse and only slightly in the other. This is easiest to see in the perivenous liver, where mouse 6868 drives much of the change. In the plaque bearing hippocampus the opposite happens. Both alcohol mice change in the same direction for hundreds of genes, so combining the ROIs gives a cleaner signal than testing them one at a time. This is why the pseudobulk analysis finds more hippocampal DEGs than the published list.

## DESeq2 Compared With edgeR

Both tools were given the same pseudobulk counts and judged with the same cutoffs.

| ROI type | DESeq2 DEGs | edgeR DEGs | Found by both | Published DEGs found by DESeq2 | Published DEGs found by edgeR |
|---|---|---|---|---|---|
| Plaque bearing cortex | 1 | 1 | 1 | | |
| Plaque bearing hippocampus | 700 | 527 | 460 | 66 of 97 | 66 of 97 |
| Periportal liver | 8 | 7 | 5 | 8 of 189 | 7 of 189 |
| Perivenous liver | 10 | 45 | 7 | 10 of 802 | 44 of 802 |

The plaque free cortex and the plaque free hippocampus have no DEGs with either tool.

The two tools agree on the fold changes, which have a correlation of at least 0.995 in every ROI type. They differ in how small their p values are. In the plaque bearing hippocampus, DESeq2 gives smaller p values than edgeR for most genes and finds 700 DEGs instead of 527. DESeq2's Wald test treats each gene's estimated variability as exact, while edgeR's quasi likelihood test allows for the uncertainty in that estimate, which matters most with two animals per group. In the perivenous liver, edgeR finds more DEGs, and 44 of its 45 are published DEGs.

The choice of tool does not explain the difference from the published lists. Neither tool recovers more than 44 of the 802 published perivenous DEGs or more than 8 of the 189 published periportal DEGs. Each tool finds 66 of the 97 published hippocampal DEGs.

The table `results/edger_check/paper_vs_DESeq2_vs_edgeR.csv` splits every gene by which of the three lists it is in.

## Figures

The figures in `results/figures/` are saved as PDF files for a journal and as 300 dpi PNG files for viewing. Their widths match journal columns, with 3.5 inches for one column and 7 inches for two.

| Figure | What it shows |
|---|---|
| `fig1_deg_overlap` | Genes found in both lists, the published list only, and the pseudobulk list only |
| `fig2_paper_degs_effect_and_significance` | The fold change and significance of each published DEG in both analyses |
| `fig3_log2FC_heatmaps` | Fold changes from both analyses for every gene in either list |
| `fig4_pseudobulk_expression_heatmaps` | Expression of the same genes in each mouse, scaled per gene |
| `fig5_DESeq2_vs_edgeR` | DEGs called by each tool and their p values gene by gene |

The heatmaps are drawn with ComplexHeatmap. Red means higher and blue means lower. In Figure 3, a gray cell in the published column means the gene is not in the published list. In Figure 4, the values are DESeq2 variance stabilized expression scaled across the four mice, so the color shows whether a mouse is above or below that gene's mean.

## Running the Pipeline

Clone the repository and install the packages. The analysis was run with R 4.3.3, DESeq2 1.42.1, edgeR 4.0.16, and ComplexHeatmap 2.18.0.

```bash
git clone https://github.com/ashleyduche/liver-brain-alcohol-geomx-pseudobulk.git
cd liver-brain-alcohol-geomx-pseudobulk
```

```bash
Rscript -e 'install.packages(c("tidyverse", "readxl", "yaml", "circlize", "BiocManager"), repos = "https://cloud.r-project.org"); BiocManager::install(c("DESeq2", "edgeR", "ComplexHeatmap"), update = FALSE, ask = FALSE)'
```

Then run the whole pipeline from the project folder.

```bash
Rscript run_pipeline.R
```

The settings live in `config.yml`. They include the data paths, the LOQ and detection thresholds, the adjusted p value and fold change cutoffs, and the ROI types. The outputs are saved in `results/`.

| Folder or file | Contents |
|---|---|
| `qc/roi_qc.csv` | The LOQ, Q3, and detection rate of each ROI |
| `pseudobulk_counts/` | Summed counts for each ROI type, with one column per mouse |
| `dge_tables/` | Every gene in the DESeq2 model with its log2 fold change, p value, and adjusted p value |
| `deg_lists/` | The DESeq2 DEGs for each ROI type |
| `deg_summary.csv` | The number of DEGs in each ROI type |
| `comparison/` | Gene level comparisons with the published lists and an overlap summary |
| `edger_check/` | edgeR results on the pseudobulk counts and the comparison with DESeq2 and the published lists |
| `figures/` | The publication figures |
| `sessionInfo.txt` | R and package versions from the last run |

## Related Repositories

The [original analysis](https://github.com/ashleyduche/liver-brain-alcohol-dge-pipeline) produced the published DEG lists. The [animal aware analysis](https://github.com/ashleyduche/liver-brain-alcohol-geomx-animal-aware) runs a pseudobulk model alongside two ROI level models and adds a label swap check and a filter check.

## References

Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets. *Nucleic Acids Research*. 2025.

Crowell HL, Soneson C, Germain PL, et al. muscat detects subpopulation specific state transitions from multi sample multi condition single cell transcriptomics data. *Nature Communications*. 2020.

Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. *Bioinformatics*. 2016.

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA seq data with DESeq2. *Genome Biology*. 2014.

Squair JW, Gautier M, Kathe C, et al. Confronting false discoveries in single cell differential expression. *Nature Communications*. 2021.
