# Pseudobulk Analysis of Alcohol Effects in Liver and Brain GeoMx Data

This repository runs one analysis, step by step. It sums the GeoMx ROIs from each mouse into a single pseudobulk sample and tests alcohol against control with edgeR. It then compares the resulting DEGs with the published DEG lists for the plaque bearing hippocampus, the periportal liver, and the perivenous liver.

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
| 4 | `04_edger_test.R` | Tests alcohol against control and saves the DEG lists |
| 5 | `05_compare_paper_lists.R` | Compares the pseudobulk DEGs with the published DEG lists |
| 6 | `06_publication_figures.R` | Draws the comparison figures |
| 7 | `07_deseq2_check.R` | Runs DESeq2 on the same pseudobulk counts and compares it with edgeR |

**Step 1.** The metadata sheet starts with notes, so the script finds the `*library name` header row and reads the table from there. The mouse ID is part of every sample name, and the script pulls it out with a regular expression.

**Step 2.** GeoMx measures background with negative control probes. The LOQ for each ROI is the larger of 2 and its `NegProbe-WTX` count, so any count above the LOQ is above background. An ROI is removed when fewer than 10% of genes are above its LOQ. No ROIs were removed.

**Step 3.** For each ROI type, a gene is kept when it is above the LOQ in at least 10% of that type's ROIs. The counts of the ROIs from each mouse are then added together, which gives four pseudobulk samples per ROI type. These counts are saved in `results/pseudobulk_counts/`.

**Step 4.** edgeR's `filterByExpr` removes genes with too few counts to test, and the samples are normalized with upper quartile (Q3) scaling, the NanoString GeoMx convention. The model has group as its only term and is tested with the edgeR quasi likelihood F test using `robust = TRUE`. A DEG has an FDR of at most 0.01 and an absolute log2 fold change above 0.32, which are the cutoffs used in the original analysis.

**Step 5.** The published DEG lists in `data/paper_gene_lists/glist_all.xlsx` are compared with the pseudobulk DEGs. For every gene in either list, the script records both fold changes, both adjusted p values, and the reason a published DEG is not a pseudobulk DEG.

**Step 7.** DESeq2 is run on the same summed counts with its default settings and the same DEG cutoffs. This checks whether the choice of tool changes the pseudobulk DEGs.

## Results

The table below gives the number of pseudobulk DEGs in each ROI type.

| ROI type | Genes tested | DEGs | Up in alcohol | Down in alcohol |
|---|---|---|---|---|
| Plaque bearing cortex | 15570 | 1 | 0 | 1 |
| Plaque free cortex | 18549 | 0 | 0 | 0 |
| Plaque bearing hippocampus | 16624 | 527 | 460 | 67 |
| Plaque free hippocampus | 17024 | 0 | 0 | 0 |
| Periportal liver | 19303 | 7 | 0 | 7 |
| Perivenous liver | 18235 | 45 | 22 | 23 |

## Comparison With the Published DEG Lists

| ROI type | Published DEGs | Pseudobulk DEGs | In both | Published only | Pseudobulk only |
|---|---|---|---|---|---|
| Plaque bearing hippocampus | 97 | 527 | 66 | 31 | 461 |
| Periportal liver | 189 | 7 | 7 | 182 | 0 |
| Perivenous liver | 802 | 45 | 44 | 758 | 1 |

The two analyses agree on the size and direction of the alcohol effect. Every published DEG was also tested in the pseudobulk model, and every one of them changes in the same direction. The log2 fold changes from the two analyses have a correlation of at least 0.999 in all three ROI types.

The lists differ because of significance rather than effect size. The published analysis treats each ROI as a sample, while the pseudobulk analysis treats each mouse as a sample. With two mice per group, a gene needs a consistent change in both alcohol mice to pass FDR. None of the published only genes were removed by a filter. All of them were tested and had an FDR above 0.01.

In the liver, many published DEGs change strongly in one alcohol mouse and only slightly in the other. This is easiest to see in the perivenous liver, where mouse 6868 drives much of the change. In the plaque bearing hippocampus the opposite happens. Both alcohol mice change in the same direction for hundreds of genes, so combining the ROIs gives a cleaner signal than testing them one at a time. This is why the pseudobulk analysis finds more hippocampal DEGs than the published list.

## edgeR Compared With DESeq2

Both tools were given the same pseudobulk counts and judged with the same cutoffs.

| ROI type | edgeR DEGs | DESeq2 DEGs | Found by both | Published DEGs found by edgeR | Published DEGs found by DESeq2 |
|---|---|---|---|---|---|
| Plaque bearing cortex | 1 | 1 | 1 | | |
| Plaque bearing hippocampus | 527 | 712 | 463 | 66 of 97 | 68 of 97 |
| Periportal liver | 7 | 5 | 4 | 7 of 189 | 5 of 189 |
| Perivenous liver | 45 | 21 | 16 | 44 of 802 | 20 of 802 |

The plaque free cortex and the plaque free hippocampus have no DEGs with either tool.

The two tools agree on the fold changes, which have a correlation of at least 0.995 in every ROI type. They differ in how small their p values are. In the plaque bearing hippocampus, DESeq2 gives smaller p values than edgeR for most genes and finds 712 DEGs instead of 527. This fits how the tools are built. DESeq2's default Wald test treats each gene's estimated variability as exact, while edgeR's quasi likelihood test allows for the uncertainty in that estimate, which matters most with two animals per group. In the liver, DESeq2 finds fewer DEGs. Its independent filtering removes many low count genes before the FDR is calculated, and only 4094 perivenous genes keep an adjusted p value.

The choice of tool does not explain the difference from the published lists. Neither tool recovers most of the published liver DEGs, and both find a similar share of the published hippocampal DEGs. The published lists differ from both tools because the published analysis treats each ROI as a sample, while both tools here treat each mouse as a sample.

## Figures

The figures in `results/figures/` are saved as PDF files for a journal and as 300 dpi PNG files for viewing. Their widths match journal columns, with 3.5 inches for one column and 7 inches for two.

| Figure | What it shows |
|---|---|
| `fig1_deg_overlap` | Genes found in both lists, the published list only, and the pseudobulk list only |
| `fig2_paper_degs_effect_and_significance` | The fold change and significance of each published DEG in both analyses |
| `fig3_log2FC_heatmaps` | Fold changes from both analyses for every gene in either list |
| `fig4_pseudobulk_expression_heatmaps` | Expression of the same genes in each mouse, scaled per gene |
| `fig5_edgeR_vs_DESeq2` | DEGs called by each tool and their p values gene by gene |

The heatmaps are drawn with ComplexHeatmap. Red means higher and blue means lower. In Figure 3, a gray cell in the published column means the gene is not in the published list. In Figure 4, each gene is scaled across the four mice, so the color shows whether a mouse is above or below that gene's mean.

## Running the Pipeline

Clone the repository and install the packages. The analysis was run with R 4.3.3, edgeR 4.0.16, DESeq2 1.42.1, and ComplexHeatmap 2.18.0.

```bash
git clone https://github.com/ashleyduche/liver-brain-alcohol-geomx-pseudobulk.git
cd liver-brain-alcohol-geomx-pseudobulk
```

```bash
Rscript -e 'install.packages(c("tidyverse", "readxl", "yaml", "circlize", "BiocManager"), repos = "https://cloud.r-project.org"); BiocManager::install(c("edgeR", "DESeq2", "ComplexHeatmap"), update = FALSE, ask = FALSE)'
```

Then run the whole pipeline from the project folder.

```bash
Rscript run_pipeline.R
```

The settings live in `config.yml`. They include the data paths, the LOQ and detection thresholds, the FDR and fold change cutoffs, and the ROI types. The outputs are saved in `results/`.

| Folder or file | Contents |
|---|---|
| `qc/roi_qc.csv` | The LOQ, Q3, and detection rate of each ROI |
| `pseudobulk_counts/` | Summed counts for each ROI type, with one column per mouse |
| `dge_tables/` | Every tested gene with its log2 fold change, p value, and FDR |
| `deg_lists/` | The DEGs for each ROI type |
| `deg_summary.csv` | The number of DEGs in each ROI type |
| `comparison/` | Gene level comparisons with the published lists and an overlap summary |
| `deseq2_check/` | DESeq2 results on the pseudobulk counts and the comparison with edgeR |
| `figures/` | The publication figures |
| `sessionInfo.txt` | R and package versions from the last run |

## Related Repositories

The [original analysis](https://github.com/ashleyduche/liver-brain-alcohol-dge-pipeline) produced the published DEG lists. The [animal aware analysis](https://github.com/ashleyduche/liver-brain-alcohol-geomx-animal-aware) runs this pseudobulk model alongside two ROI level models and adds a label swap check and a filter check.

## References

Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets. *Nucleic Acids Research*. 2025.

Crowell HL, Soneson C, Germain PL, et al. muscat detects subpopulation specific state transitions from multi sample multi condition single cell transcriptomics data. *Nature Communications*. 2020.

Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. *Bioinformatics*. 2016.

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA seq data with DESeq2. *Genome Biology*. 2014.

Squair JW, Gautier M, Kathe C, et al. Confronting false discoveries in single cell differential expression. *Nature Communications*. 2021.
