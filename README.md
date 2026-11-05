# Pseudobulk Analysis of Alcohol Effects in Liver and Brain GeoMx Data

This repository runs one analysis, step by step. It sums the GeoMx ROIs from each mouse into a single pseudobulk sample and tests alcohol against control with DESeq2. It then compares the resulting DEGs with the published DEG lists for the plaque bearing hippocampus, the periportal liver, and the perivenous liver.

Every step follows the [published analysis](https://github.com/ashleyduche/liver-brain-alcohol-dge-pipeline). It uses the same counts, the same gene filter, the same DESeq2 settings, and the same DEG cutoffs. The only change is the sample. The published analysis treats each ROI as a sample, and this analysis treats each mouse as a sample. Any difference between the two gene lists comes from that one change.

The data are the published NanoString GeoMx Whole Transcriptome Atlas counts from GEO [GSE324193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324193). The study includes four APP/PS1 mice. Mice 6868 and 6870 were fed alcohol, and mice 6876 and 6880 are controls. Each mouse contributes several ROIs to each of six ROI types across the cortex, the hippocampus, and the liver.

> **This is an exploratory analysis.** Each group has only two animals, so the genes found here are best treated as candidates for further validation.

## Why Pseudobulk

ROIs taken from the same mouse share that mouse's genetics, diet, and handling, so they are not independent of each other. Summing the ROIs from each mouse makes the mouse the sample. The test then compares the two alcohol mice with the two control mice, and the variation between mice sets the p values. This is the approach recommended for spatial and single cell data when several measurements come from each animal.

## Steps

Each step is its own script in `R/`, and `run_pipeline.R` runs them in order.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_read_data.R` | Reads the GEO metadata and raw counts and lines the samples up |
| 2 | `02_make_pseudobulk.R` | Sums the ROIs of each mouse |
| 3 | `03_deseq2_test.R` | Tests alcohol against control with DESeq2 and saves the DEG lists |
| 4 | `04_compare_paper_lists.R` | Compares the pseudobulk DEGs with the published DEG lists |
| 5 | `05_publication_figures.R` | Draws the comparison figures |

**Step 1.** The metadata sheet starts with notes, so the script finds the `*library name` header row and reads the table from there. The mouse ID is part of every sample name, and the script pulls it out with a regular expression. The `NegProbe-WTX` row is removed from the counts, as in the published analysis.

**Step 2.** For each ROI type, the counts of the ROIs from each mouse are added together. This gives four pseudobulk samples per ROI type, which are saved in `results/pseudobulk_counts/`.

**Step 3.** These are the published DESeq2 steps. Size factors are estimated on all genes. Genes whose counts add up to less than 10 are then removed. Summing ROIs does not change a gene's total count, so this filter keeps the same genes as in the published analysis. The model has group as its only term, and `DESeq()` and `results()` run with their default settings. A DEG has an adjusted p value of at most 0.01 and an absolute log2 fold change above 0.32. The variance stabilized expression from `vst()` is saved for the expression heatmaps and does not affect the DEGs.

**Step 4.** The published DEG lists in `data/paper_gene_lists/glist_all.xlsx` are compared with the pseudobulk DEGs. For every gene in either list, the script records both fold changes, both adjusted p values, and the reason a published DEG is not a pseudobulk DEG.

## Results

The table below gives the number of pseudobulk DEGs in each ROI type. All 19962 genes passed the low count filter in every ROI type. DESeq2 independent filtering, which is on by default in `results()`, then decides which genes get an adjusted p value.

| ROI type | Genes with an adjusted p value | DEGs | Up in alcohol | Down in alcohol |
|---|---|---|---|---|
| Plaque bearing cortex | 19962 | 0 | 0 | 0 |
| Plaque free cortex | 19962 | 0 | 0 | 0 |
| Plaque bearing hippocampus | 13770 | 705 | 689 | 16 |
| Plaque free hippocampus | 19962 | 0 | 0 | 0 |
| Periportal liver | 12222 | 8 | 2 | 6 |
| Perivenous liver | 999 | 16 | 6 | 10 |

## The Results in Plain Terms

Each published DEG list is a set of genes that your ROI level analysis called changed by alcohol. For every gene on those lists, the pseudobulk analysis asks the same question again with each mouse as one sample. Figure 5 shows what happened to each gene.

![What the pseudobulk analysis found for the published DEGs](results/figures/fig5_published_degs_in_pseudobulk.png)

**Purple genes were found by both analyses.** These are the published DEGs that still pass the cutoffs when the test only has two alcohol mice and two control mice. They are the strongest candidates, because the change holds up across mice.

**Dark gray genes moved the same way but were not significant.** The pseudobulk analysis sees the same increase or decrease, about the same size as in the published analysis. With only two mice per group, there is not enough evidence to call the change significant.

**Light gray genes also moved the same way but never got an adjusted p value.** DESeq2 sets aside genes it judges too weak to test before it adjusts the p values. This happened mostly in the perivenous liver, where it set aside most genes. These genes were not rejected. They were just not tested for significance.

**The orange number counts new genes.** These genes pass the cutoffs in the pseudobulk analysis but are not on the published list. Only the plaque bearing hippocampus has new genes.

No published DEG went the opposite way in the pseudobulk analysis. The two analyses agree on what alcohol does to these genes. They differ in how sure they can be, because four mice give less evidence than many ROIs.

## Comparison With the Published DEG Lists

| ROI type | Published DEGs | Pseudobulk DEGs | In both | Published only | Pseudobulk only |
|---|---|---|---|---|---|
| Plaque bearing hippocampus | 97 | 705 | 63 | 34 | 642 |
| Periportal liver | 189 | 8 | 8 | 181 | 0 |
| Perivenous liver | 802 | 16 | 16 | 786 | 0 |

The two analyses agree on the size and direction of the alcohol effect. Every published DEG changes in the same direction in the pseudobulk model, and the log2 fold changes have a correlation of at least 0.999 in all three ROI types. In both liver ROI types, every pseudobulk DEG is also a published DEG.

The lists differ because of significance rather than effect size. With two mice per group, a gene needs a consistent change in both alcohol mice to pass the adjusted p value cutoff.

| ROI type | Published only | Adjusted p value above 0.01 | No adjusted p value after independent filtering |
|---|---|---|---|
| Plaque bearing hippocampus | 34 | 34 | 0 |
| Periportal liver | 181 | 181 | 0 |
| Perivenous liver | 786 | 241 | 545 |

In the perivenous liver, independent filtering keeps only 999 genes. With four samples, DESeq2 finds that testing fewer genes gives the most DEGs, so most genes, including 545 published DEGs, keep a p value but get no adjusted p value. This is the same default the published analysis used. It is applied to four mice here instead of many ROIs.

In the liver, many published DEGs change strongly in one alcohol mouse and only slightly in the other. This is easiest to see in the perivenous liver, where mouse 6868 drives much of the change. In the plaque bearing hippocampus the opposite happens. Both alcohol mice change in the same direction for hundreds of genes, so combining the ROIs gives a cleaner signal than testing them one at a time. This is why the pseudobulk analysis finds more hippocampal DEGs than the published list.

## Figures

The figures in `results/figures/` are saved as PDF files for a journal and as 300 dpi PNG files for viewing. Their widths match journal columns, with 3.5 inches for one column and 7 inches for two.

| Figure | What it shows |
|---|---|
| `fig1_deg_overlap` | Genes found in both lists, the published list only, and the pseudobulk list only |
| `fig2_paper_degs_effect_and_significance` | The fold change and significance of each published DEG in both analyses |
| `fig3_log2FC_heatmaps` | Fold changes from both analyses for every gene in either list |
| `fig4_pseudobulk_expression_heatmaps` | Expression of the same genes in each mouse, scaled per gene |
| `fig5_published_degs_in_pseudobulk` | What the pseudobulk analysis found for every published DEG |

The heatmaps are drawn with ComplexHeatmap. Red means higher and blue means lower. In Figure 3, a gray cell in the published column means the gene is not in the published list. In Figure 4, the values are DESeq2 variance stabilized expression scaled across the four mice, so the color shows whether a mouse is above or below that gene's mean.

## Running the Pipeline

Clone the repository and install the packages. The analysis was run with R 4.3.3, DESeq2 1.42.1, and ComplexHeatmap 2.18.0.

```bash
git clone https://github.com/ashleyduche/liver-brain-alcohol-geomx-pseudobulk.git
cd liver-brain-alcohol-geomx-pseudobulk
```

```bash
Rscript -e 'install.packages(c("tidyverse", "readxl", "yaml", "circlize", "BiocManager"), repos = "https://cloud.r-project.org"); BiocManager::install(c("DESeq2", "ComplexHeatmap"), update = FALSE, ask = FALSE)'
```

Then run the whole pipeline from the project folder.

```bash
Rscript run_pipeline.R
```

The settings live in `config.yml`. They include the data paths, the low count filter, the adjusted p value and fold change cutoffs, and the ROI types. The outputs are saved in `results/`.

| Folder or file | Contents |
|---|---|
| `pseudobulk_counts/` | Summed counts for each ROI type, with one column per mouse |
| `dge_tables/` | Every gene in the DESeq2 model with its log2 fold change, p value, and adjusted p value |
| `deg_lists/` | The DESeq2 DEGs for each ROI type |
| `deg_summary.csv` | The number of DEGs in each ROI type |
| `comparison/` | Gene level comparisons with the published lists and an overlap summary |
| `figures/` | The publication figures |
| `sessionInfo.txt` | R and package versions from the last run |

## Related Repositories

The [original analysis](https://github.com/ashleyduche/liver-brain-alcohol-dge-pipeline) produced the published DEG lists. The [animal aware analysis](https://github.com/ashleyduche/liver-brain-alcohol-geomx-animal-aware) runs a pseudobulk model alongside two ROI level models and adds a label swap check and a filter check.

## References

Crowell HL, Soneson C, Germain PL, et al. muscat detects subpopulation specific state transitions from multi sample multi condition single cell transcriptomics data. *Nature Communications*. 2020.

Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. *Bioinformatics*. 2016.

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA seq data with DESeq2. *Genome Biology*. 2014.

Squair JW, Gautier M, Kathe C, et al. Confronting false discoveries in single cell differential expression. *Nature Communications*. 2021.
