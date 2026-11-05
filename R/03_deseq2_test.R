# Step 3 tests alcohol against control on the pseudobulk samples with DESeq2
# Every step follows the published analysis, so the only difference is mice instead of ROIs as samples
# Each ROI type has 2 control and 2 alcohol animals

deg_summary <- tibble()

for (roi_name in names(cfg$rois)) {
  pb_counts <- pseudobulk[[roi_name]]$counts
  pb_group  <- as.data.frame(pseudobulk[[roi_name]]$group)
  rownames(pb_group) <- pb_group$animal

  # As in the published analysis, size factors are estimated on all genes before low count genes are removed
  dds <- DESeqDataSetFromMatrix(countData = pb_counts, colData = pb_group, design = ~ Group)
  dds <- estimateSizeFactors(dds)

  # Remove genes whose counts add up to less than 10, the published pre-filter
  # Summing ROIs does not change a gene's total, so this keeps the same genes as the published filter
  keep_genes <- rowSums(counts(dds)) >= cfg$thresholds$min_rowsum_prefilter
  dds <- dds[keep_genes, ]

  dds <- DESeq(dds, quiet = TRUE)

  # results() is called with its defaults, as in the published analysis, and DEGs are picked afterwards
  # Genes removed by independent filtering keep their p value but get no adjusted p value (FDR is NA)
  res <- results(dds, contrast = c("Group", "Alcohol-Treated", "Control"))

  # Positive log2 fold change means higher in the alcohol animals
  tab <- tibble(gene = rownames(res), baseMean = res$baseMean, log2FC = res$log2FoldChange,
                pvalue = res$pvalue, FDR = res$padj) %>%
    arrange(pvalue)
  write_csv(tab, file.path(cfg$paths$results_dir, "dge_tables", paste0(roi_name, "_pseudobulk.csv")))

  # Variance stabilized expression for each animal, used for the expression heatmaps
  vsd <- vst(dds, blind = FALSE)
  write_csv(as_tibble(assay(vsd), rownames = "gene"),
            file.path(cfg$paths$results_dir, "pseudobulk_counts", paste0(roi_name, "_vst.csv")))

  # A DEG passes both the FDR and the fold change cutoffs
  degs <- tab %>% filter(!is.na(FDR), FDR <= cfg$thresholds$fdr, abs(log2FC) > cfg$thresholds$abs_log2fc)
  write_csv(degs, file.path(cfg$paths$results_dir, "deg_lists", paste0(roi_name, "_DEGs.csv")))

  deg_summary <- bind_rows(deg_summary, tibble(
    roi                 = roi_name,
    genes_in_model      = nrow(tab),
    genes_with_fdr      = sum(!is.na(tab$FDR)),
    n_deg               = nrow(degs),
    n_up                = sum(degs$log2FC > 0),
    n_down              = sum(degs$log2FC < 0)))
}

write_csv(deg_summary, file.path(cfg$paths$results_dir, "deg_summary.csv"))

cat(sprintf("\nPseudobulk DESeq2 DEGs (FDR <= %s and |log2FC| > %s):\n", cfg$thresholds$fdr, cfg$thresholds$abs_log2fc),
    paste(capture.output(as.data.frame(deg_summary)), collapse = "\n"), "\n",
    sep = "")
