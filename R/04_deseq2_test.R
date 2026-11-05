# Step 4 tests alcohol against control on the pseudobulk samples with DESeq2
# DESeq2 is the tool used in the published analysis, so the main difference left is mice instead of ROIs as samples
# Each ROI type has 2 control and 2 alcohol animals

deg_summary <- tibble()

for (roi_name in names(cfg$rois)) {
  pb_counts <- pseudobulk[[roi_name]]$counts
  pb_group  <- as.data.frame(pseudobulk[[roi_name]]$group)
  rownames(pb_group) <- pb_group$animal

  # Fit the model with group as the only term, using DESeq2's default median of ratios normalization
  dds <- DESeqDataSetFromMatrix(countData = pb_counts, colData = pb_group, design = ~ Group)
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
