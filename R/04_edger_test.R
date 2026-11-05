# Step 4 tests alcohol against control on the pseudobulk samples with the edgeR quasi likelihood F test
# Each ROI type has 2 control and 2 alcohol animals

deg_summary <- tibble()

for (roi_name in names(cfg$rois)) {
  pb_counts <- pseudobulk[[roi_name]]$counts
  pb_group  <- pseudobulk[[roi_name]]$group

  # Remove genes with too few counts to test, then normalize with upper quartile (Q3) scaling
  y <- DGEList(pb_counts, group = pb_group$Group)
  y <- y[filterByExpr(y, group = pb_group$Group), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "upperquartile")

  # Fit the model with group as the only term
  design <- model.matrix(~ Group, data = pb_group)
  y   <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = 2)

  # Positive log2 fold change means higher in the alcohol animals
  tab <- topTags(qlf, n = Inf, sort.by = "PValue")$table
  tab <- tibble(gene = rownames(tab), log2FC = tab$logFC, logCPM = tab$logCPM, pvalue = tab$PValue, FDR = tab$FDR)
  write_csv(tab, file.path(cfg$paths$results_dir, "dge_tables", paste0(roi_name, "_pseudobulk.csv")))

  # Normalized log2 counts per million for each animal, used for the expression heatmaps
  write_csv(as_tibble(cpm(y, log = TRUE, prior.count = 2), rownames = "gene"),
            file.path(cfg$paths$results_dir, "pseudobulk_counts", paste0(roi_name, "_logCPM.csv")))

  # A DEG passes both the FDR and the fold change cutoffs
  degs <- tab %>% filter(FDR <= cfg$thresholds$fdr, abs(log2FC) > cfg$thresholds$abs_log2fc)
  write_csv(degs, file.path(cfg$paths$results_dir, "deg_lists", paste0(roi_name, "_DEGs.csv")))

  deg_summary <- bind_rows(deg_summary, tibble(
    roi          = roi_name,
    genes_tested = nrow(tab),
    n_deg        = nrow(degs),
    n_up         = sum(degs$log2FC > 0),
    n_down       = sum(degs$log2FC < 0)))
}

write_csv(deg_summary, file.path(cfg$paths$results_dir, "deg_summary.csv"))

cat(sprintf("\nPseudobulk DEGs (FDR <= %s and |log2FC| > %s):\n", cfg$thresholds$fdr, cfg$thresholds$abs_log2fc),
    paste(capture.output(as.data.frame(deg_summary)), collapse = "\n"), "\n",
    sep = "")
