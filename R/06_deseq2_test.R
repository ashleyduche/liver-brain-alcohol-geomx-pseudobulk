# Step 6 tests alcohol against control on the pseudobulk samples with DESeq2
# Each ROI type has 2 control and 2 alcohol mice, and only genes that passed the background filter are tested
# alpha in results() is set to the same adjusted p value cutoff used to call DEGs, as DESeq2 recommends
# The p value histogram, dispersion plot, and MA plot of every ROI type are saved to check the model

deg_summary <- tibble()
diagnostics <- list()

for (roi_name in names(cfg$rois)) {
  pb_counts <- pseudobulk[[roi_name]]$counts
  pb_group  <- as.data.frame(pseudobulk[[roi_name]]$group)
  rownames(pb_group) <- pb_group$animal

  # Fit the model with group as the only term, using the default median of ratios normalization and Wald test
  dds <- DESeqDataSetFromMatrix(countData = pb_counts, colData = pb_group, design = ~ Group)
  dds <- DESeq(dds, quiet = TRUE)

  # Genes removed by independent filtering keep their p value but get no adjusted p value (FDR is NA)
  res <- results(dds, contrast = c("Group", "Alcohol", "Control"), alpha = cfg$thresholds$fdr)

  # Shrunken fold changes are kept for the MA plot and for ranking, while DEGs use the unshrunken fold change
  res_shrunk <- lfcShrink(dds, coef = "Group_Alcohol_vs_Control", type = "apeglm", quiet = TRUE)

  # Positive log2 fold change means higher in the alcohol mice
  tab <- tibble(gene = rownames(res), baseMean = res$baseMean, log2FC = res$log2FoldChange,
                log2FC_shrunk = res_shrunk$log2FoldChange, lfcSE = res$lfcSE,
                pvalue = res$pvalue, FDR = res$padj) %>%
    arrange(pvalue)
  write_csv(tab, file.path(cfg$paths$results_dir, "dge_tables", paste0(roi_name, "_pseudobulk.csv")))

  # rlog expression for each mouse, used for the expression heatmaps
  # blind = FALSE so the transform uses the design, which is recommended once QC is done
  rld <- rlog(dds, blind = FALSE)
  write_csv(as_tibble(assay(rld), rownames = "gene"),
            file.path(cfg$paths$results_dir, "pseudobulk_counts", paste0(roi_name, "_rlog.csv")))

  # A DEG passes both the FDR and the fold change cutoffs
  degs <- tab %>% filter(!is.na(FDR), FDR <= cfg$thresholds$fdr, abs(log2FC) > cfg$thresholds$abs_log2fc)
  write_csv(degs, file.path(cfg$paths$results_dir, "deg_lists", paste0(roi_name, "_DEGs.csv")))

  diagnostics[[roi_name]] <- list(dds = dds, tab = tab)

  deg_summary <- bind_rows(deg_summary, tibble(
    roi                    = roi_name,
    genes_tested           = nrow(tab),
    genes_with_fdr         = sum(!is.na(tab$FDR)),
    independent_filter_min = round(metadata(res)$filterThreshold, 1),
    n_deg                  = nrow(degs),
    n_up                   = sum(degs$log2FC > 0),
    n_down                 = sum(degs$log2FC < 0)))
}

write_csv(deg_summary, file.path(cfg$paths$results_dir, "deg_summary.csv"))

cat(sprintf("\nPseudobulk DESeq2 DEGs (FDR <= %s and |log2FC| > %s):\n", cfg$thresholds$fdr, cfg$thresholds$abs_log2fc),
    paste(capture.output(as.data.frame(deg_summary)), collapse = "\n"), "\n",
    sep = "")


# ---- Supplementary Figures 5 to 7: DESeq2 model checks ----
supp_dir <- file.path(cfg$paths$results_dir, "figures", "supplementary")

# Figure S5, p value histograms, where a peak near 0 and a flat rest is the healthy shape
for (ext in c("pdf", "png")) {
  out <- file.path(supp_dir, paste0("figS5_pvalue_histograms.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 4.4) else png(out, width = 7, height = 4.4, units = "in", res = 300)
  par(mfrow = c(2, 3), mar = c(3.5, 3.8, 2, 0.5), mgp = c(2.4, 0.6, 0), cex = 0.7, las = 1, cex.main = 0.95)
  for (roi_name in names(cfg$rois)) {
    hist(diagnostics[[roi_name]]$tab$pvalue, breaks = seq(0, 1, 0.02), col = "grey60", border = "white",
         xlab = "p-value", ylab = "Number of genes", main = cfg$rois[[roi_name]]$label, font.main = 1)
  }
  dev.off()
}

# Figure S6, dispersion estimates, where genes should scatter around the fitted red trend
for (ext in c("pdf", "png")) {
  out <- file.path(supp_dir, paste0("figS6_dispersion.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 4.6) else png(out, width = 7, height = 4.6, units = "in", res = 300)
  par(mfrow = c(2, 3), mar = c(3.5, 4.8, 2, 0.5), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1, font.main = 1, cex.main = 0.95)
  for (roi_name in names(cfg$rois)) {
    plotDispEsts(diagnostics[[roi_name]]$dds, main = cfg$rois[[roi_name]]$label, cex = 0.3, ylab = "",
                 xlab = "Mean of normalized counts", legend = roi_name == "plaqueCortex")
    mtext("Dispersion", side = 2, line = 3.7, las = 0, cex = 0.7)
  }
  dev.off()
}

# Figure S7, MA plots with shrunken fold changes, where the cloud should be centered on 0
for (ext in c("pdf", "png")) {
  out <- file.path(supp_dir, paste0("figS7_MA_plots.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 4.6) else png(out, width = 7, height = 4.6, units = "in", res = 300)
  par(mfrow = c(2, 3), mar = c(3.5, 3.8, 2, 0.5), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)
  for (roi_name in names(cfg$rois)) {
    tab <- diagnostics[[roi_name]]$tab
    is_deg <- !is.na(tab$FDR) & tab$FDR <= cfg$thresholds$fdr & abs(tab$log2FC) > cfg$thresholds$abs_log2fc
    ma_col <- ifelse(is_deg & tab$log2FC > 0, "red", ifelse(is_deg, "blue", "grey70"))
    draw_order <- order(is_deg)
    plot(log10(tab$baseMean[draw_order]), tab$log2FC_shrunk[draw_order], pch = 16, cex = 0.3, col = ma_col[draw_order],
         xlab = expression(log[10] ~ "mean count"), ylab = "Shrunken log2FC", main = cfg$rois[[roi_name]]$label, font.main = 1)
    abline(h = 0, col = "grey30")
  }
  dev.off()
}

# Figure S8, volcano plots, colored red for up and blue for down DEGs
for (ext in c("pdf", "png")) {
  out <- file.path(supp_dir, paste0("figS8_volcano_plots.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 4.6) else png(out, width = 7, height = 4.6, units = "in", res = 300)
  par(mfrow = c(2, 3), mar = c(3.5, 3.8, 2.6, 0.5), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)
  for (roi_name in names(cfg$rois)) {
    tab <- diagnostics[[roi_name]]$tab %>% filter(!is.na(FDR))
    is_up   <- tab$FDR <= cfg$thresholds$fdr & tab$log2FC >  cfg$thresholds$abs_log2fc
    is_down <- tab$FDR <= cfg$thresholds$fdr & tab$log2FC < -cfg$thresholds$abs_log2fc
    v_col <- ifelse(is_up, "red", ifelse(is_down, "blue", "grey70"))
    draw_order <- order(is_up | is_down)
    plot(tab$log2FC[draw_order], -log10(tab$FDR[draw_order]), pch = 16, cex = 0.35, col = v_col[draw_order],
         xlab = "log2FC", ylab = expression(-log[10] ~ "FDR"),
         main = paste0(cfg$rois[[roi_name]]$label, "\n", sum(is_up), " up, ", sum(is_down), " down"),
         font.main = 1, cex.main = 0.95)
    abline(v = c(-1, 1) * cfg$thresholds$abs_log2fc, h = -log10(cfg$thresholds$fdr), lty = 2, col = "grey40")
  }
  dev.off()
}
