# Step 5 checks how many genes have zero or very low counts and removes genes that are not expressed above background
# A common filter for bulk RNA-seq keeps genes with at least 10 counts in at least as many samples as the smallest group
# GeoMx probes always pick up some background, so here the summed negative probe count of each mouse is used as its floor
# A gene is kept when it is above that floor in at least 2 mice, the size of the smallest group

zero_assessment <- tibble()
filter_summary  <- tibble()

for (roi_name in names(cfg$rois)) {
  roi_counts <- counts[, meta$sample_id[meta$roi_type == roi_name]]
  pb_counts  <- pseudobulk[[roi_name]]$counts
  pb_neg     <- pseudobulk[[roi_name]]$negprobe

  # How many genes have a zero count in 0, 1, 2, 3, or 4 mice, and how many have any zero in the ROIs
  zeros_per_gene <- rowSums(pb_counts == 0)
  zero_assessment <- bind_rows(zero_assessment, tibble(
    roi_type                 = roi_name,
    genes                    = nrow(pb_counts),
    genes_zero_in_any_roi    = sum(rowSums(roi_counts == 0) > 0),
    genes_zero_in_0_mice     = sum(zeros_per_gene == 0),
    genes_zero_in_1_mouse    = sum(zeros_per_gene == 1),
    genes_zero_in_2_mice     = sum(zeros_per_gene == 2),
    genes_zero_in_3_mice     = sum(zeros_per_gene == 3),
    genes_zero_in_4_mice     = sum(zeros_per_gene == 4),
    genes_fail_10_count_rule = sum(rowSums(pb_counts >= 10) < 2),
    min_count                = min(pb_counts)))

  # Keep genes above each mouse's background in at least 2 mice
  above_background <- sweep(pb_counts, 2, pb_neg, ">")
  keep_gene <- rowSums(above_background) >= cfg$gene_filter$min_animals_above_background

  pseudobulk[[roi_name]]$counts_all  <- pb_counts
  pseudobulk[[roi_name]]$counts      <- pb_counts[keep_gene, ]
  pseudobulk[[roi_name]]$keep_gene   <- keep_gene

  # Each gene's count relative to background, averaged across mice, used for the filter figure
  pseudobulk[[roi_name]]$log2_over_background <- rowMeans(log2(sweep(pb_counts, 2, pb_neg, "/")))

  filter_summary <- bind_rows(filter_summary, tibble(
    roi_type      = roi_name,
    genes         = length(keep_gene),
    genes_kept    = sum(keep_gene),
    genes_removed = sum(!keep_gene),
    percent_kept  = round(100 * mean(keep_gene), 1)))
}

write_csv(zero_assessment, file.path(cfg$paths$results_dir, "qc", "zero_count_assessment.csv"))
write_csv(filter_summary, file.path(cfg$paths$results_dir, "qc", "gene_filter_summary.csv"))

cat("\nZero counts per ROI type:\n",
    paste(capture.output(as.data.frame(zero_assessment)), collapse = "\n"), "\n",
    "\nGenes kept by the background filter:\n",
    paste(capture.output(as.data.frame(filter_summary)), collapse = "\n"), "\n",
    sep = "")


# ---- Supplementary Figure 4: gene filter ----
# Left panel shows each gene's count over background and right panel shows genes kept and removed
roi_line_col <- c(plaqueCortex = "#7B3294", nonplaqueCortex = "#C2A5CF", plaqueHippo = "#1B7837",
                  nonplaqueHippo = "#A6DBA0", periportal = "#E08214", perivenous = "#B35806")

for (ext in c("pdf", "png")) {
  out <- file.path(cfg$paths$results_dir, "figures", "supplementary", paste0("figS4_gene_filter.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 3.2) else png(out, width = 7, height = 3.2, units = "in", res = 300)

  layout(matrix(1:2, nrow = 1), widths = c(1, 1))
  par(mar = c(5, 4, 2, 0.5), mgp = c(2.4, 0.6, 0), cex = 0.7, las = 1)

  dens <- lapply(names(cfg$rois), function(r) density(pseudobulk[[r]]$log2_over_background))
  plot(NA, xlim = c(-3, 6), ylim = c(0, max(sapply(dens, function(d) max(d$y)))),
       xlab = expression(log[2] ~ "(gene count / negative probe count)"), ylab = "Density",
       main = "Gene expression over background", font.main = 1)
  for (i in seq_along(dens)) lines(dens[[i]], col = roi_line_col[i], lwd = 1.5)
  abline(v = 0, lty = 2, col = "grey40")
  text(0, par("usr")[4], "background", adj = c(-0.1, 1.5), cex = 0.8, col = "grey40")
  legend(x = 1.6, y = 0.85 * par("usr")[4], bty = "n", lwd = 1.5, col = roi_line_col, cex = 0.75,
         legend = sapply(names(cfg$rois), function(r) cfg$rois[[r]]$label))

  par(mar = c(5, 11, 2, 1))
  bar_mat <- rbind(Kept = filter_summary$genes_kept, Removed = filter_summary$genes_removed)
  colnames(bar_mat) <- sapply(filter_summary$roi_type, function(r) cfg$rois[[r]]$label)
  bp <- barplot(bar_mat[, ncol(bar_mat):1], horiz = TRUE, col = c("grey30", "grey80"), border = NA,
                xlab = "Number of genes", main = "Genes kept by the filter", font.main = 1, cex.names = 0.85)
  text(bar_mat["Kept", ncol(bar_mat):1] / 2, bp, bar_mat["Kept", ncol(bar_mat):1], col = "white", cex = 0.8)
  legend(x = mean(par("usr")[1:2]), y = par("usr")[3] - 0.22 * diff(par("usr")[3:4]), xjust = 0.5, yjust = 1,
         xpd = TRUE, horiz = TRUE, bty = "n", fill = c("grey30", "grey80"), border = NA,
         legend = c("Kept", "Removed"), cex = 0.85)
  dev.off()
}
