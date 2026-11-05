# Step 4 checks the pseudobulk samples, which are the four mice in each ROI type
# rlog is used to look at the samples because it is the recommended transform for small designs
# With two mice per group no mouse is removed on these plots alone, so unusual mice are flagged and reported

sample_qc <- tibble()
pca_tables <- list()
cor_mats   <- list()

for (roi_name in names(cfg$rois)) {
  pb_counts <- pseudobulk[[roi_name]]$counts
  pb_group  <- as.data.frame(pseudobulk[[roi_name]]$group)
  rownames(pb_group) <- pb_group$animal

  dds <- DESeqDataSetFromMatrix(countData = pb_counts, colData = pb_group, design = ~ Group)
  dds <- estimateSizeFactors(dds)

  # blind = TRUE so the transform does not know the groups, which keeps the QC unbiased
  rld <- rlog(dds, blind = TRUE)
  rld_mat <- assay(rld)

  # PCA on the 500 most variable genes, the same default as DESeq2 plotPCA
  top_genes <- order(apply(rld_mat, 1, var), decreasing = TRUE)[1:500]
  pca <- prcomp(t(rld_mat[top_genes, ]))
  var_explained <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

  pca_tables[[roi_name]] <- tibble(animal = rownames(pca$x), Group = pb_group$Group,
                                   PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                                   PC1_var = var_explained[1], PC2_var = var_explained[2])

  # Pearson correlation between mice on the rlog values
  cor_mat <- cor(rld_mat, method = "pearson")
  cor_mats[[roi_name]] <- cor_mat

  sample_qc <- bind_rows(sample_qc, tibble(
    roi_type        = roi_name,
    animal          = colnames(pb_counts),
    Group           = pb_group$Group,
    library_size    = colSums(pb_counts),
    size_factor     = round(sizeFactors(dds), 3),
    mean_cor_others = round((colSums(cor_mat) - 1) / (ncol(cor_mat) - 1), 3),
    min_cor_others  = round(apply(cor_mat + diag(NA, ncol(cor_mat)), 2, min, na.rm = TRUE), 3),
    PC1             = round(pca$x[, 1], 2),
    PC1_var         = var_explained[1],
    flag_low_cor    = min_cor_others < cfg$qc$min_sample_correlation))
}

write_csv(sample_qc, file.path(cfg$paths$results_dir, "qc", "sample_qc.csv"))

cat("\nPseudobulk sample QC (one row per mouse and ROI type):\n",
    paste(capture.output(as.data.frame(sample_qc %>% select(roi_type, animal, Group, size_factor, min_cor_others, flag_low_cor))),
          collapse = "\n"), "\n",
    sep = "")


# ---- Supplementary Figure 2: PCA of the four mice in each ROI type ----
pb_group_col <- c("Control" = "grey30", "Alcohol" = "#1B9E77")

for (ext in c("pdf", "png")) {
  out <- file.path(cfg$paths$results_dir, "figures", "supplementary", paste0("figS2_sample_pca.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 4.6) else png(out, width = 7, height = 4.6, units = "in", res = 300)

  par(mfrow = c(2, 3), mar = c(3.5, 3.8, 2, 0.8), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)

  for (roi_name in names(cfg$rois)) {
    p <- pca_tables[[roi_name]]
    pad_x <- diff(range(p$PC1)) * 0.25
    pad_y <- diff(range(p$PC2)) * 0.25
    plot(p$PC1, p$PC2, pch = 16, cex = 1.6, col = pb_group_col[as.character(p$Group)],
         xlim = range(p$PC1) + c(-pad_x, pad_x), ylim = range(p$PC2) + c(-pad_y, pad_y),
         xlab = paste0("PC1 (", p$PC1_var[1], "%)"), ylab = paste0("PC2 (", p$PC2_var[1], "%)"),
         main = cfg$rois[[roi_name]]$label, font.main = 1, cex.main = 0.95)
    text(p$PC1, p$PC2, p$animal, pos = 3, cex = 0.8)
    if (roi_name == "plaqueCortex") {
      legend("topright", bty = "n", pch = 16, col = pb_group_col, legend = names(pb_group_col), cex = 0.9)
    }
  }
  dev.off()
}


# ---- Supplementary Figure 3: correlation between mice in each ROI type ----
# One shared color scale so the ROI types can be compared with each other
cor_range <- range(unlist(lapply(cor_mats, function(m) m[upper.tri(m)])))
cor_col <- circlize::colorRamp2(c(cor_range[1], mean(cor_range), 1), c("blue", "white", "red"))

animal_group <- meta %>% distinct(animal, Group) %>% arrange(Group, animal)
cor_heatmaps <- list()

for (roi_name in names(cfg$rois)) {
  m <- cor_mats[[roi_name]][animal_group$animal, animal_group$animal]
  cor_heatmaps[[roi_name]] <- Heatmap(m, name = paste0("cor_", roi_name), col = cor_col, show_heatmap_legend = FALSE,
    cluster_rows = FALSE, cluster_columns = FALSE,
    top_annotation = HeatmapAnnotation(Group = animal_group$Group, col = list(Group = pb_group_col),
                                       show_annotation_name = FALSE, show_legend = FALSE,
                                       simple_anno_size = unit(2, "mm")),
    row_names_gp = gpar(fontsize = 6), column_names_gp = gpar(fontsize = 6), column_names_rot = 45,
    column_title = cfg$rois[[roi_name]]$label, column_title_gp = gpar(fontsize = 7),
    cell_fun = function(j, i, x, y, w, h, fill) grid.text(sprintf("%.3f", m[i, j]), x, y, gp = gpar(fontsize = 5)))
}

cor_legend <- Legend(col_fun = cor_col, title = "Pearson r", direction = "horizontal", legend_width = unit(3, "cm"),
                     title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6))
cor_group_legend <- Legend(labels = names(pb_group_col), title = "Group", legend_gp = gpar(fill = pb_group_col), nrow = 1,
                           title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6))

for (ext in c("pdf", "png")) {
  out <- file.path(cfg$paths$results_dir, "figures", "supplementary", paste0("figS3_sample_correlation.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 5) else png(out, width = 7, height = 5, units = "in", res = 300)

  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, 3, heights = unit(c(1, 1, 0.55), c("null", "null", "in")))))
  for (i in seq_along(cor_heatmaps)) {
    pushViewport(viewport(layout.pos.row = (i - 1) %/% 3 + 1, layout.pos.col = (i - 1) %% 3 + 1))
    pushViewport(viewport(width = 0.9, height = 0.9))
    draw(cor_heatmaps[[i]], newpage = FALSE)
    upViewport(2)
  }
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:3))
  draw(packLegend(cor_group_legend, cor_legend, direction = "horizontal", column_gap = unit(10, "mm")))
  upViewport(2)
  dev.off()
}
