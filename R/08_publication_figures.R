# Step 8 draws the figures that compare the paper DEGs with the pseudobulk DEGs
# Each figure is saved as a PDF for the journal and a 300 dpi PNG for viewing
# Widths follow journal columns, 3.5 inches for one column and 7 inches for two

fig_dir <- file.path(cfg$paths$results_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)

compare_rois <- names(cfg$paper_sheets)
roi_labels   <- sapply(compare_rois, function(r) cfg$rois[[r]]$label)

# Colors for which list a gene is in, kept apart from the red and blue used for the heatmap values
list_col <- c("both" = "#7B3294", "paper only" = "grey65", "pseudobulk only" = "#E08214")

# Legend text sizes for the heatmap figures
legend_font <- list(title_gp = gpar(fontsize = 7, fontface = "bold"), labels_gp = gpar(fontsize = 6))

# The DEG list legend is the same in every panel, so it is drawn once under the figure
list_legend <- Legend(labels = c("In both lists", "Paper only", "Pseudobulk only"), title = "DEG list",
                      legend_gp = gpar(fill = list_col), nrow = 1,
                      title_gp = legend_font$title_gp, labels_gp = legend_font$labels_gp)

overlap_summary <- read_csv(file.path(cfg$paths$results_dir, "comparison", "overlap_summary.csv"), show_col_types = FALSE)

gene_tables <- list()
for (roi_name in compare_rois) {
  gene_tables[[roi_name]] <- read_csv(file.path(cfg$paths$results_dir, "comparison", paste0(roi_name, "_gene_comparison.csv")),
                                      show_col_types = FALSE)
}


# ---- Figure 1: overlap of the two DEG lists ----
bar_mat <- t(as.matrix(overlap_summary[, c("shared", "only_paper", "only_pseudobulk")]))
colnames(bar_mat) <- c("Plaque-bearing\nhippocampus", "Periportal\nliver", "Perivenous\nliver")

for (ext in c("pdf", "png")) {
  out <- file.path(fig_dir, paste0("fig1_deg_overlap.", ext))
  if (ext == "pdf") pdf(out, width = 3.5, height = 3) else png(out, width = 3.5, height = 3, units = "in", res = 300)

  par(mar = c(3.5, 4, 1, 0.5), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)
  bp <- barplot(bar_mat, beside = TRUE, col = list_col, border = NA,
                ylim = c(0, max(bar_mat) * 1.15), ylab = "Number of DEGs", mgp = c(3, 1.6, 0))
  text(bp, bar_mat, labels = bar_mat, pos = 3, cex = 0.8, xpd = TRUE)
  legend("topleft", bty = "n", fill = list_col, border = NA,
         legend = c("In both lists", "Paper only", "Pseudobulk only"))
  dev.off()
}


# ---- Figure 2: fold change and significance of the paper DEGs in both analyses ----
# Top row compares log2 fold changes and bottom row compares adjusted p values
# Paper DEGs that DESeq2 independent filtering left without an FDR are left out of the bottom row
for (ext in c("pdf", "png")) {
  out <- file.path(fig_dir, paste0("fig2_paper_degs_effect_and_significance.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 4.8) else png(out, width = 7, height = 4.8, units = "in", res = 300)

  par(mfrow = c(2, 3), mar = c(3.5, 3.8, 2, 0.5), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)

  for (roi_name in compare_rois) {
    tested <- gene_tables[[roi_name]] %>% filter(in_paper, !is.na(pb_log2FC))
    r <- cor(tested$paper_log2FC, tested$pb_log2FC)
    lims <- range(c(tested$paper_log2FC, tested$pb_log2FC))

    plot(tested$paper_log2FC, tested$pb_log2FC, pch = 16, cex = 0.6,
         col = adjustcolor(list_col[tested$list], alpha.f = 0.8), xlim = lims, ylim = lims,
         xlab = "log2FC, paper (ROIs)", ylab = "log2FC, pseudobulk (mice)",
         main = roi_labels[[roi_name]], font.main = 1)
    abline(h = 0, v = 0, col = "grey85")
    abline(0, 1, lty = 2, col = "grey40")
    legend("topleft", bty = "n", legend = paste0("r = ", sprintf("%.3f", r), "\nn = ", nrow(tested)))

    # One color legend for the whole figure, in the empty bottom right corner of the perivenous fold change panel
    if (roi_name == "perivenous") {
      legend("bottomright", bty = "n", pch = 16, col = list_col[1:2],
             legend = c("Also a pseudobulk DEG", "Paper only"))
    }
  }

  for (roi_name in compare_rois) {
    tested <- gene_tables[[roi_name]] %>% filter(in_paper, !is.na(pb_FDR))
    y_max <- max(-log10(tested$pb_FDR), -log10(cfg$thresholds$fdr)) * 1.05

    plot(-log10(tested$paper_padj), -log10(tested$pb_FDR), pch = 16, cex = 0.6,
         col = adjustcolor(list_col[tested$list], alpha.f = 0.8), ylim = c(0, y_max),
         xlab = expression(-log[10] ~ "adjusted p-value, paper"), ylab = expression(-log[10] ~ "FDR, pseudobulk"))
    abline(h = -log10(cfg$thresholds$fdr), lty = 2, col = "grey40")
    abline(v = -log10(cfg$thresholds$fdr), lty = 2, col = "grey40")

  }

  dev.off()
}


# ---- Figure 3: log2 fold change heatmaps of every gene in either list ----
# Each row is one gene and the two columns are the paper and pseudobulk fold changes
# Genes that are not in the paper list have no paper fold change and are drawn grey
fc_heatmaps <- list()

for (roi_name in compare_rois) {
  gt <- gene_tables[[roi_name]]
  fc_mat <- as.matrix(gt[, c("paper_log2FC", "pb_log2FC")])
  rownames(fc_mat) <- gt$gene
  colnames(fc_mat) <- c("Paper", "Pseudobulk")

  # Symmetric color scale around 0, capped at the 95th percentile so a few large changes do not wash out the rest
  fc_cap <- round(quantile(abs(fc_mat), 0.95, na.rm = TRUE), 1)
  fc_col <- circlize::colorRamp2(c(-fc_cap, 0, fc_cap), c("blue", "white", "red"))

  row_anno <- rowAnnotation(List = gt$list, col = list(List = list_col), show_annotation_name = FALSE,
                            show_legend = FALSE)

  fc_heatmaps[[roi_name]] <- Heatmap(fc_mat, name = paste0("fc_", roi_name), col = fc_col, na_col = "grey90",
    heatmap_legend_param = c(list(title = "log2FC", direction = "horizontal", legend_width = unit(2.5, "cm")), legend_font),
    left_annotation = row_anno,
    row_split = factor(gt$list, levels = names(list_col)),
    row_order = order(gt$pb_log2FC),
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = FALSE, row_title = NULL,
    column_names_rot = 45, column_names_gp = gpar(fontsize = 7),
    column_title = paste0(roi_labels[[roi_name]], "\n", nrow(gt), " genes"),
    column_title_gp = gpar(fontsize = 8))
}


# ---- Figure 4: pseudobulk expression of every gene in either list ----
# Values are DESeq2 rlog expression scaled per gene, so red is above and blue is below that gene's mean
z_col <- circlize::colorRamp2(c(-1.5, 0, 1.5), c("blue", "white", "red"))
group_col <- c("Control" = "grey30", "Alcohol" = "#1B9E77")
expr_heatmaps <- list()

for (roi_name in compare_rois) {
  gt <- gene_tables[[roi_name]] %>% filter(!is.na(pb_log2FC))
  expr <- read_csv(file.path(cfg$paths$results_dir, "pseudobulk_counts", paste0(roi_name, "_rlog.csv")),
                   show_col_types = FALSE)

  # Controls first, then the alcohol animals
  animal_group <- meta %>% distinct(animal, Group) %>% arrange(Group, animal)
  mat <- expr %>% column_to_rownames("gene") %>% as.matrix()
  mat <- mat[gt$gene, animal_group$animal]
  z_mat <- t(scale(t(mat)))

  top_anno <- HeatmapAnnotation(Group = animal_group$Group, show_annotation_name = FALSE, show_legend = FALSE,
                                col = list(Group = group_col), simple_anno_size = unit(3, "mm"))
  row_anno <- rowAnnotation(List = gt$list, col = list(List = list_col), show_annotation_name = FALSE,
                            show_legend = FALSE)

  expr_heatmaps[[roi_name]] <- Heatmap(z_mat, name = paste0("z_", roi_name), col = z_col,
    show_heatmap_legend = FALSE,
    top_annotation = top_anno, left_annotation = row_anno,
    row_split = factor(gt$list, levels = names(list_col)),
    cluster_columns = FALSE, cluster_row_slices = FALSE, show_row_dend = FALSE,
    show_row_names = FALSE, row_title = NULL,
    column_split = animal_group$Group, column_gap = unit(1, "mm"),
    column_names_rot = 45, column_names_gp = gpar(fontsize = 7),
    column_title = roi_labels[[roi_name]], column_title_gp = gpar(fontsize = 8))
}

# Draw the three heatmaps of a figure side by side with the shared legends in a strip underneath
draw_heatmap_row <- function(heatmaps, shared_legends, out_base, width, height) {
  for (ext in c("pdf", "png")) {
    out <- paste0(out_base, ".", ext)
    if (ext == "pdf") pdf(out, width = width, height = height) else png(out, width = width, height = height, units = "in", res = 300)

    grid.newpage()
    pushViewport(viewport(layout = grid.layout(2, length(heatmaps), heights = unit(c(1, 0.6), c("null", "in")))))

    for (i in seq_along(heatmaps)) {
      pushViewport(viewport(layout.pos.row = 1, layout.pos.col = i))
      draw(heatmaps[[i]], newpage = FALSE, heatmap_legend_side = "bottom")
      upViewport()
    }

    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = seq_along(heatmaps)))
    draw(shared_legends)
    upViewport(2)
    dev.off()
  }
}

draw_heatmap_row(fc_heatmaps, packLegend(list_legend, direction = "horizontal"),
                 file.path(fig_dir, "fig3_log2FC_heatmaps"), width = 7, height = 6.5)

z_legend <- Legend(col_fun = z_col, title = "Row z-score", direction = "horizontal", legend_width = unit(2.5, "cm"),
                   title_gp = legend_font$title_gp, labels_gp = legend_font$labels_gp)
group_legend <- Legend(labels = names(group_col), title = "Group", legend_gp = gpar(fill = group_col), nrow = 1,
                       title_gp = legend_font$title_gp, labels_gp = legend_font$labels_gp)

draw_heatmap_row(expr_heatmaps, packLegend(group_legend, list_legend, z_legend, direction = "horizontal",
                                           column_gap = unit(8, "mm")),
                 file.path(fig_dir, "fig4_pseudobulk_expression_heatmaps"), width = 7, height = 6.5)

# ---- Figure 5: what happened to each published DEG in the pseudobulk analysis ----
# Each bar is one ROI type's published DEG list, split by what the pseudobulk analysis found for those genes
# The number to the right of each bar is the extra genes found only by the pseudobulk analysis
fate_col <- c("Also found by pseudobulk"             = "#7B3294",
              "Not significant in 4 mice"           = "grey65",
              "No adjusted p-value"                 = "grey85",
              "Below background, not tested"        = "white")

fate_mat <- matrix(0, nrow = length(fate_col), ncol = length(compare_rois),
                   dimnames = list(names(fate_col), compare_rois))

for (roi_name in compare_rois) {
  paper_genes <- gene_tables[[roi_name]] %>% filter(in_paper)
  fate_mat[1, roi_name] <- sum(paper_genes$in_pseudobulk)
  fate_mat[2, roi_name] <- sum(paper_genes$reason_not_in_pseudobulk %in% c("FDR above cutoff", "fold change below cutoff"))
  fate_mat[3, roi_name] <- sum(paper_genes$reason_not_in_pseudobulk %in% "removed by DESeq2 independent filtering")
  fate_mat[4, roi_name] <- sum(paper_genes$reason_not_in_pseudobulk %in% "removed by the background filter")
}

# Show each list as percentages so the short hippocampus list and the long liver lists can be compared
fate_pct <- sweep(fate_mat, 2, colSums(fate_mat), "/") * 100

for (ext in c("pdf", "png")) {
  out <- file.path(fig_dir, paste0("fig5_published_degs_in_pseudobulk.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 3.2) else png(out, width = 7, height = 3.2, units = "in", res = 300)

  par(mar = c(6, 13, 2, 8.5), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)
  bp <- barplot(fate_pct[, rev(compare_rois)], horiz = TRUE, col = fate_col, border = "grey40", lwd = 0.5,
                names.arg = paste0(roi_labels[rev(compare_rois)], "\n(", colSums(fate_mat)[rev(compare_rois)], " published DEGs)"),
                xlab = "Percent of the published DEG list", xlim = c(0, 100),
                main = "What the pseudobulk analysis found for the published DEGs", font.main = 1)

  # Write the gene count inside each piece of the bar when there is room
  for (j in seq_along(bp)) {
    roi_name <- rev(compare_rois)[j]
    left <- 0
    for (i in seq_len(nrow(fate_pct))) {
      if (fate_pct[i, roi_name] >= 6) {
        text(left + fate_pct[i, roi_name] / 2, bp[j], fate_mat[i, roi_name],
             col = if (i == 1) "white" else "black", cex = 0.9)
      } else if (fate_mat[i, roi_name] > 0) {
        # Pieces too thin to hold a number get it written just to their right
        text(left + fate_pct[i, roi_name] + 1, bp[j], fate_mat[i, roi_name], adj = 0,
             col = if (i == 1) fate_col[i] else "grey30", cex = 0.9, font = 2)
      }
      left <- left + fate_pct[i, roi_name]
    }

    # Genes that only the pseudobulk analysis found
    n_new <- overlap_summary$only_pseudobulk[overlap_summary$roi == roi_name]
    new_label <- if (n_new > 1) paste0("+", n_new, " new genes\nfound only by\npseudobulk") else if (n_new == 1) "+1 new gene\nfound only by\npseudobulk" else "No new genes"
    text(102, bp[j], new_label, adj = 0, xpd = TRUE, col = if (n_new > 0) "#E08214" else "grey40", cex = 0.9)
  }

  legend(x = 50, y = par("usr")[3] - 0.3 * diff(par("usr")[3:4]), xjust = 0.5, yjust = 1, xpd = TRUE,
         horiz = TRUE, bty = "n", fill = fate_col, border = "grey40", legend = names(fate_col), cex = 0.85)
  dev.off()
}

cat("Saved figures to", fig_dir, "\n")
