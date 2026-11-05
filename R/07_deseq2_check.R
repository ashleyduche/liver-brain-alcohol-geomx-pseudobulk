# Step 7 runs DESeq2 on the same pseudobulk counts as edgeR to check whether the choice of tool changes the DEGs
# Both tools start from the summed counts made in step 3 and use the same DEG cutoffs
# DESeq2 is run with its defaults, median of ratios normalization, the Wald test and independent filtering

tool_summary <- tibble()
deseq2_tables <- list()

for (roi_name in names(cfg$rois)) {
  pb_counts <- pseudobulk[[roi_name]]$counts
  pb_group  <- as.data.frame(pseudobulk[[roi_name]]$group)
  rownames(pb_group) <- pb_group$animal

  dds <- DESeqDataSetFromMatrix(countData = pb_counts, colData = pb_group, design = ~ Group)
  dds <- DESeq(dds, quiet = TRUE)

  # alpha tells independent filtering which FDR cutoff the results will be judged at
  res <- results(dds, contrast = c("Group", "Alcohol-Treated", "Control"), alpha = cfg$thresholds$fdr)

  deseq2 <- tibble(gene = rownames(res), log2FC = res$log2FoldChange, pvalue = res$pvalue, FDR = res$padj) %>%
    arrange(pvalue)
  write_csv(deseq2, file.path(cfg$paths$results_dir, "deseq2_check", paste0(roi_name, "_pseudobulk_DESeq2.csv")))
  deseq2_tables[[roi_name]] <- deseq2

  edger <- read_csv(file.path(cfg$paths$results_dir, "dge_tables", paste0(roi_name, "_pseudobulk.csv")),
                    show_col_types = FALSE)

  # The same DEG rule for both tools
  edger_genes  <- edger  %>% filter(FDR <= cfg$thresholds$fdr, abs(log2FC) > cfg$thresholds$abs_log2fc) %>% pull(gene)
  deseq2_genes <- deseq2 %>% filter(FDR <= cfg$thresholds$fdr, abs(log2FC) > cfg$thresholds$abs_log2fc) %>% pull(gene)

  # Genes that both tools tested and gave an adjusted p value, used to compare effect sizes and p values
  both <- inner_join(edger %>% select(gene, edger_log2FC = log2FC, edger_p = pvalue),
                     deseq2 %>% filter(!is.na(FDR)) %>% select(gene, deseq2_log2FC = log2FC, deseq2_p = pvalue),
                     by = "gene")

  tool_summary <- bind_rows(tool_summary, tibble(
    roi                  = roi_name,
    edger_tested         = nrow(edger),
    deseq2_tested        = sum(!is.na(deseq2$FDR)),
    edger_degs           = length(edger_genes),
    deseq2_degs          = length(deseq2_genes),
    shared               = length(intersect(edger_genes, deseq2_genes)),
    edger_only           = length(setdiff(edger_genes, deseq2_genes)),
    deseq2_only          = length(setdiff(deseq2_genes, edger_genes)),
    log2FC_correlation   = round(cor(both$edger_log2FC, both$deseq2_log2FC), 3),
    pvalue_rank_corr     = round(cor(both$edger_p, both$deseq2_p, method = "spearman"), 3)))
}

write_csv(tool_summary, file.path(cfg$paths$results_dir, "deseq2_check", "edgeR_vs_DESeq2_summary.csv"))

# How each tool's DEGs line up with the published lists
paper_vs_tools <- tibble()

for (roi_name in names(cfg$paper_sheets)) {
  paper_genes <- read_csv(file.path(cfg$paths$results_dir, "comparison", paste0(roi_name, "_gene_comparison.csv")),
                          show_col_types = FALSE) %>%
    filter(in_paper) %>%
    pull(gene)

  edger_genes  <- read_csv(file.path(cfg$paths$results_dir, "deg_lists", paste0(roi_name, "_DEGs.csv")),
                          show_col_types = FALSE) %>% pull(gene)
  deseq2_genes <- deseq2_tables[[roi_name]] %>%
    filter(FDR <= cfg$thresholds$fdr, abs(log2FC) > cfg$thresholds$abs_log2fc) %>%
    pull(gene)

  paper_vs_tools <- bind_rows(paper_vs_tools, tibble(
    roi               = roi_name,
    paper_degs        = length(paper_genes),
    edger_degs        = length(edger_genes),
    edger_in_paper    = length(intersect(edger_genes, paper_genes)),
    deseq2_degs       = length(deseq2_genes),
    deseq2_in_paper   = length(intersect(deseq2_genes, paper_genes))))
}

write_csv(paper_vs_tools, file.path(cfg$paths$results_dir, "deseq2_check", "paper_vs_edgeR_and_DESeq2.csv"))


# ---- Figure 5: edgeR compared with DESeq2 on the same pseudobulk counts ----
# Panel 1 shows the DEG overlap for ROI types with any DEGs and the other panels compare p values gene by gene
tool_col <- c("both tools" = "#7B3294", "edgeR only" = "#E08214", "DESeq2 only" = "#1B9E77", "neither" = "grey80")

has_degs <- tool_summary %>% filter(edger_degs + deseq2_degs > 0)
bar_mat <- t(as.matrix(has_degs[, c("shared", "edger_only", "deseq2_only")]))
colnames(bar_mat) <- sapply(has_degs$roi, function(r) cfg$rois[[r]]$label)
colnames(bar_mat) <- str_replace(colnames(bar_mat), " ", "\n")

for (ext in c("pdf", "png")) {
  out <- file.path(cfg$paths$results_dir, "figures", paste0("fig5_edgeR_vs_DESeq2.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 5.2) else png(out, width = 7, height = 5.2, units = "in", res = 300)

  layout(matrix(c(1, 1, 1, 2, 3, 4), nrow = 2, byrow = TRUE), heights = c(1, 1))
  par(mar = c(3.5, 4, 2, 0.5), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)

  bp <- barplot(bar_mat, beside = TRUE, col = tool_col[1:3], border = NA,
                ylim = c(0, max(bar_mat) * 1.15), ylab = "Number of DEGs", mgp = c(3, 1.6, 0),
                main = "Pseudobulk DEGs called by each tool", font.main = 1)
  text(bp, bar_mat, labels = bar_mat, pos = 3, cex = 0.8, xpd = TRUE)
  legend("topright", bty = "n", fill = tool_col[1:3], border = NA, legend = c("Both tools", "edgeR only", "DESeq2 only"))

  for (roi_name in names(cfg$paper_sheets)) {
    edger <- read_csv(file.path(cfg$paths$results_dir, "dge_tables", paste0(roi_name, "_pseudobulk.csv")),
                      show_col_types = FALSE)
    both <- inner_join(edger %>% select(gene, edger_log2FC = log2FC, edger_p = pvalue, edger_FDR = FDR),
                       deseq2_tables[[roi_name]] %>% select(gene, deseq2_log2FC = log2FC, deseq2_p = pvalue, deseq2_FDR = FDR),
                       by = "gene") %>%
      filter(!is.na(deseq2_p))

    edger_call  <- both$edger_FDR <= cfg$thresholds$fdr & abs(both$edger_log2FC) > cfg$thresholds$abs_log2fc
    deseq2_call <- !is.na(both$deseq2_FDR) & both$deseq2_FDR <= cfg$thresholds$fdr & abs(both$deseq2_log2FC) > cfg$thresholds$abs_log2fc
    call <- case_when(edger_call & deseq2_call ~ "both tools", edger_call ~ "edgeR only",
                      deseq2_call ~ "DESeq2 only", TRUE ~ "neither")

    # Draw the genes neither tool calls first so the DEGs sit on top
    draw_order <- order(call != "neither")
    r <- cor(both$edger_p, both$deseq2_p, method = "spearman")

    plot(-log10(both$edger_p[draw_order]), -log10(both$deseq2_p[draw_order]), pch = 16, cex = 0.4,
         col = tool_col[call[draw_order]],
         xlab = expression(-log[10] ~ "p, edgeR"), ylab = expression(-log[10] ~ "p, DESeq2"),
         main = cfg$rois[[roi_name]]$label, font.main = 1)
    abline(0, 1, lty = 2, col = "grey40")
    legend("topleft", bty = "n", legend = paste0("Spearman r = ", sprintf("%.2f", r)))
  }

  dev.off()
}

cat("\nedgeR compared with DESeq2 on the same pseudobulk counts:\n",
    paste(capture.output(as.data.frame(tool_summary)), collapse = "\n"), "\n",
    "\nPublished DEGs found by each tool:\n",
    paste(capture.output(as.data.frame(paper_vs_tools)), collapse = "\n"), "\n",
    sep = "")
