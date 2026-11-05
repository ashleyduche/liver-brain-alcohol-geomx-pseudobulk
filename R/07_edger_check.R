# Step 7 runs edgeR on the same pseudobulk counts as DESeq2 to check whether the choice of tool changes the DEGs
# Both tools start from the summed counts made in step 3 and use the same DEG cutoffs
# edgeR uses upper quartile (Q3) normalization and the quasi likelihood F test with robust = TRUE

tool_summary <- tibble()
three_way    <- tibble()
edger_tables <- list()

for (roi_name in names(cfg$rois)) {
  pb_counts <- pseudobulk[[roi_name]]$counts
  pb_group  <- pseudobulk[[roi_name]]$group

  # Remove genes with too few counts to test, then normalize with upper quartile (Q3) scaling
  y <- DGEList(pb_counts, group = pb_group$Group)
  y <- y[filterByExpr(y, group = pb_group$Group), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "upperquartile")

  design <- model.matrix(~ Group, data = pb_group)
  y   <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = 2)

  edger <- topTags(qlf, n = Inf, sort.by = "PValue")$table
  edger <- tibble(gene = rownames(edger), log2FC = edger$logFC, pvalue = edger$PValue, FDR = edger$FDR)
  write_csv(edger, file.path(cfg$paths$results_dir, "edger_check", paste0(roi_name, "_pseudobulk_edgeR.csv")))
  edger_tables[[roi_name]] <- edger

  deseq2 <- read_csv(file.path(cfg$paths$results_dir, "dge_tables", paste0(roi_name, "_pseudobulk.csv")),
                     show_col_types = FALSE)

  # The same DEG rule for both tools
  deseq2_genes <- deseq2 %>% filter(!is.na(FDR), FDR <= cfg$thresholds$fdr, abs(log2FC) > cfg$thresholds$abs_log2fc) %>% pull(gene)
  edger_genes  <- edger  %>% filter(FDR <= cfg$thresholds$fdr, abs(log2FC) > cfg$thresholds$abs_log2fc) %>% pull(gene)

  # Genes that both tools tested and gave an adjusted p value, used to compare effect sizes and p values
  both <- inner_join(deseq2 %>% filter(!is.na(FDR)) %>% select(gene, deseq2_log2FC = log2FC, deseq2_p = pvalue),
                     edger %>% select(gene, edger_log2FC = log2FC, edger_p = pvalue),
                     by = "gene")

  tool_summary <- bind_rows(tool_summary, tibble(
    roi                  = roi_name,
    deseq2_with_fdr      = sum(!is.na(deseq2$FDR)),
    edger_tested         = nrow(edger),
    deseq2_degs          = length(deseq2_genes),
    edger_degs           = length(edger_genes),
    shared               = length(intersect(deseq2_genes, edger_genes)),
    deseq2_only          = length(setdiff(deseq2_genes, edger_genes)),
    edger_only           = length(setdiff(edger_genes, deseq2_genes)),
    log2FC_correlation   = round(cor(both$deseq2_log2FC, both$edger_log2FC), 3),
    pvalue_rank_corr     = round(cor(both$deseq2_p, both$edger_p, method = "spearman"), 3)))

  # For the ROI types in the paper, split every gene by which of the three lists it is in
  if (roi_name %in% names(cfg$paper_sheets)) {
    paper_genes <- read_paper_sheet(cfg$paths$paper_gene_lists, cfg$paper_sheets[[roi_name]])$gene

    three_way <- bind_rows(three_way, tibble(
      roi                   = roi_name,
      paper_degs            = length(paper_genes),
      deseq2_degs           = length(deseq2_genes),
      edger_degs            = length(edger_genes),
      all_three             = length(Reduce(intersect, list(paper_genes, deseq2_genes, edger_genes))),
      paper_and_deseq2_only = length(setdiff(intersect(paper_genes, deseq2_genes), edger_genes)),
      paper_and_edger_only  = length(setdiff(intersect(paper_genes, edger_genes), deseq2_genes)),
      paper_only            = length(setdiff(paper_genes, union(deseq2_genes, edger_genes))),
      deseq2_and_edger_only = length(setdiff(intersect(deseq2_genes, edger_genes), paper_genes)),
      deseq2_only           = length(setdiff(deseq2_genes, union(paper_genes, edger_genes))),
      edger_only            = length(setdiff(edger_genes, union(paper_genes, deseq2_genes)))))
  }
}

write_csv(tool_summary, file.path(cfg$paths$results_dir, "edger_check", "DESeq2_vs_edgeR_summary.csv"))
write_csv(three_way, file.path(cfg$paths$results_dir, "edger_check", "paper_vs_DESeq2_vs_edgeR.csv"))


# ---- Figure 5: DESeq2 compared with edgeR on the same pseudobulk counts ----
# Panel 1 shows the DEG overlap for ROI types with any DEGs and the other panels compare p values gene by gene
tool_col <- c("both tools" = "#7B3294", "DESeq2 only" = "#1B9E77", "edgeR only" = "#E08214", "neither" = "grey80")

has_degs <- tool_summary %>% filter(deseq2_degs + edger_degs > 0)
bar_mat <- t(as.matrix(has_degs[, c("shared", "deseq2_only", "edger_only")]))
colnames(bar_mat) <- sapply(has_degs$roi, function(r) cfg$rois[[r]]$label)
colnames(bar_mat) <- str_replace(colnames(bar_mat), " ", "\n")

for (ext in c("pdf", "png")) {
  out <- file.path(cfg$paths$results_dir, "figures", paste0("fig5_DESeq2_vs_edgeR.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 5.2) else png(out, width = 7, height = 5.2, units = "in", res = 300)

  layout(matrix(c(1, 1, 1, 2, 3, 4), nrow = 2, byrow = TRUE), heights = c(1, 1))
  par(mar = c(3.5, 4, 2, 0.5), mgp = c(2.2, 0.6, 0), cex = 0.7, las = 1)

  bp <- barplot(bar_mat, beside = TRUE, col = tool_col[1:3], border = NA,
                ylim = c(0, max(bar_mat) * 1.15), ylab = "Number of DEGs", mgp = c(3, 1.6, 0),
                main = "Pseudobulk DEGs called by each tool", font.main = 1)
  text(bp, bar_mat, labels = bar_mat, pos = 3, cex = 0.8, xpd = TRUE)
  legend("topright", bty = "n", fill = tool_col[1:3], border = NA, legend = c("Both tools", "DESeq2 only", "edgeR only"))

  for (roi_name in names(cfg$paper_sheets)) {
    deseq2 <- read_csv(file.path(cfg$paths$results_dir, "dge_tables", paste0(roi_name, "_pseudobulk.csv")),
                       show_col_types = FALSE)
    both <- inner_join(deseq2 %>% filter(!is.na(FDR)) %>% select(gene, deseq2_log2FC = log2FC, deseq2_p = pvalue, deseq2_FDR = FDR),
                       edger_tables[[roi_name]] %>% select(gene, edger_log2FC = log2FC, edger_p = pvalue, edger_FDR = FDR),
                       by = "gene")

    deseq2_call <- both$deseq2_FDR <= cfg$thresholds$fdr & abs(both$deseq2_log2FC) > cfg$thresholds$abs_log2fc
    edger_call  <- both$edger_FDR  <= cfg$thresholds$fdr & abs(both$edger_log2FC)  > cfg$thresholds$abs_log2fc
    call <- case_when(deseq2_call & edger_call ~ "both tools", deseq2_call ~ "DESeq2 only",
                      edger_call ~ "edgeR only", TRUE ~ "neither")

    # Draw the genes neither tool calls first so the DEGs sit on top
    draw_order <- order(call != "neither")
    r <- cor(both$deseq2_p, both$edger_p, method = "spearman")

    plot(-log10(both$edger_p[draw_order]), -log10(both$deseq2_p[draw_order]), pch = 16, cex = 0.4,
         col = tool_col[call[draw_order]],
         xlab = expression(-log[10] ~ "p, edgeR"), ylab = expression(-log[10] ~ "p, DESeq2"),
         main = cfg$rois[[roi_name]]$label, font.main = 1)
    abline(0, 1, lty = 2, col = "grey40")
    legend("topleft", bty = "n", legend = paste0("Spearman r = ", sprintf("%.2f", r)))
  }

  dev.off()
}

cat("\nDESeq2 compared with edgeR on the same pseudobulk counts:\n",
    paste(capture.output(as.data.frame(tool_summary)), collapse = "\n"), "\n",
    "\nPublished DEGs compared with both tools:\n",
    paste(capture.output(as.data.frame(three_way)), collapse = "\n"), "\n",
    sep = "")
