# Step 7 compares the pseudobulk DEGs with the published DEG lists for the three ROI types in the paper
# Both come from DESeq2, but the published lists use each ROI as a sample and the pseudobulk uses each mouse

# Read one sheet of the paper workbook, starting from its "Genes" header row
read_paper_sheet <- function(path, sheet) {
  raw <- read_excel(path, sheet = sheet, col_names = FALSE, .name_repair = "minimal")
  header_row <- which(raw[[1]] == "Genes")
  stopifnot(length(header_row) == 1)

  tibble(gene        = raw[[1]][(header_row + 1):nrow(raw)],
         paper_log2FC = as.numeric(raw[[2]][(header_row + 1):nrow(raw)]),
         paper_padj   = as.numeric(raw[[3]][(header_row + 1):nrow(raw)])) %>%
    filter(!is.na(gene)) %>%
    distinct(gene, .keep_all = TRUE)
}

overlap_summary <- tibble()

for (roi_name in names(cfg$paper_sheets)) {
  paper <- read_paper_sheet(cfg$paths$paper_gene_lists, cfg$paper_sheets[[roi_name]])
  tab   <- read_csv(file.path(cfg$paths$results_dir, "dge_tables", paste0(roi_name, "_pseudobulk.csv")),
                    show_col_types = FALSE)
  degs  <- read_csv(file.path(cfg$paths$results_dir, "deg_lists", paste0(roi_name, "_DEGs.csv")),
                    show_col_types = FALSE)

  shared          <- intersect(paper$gene, degs$gene)
  only_paper      <- setdiff(paper$gene, degs$gene)
  only_pseudobulk <- setdiff(degs$gene, paper$gene)

  # One row per gene in either list, with both sets of results side by side
  gene_table <- tibble(gene = union(paper$gene, degs$gene)) %>%
    left_join(paper, by = "gene") %>%
    left_join(tab %>% select(gene, pb_log2FC = log2FC, pb_pvalue = pvalue, pb_FDR = FDR), by = "gene") %>%
    mutate(in_paper      = gene %in% paper$gene,
           in_pseudobulk = gene %in% degs$gene,
           list          = case_when(in_paper & in_pseudobulk ~ "both",
                                     in_paper                 ~ "paper only",
                                     TRUE                     ~ "pseudobulk only"),
           # Why a paper DEG is not a pseudobulk DEG
           reason_not_in_pseudobulk = case_when(
             in_pseudobulk                    ~ NA_character_,
             !gene %in% rownames(counts)      ~ "not in GEO counts",
             !gene %in% tab$gene              ~ "removed by the background filter",
             is.na(pb_FDR)                    ~ "removed by DESeq2 independent filtering",
             pb_FDR > cfg$thresholds$fdr      ~ "FDR above cutoff",
             TRUE                             ~ "fold change below cutoff"),
           same_direction = sign(paper_log2FC) == sign(pb_log2FC)) %>%
    arrange(factor(list, levels = c("both", "paper only", "pseudobulk only")), pb_FDR)

  write_csv(gene_table, file.path(cfg$paths$results_dir, "comparison", paste0(roi_name, "_gene_comparison.csv")))

  # Paper DEGs that were tested in the pseudobulk model, used for the fold change agreement
  tested <- gene_table %>% filter(in_paper, !is.na(pb_log2FC))
  r <- cor(tested$paper_log2FC, tested$pb_log2FC)

  reasons <- gene_table %>% filter(list == "paper only") %>% count(reason_not_in_pseudobulk)

  overlap_summary <- bind_rows(overlap_summary, tibble(
    roi                       = roi_name,
    paper_degs                = nrow(paper),
    pseudobulk_degs           = nrow(degs),
    shared                    = length(shared),
    only_paper                = length(only_paper),
    only_pseudobulk           = length(only_pseudobulk),
    shared_same_direction     = sum(gene_table$same_direction[gene_table$list == "both"]),
    paper_degs_tested         = nrow(tested),
    paper_degs_same_direction = sum(tested$same_direction),
    log2FC_correlation        = round(r, 3),
    paper_only_fdr_above      = sum(reasons$n[reasons$reason_not_in_pseudobulk == "FDR above cutoff"]),
    paper_only_fc_below       = sum(reasons$n[reasons$reason_not_in_pseudobulk == "fold change below cutoff"]),
    paper_only_indep_filter   = sum(reasons$n[reasons$reason_not_in_pseudobulk == "removed by DESeq2 independent filtering"]),
    paper_only_background     = sum(reasons$n[reasons$reason_not_in_pseudobulk == "removed by the background filter"]),
    paper_only_not_in_counts  = sum(reasons$n[reasons$reason_not_in_pseudobulk == "not in GEO counts"])))
}

write_csv(overlap_summary, file.path(cfg$paths$results_dir, "comparison", "overlap_summary.csv"))

cat("\nPaper DEG lists compared with pseudobulk DEGs:\n",
    paste(capture.output(as.data.frame(overlap_summary %>% select(roi:shared_same_direction))), collapse = "\n"), "\n",
    "\nPaper DEGs tested in the pseudobulk model:\n",
    paste(capture.output(as.data.frame(overlap_summary %>% select(roi, paper_degs_tested:paper_only_not_in_counts))), collapse = "\n"), "\n",
    sep = "")
