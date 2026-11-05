# Step 2 sets each ROI's limit of quantification (LOQ) and removes low quality ROIs
# The LOQ is the larger of 2 and the ROI's negative probe count, so a count above it is above background

meta <- meta %>%
  mutate(loq             = pmax(cfg$geomx$min_loq, neg_probe),
         q3              = apply(counts, 2, quantile, probs = 0.75),
         genes_above_loq = colMeans(sweep(counts, 2, loq, ">")))

# An ROI is removed when too few genes are above its LOQ
low_quality <- meta$genes_above_loq < cfg$geomx$roi_min_gene_detection

cat(sprintf("ROI QC: %d of %d ROIs removed (fewer than %.0f%% of genes above LOQ)\n",
            sum(low_quality), nrow(meta), 100 * cfg$geomx$roi_min_gene_detection))

meta   <- meta[!low_quality, ]
counts <- counts[, meta$sample_id]

write_csv(meta, file.path(cfg$paths$results_dir, "qc", "roi_qc.csv"))

cat("ROIs per animal and ROI type:\n",
    paste(capture.output(table(meta$animal, paste(meta$region, meta$pathology, sep = "_"))), collapse = "\n"), "\n",
    sep = "")
