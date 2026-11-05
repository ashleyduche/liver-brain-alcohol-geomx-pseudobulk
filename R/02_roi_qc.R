# Step 2 checks the quality of every ROI before any counts are summed
# GeoMx measures background with negative control probes, so each ROI's signal is compared with its own background
# An ROI is removed only for a clear technical failure, and unusual ROIs are flagged for a closer look

# Give each ROI its ROI type name from config.yml
meta$roi_type <- NA_character_
for (roi_name in names(cfg$rois)) {
  roi_def <- cfg$rois[[roi_name]]
  keep_roi <- meta$tissue == roi_def$tissue & meta$region == roi_def$region
  if (!is.null(roi_def$pathology)) keep_roi <- keep_roi & meta$pathology == roi_def$pathology
  meta$roi_type[keep_roi] <- roi_name
}
stopifnot(!any(is.na(meta$roi_type)))

# Library size, upper quartile (Q3), genes with zero counts, and signal over background for each ROI
meta$library_size   <- colSums(counts)
meta$q3             <- apply(counts, 2, quantile, probs = 0.75)
meta$genes_zero     <- colSums(counts == 0)
meta$q3_to_negprobe <- meta$q3 / meta$neg_probe

# Robust z score within each ROI type, using the median and MAD so one odd ROI does not hide itself
robust_z <- function(x) (x - median(x)) / mad(x)

roi_qc <- meta %>%
  group_by(roi_type) %>%
  mutate(library_size_z   = round(robust_z(log2(library_size)), 2),
         q3_to_negprobe_z = round(robust_z(q3_to_negprobe), 2)) %>%
  ungroup() %>%
  mutate(fail_background = q3_to_negprobe <= cfg$qc$min_q3_to_negprobe,
         flag_outlier    = abs(library_size_z) > cfg$qc$outlier_z | abs(q3_to_negprobe_z) > cfg$qc$outlier_z)

write_csv(roi_qc, file.path(cfg$paths$results_dir, "qc", "roi_qc.csv"))

# Remove ROIs whose signal is not above background, which is a technical failure
meta   <- meta[!roi_qc$fail_background, ]
counts <- counts[, meta$sample_id]

roi_qc_summary <- roi_qc %>%
  group_by(roi_type) %>%
  summarise(rois                  = n(),
            mice                  = n_distinct(animal),
            min_rois_per_mouse    = min(table(animal)),
            median_library_size   = median(library_size),
            median_q3_to_negprobe = round(median(q3_to_negprobe), 2),
            genes_with_zero_count = sum(genes_zero),
            removed               = sum(fail_background),
            flagged               = sum(flag_outlier))

write_csv(roi_qc_summary, file.path(cfg$paths$results_dir, "qc", "roi_qc_summary.csv"))

cat("\nROI QC by ROI type:\n",
    paste(capture.output(as.data.frame(roi_qc_summary)), collapse = "\n"), "\n",
    sep = "")


# ---- Supplementary Figure 1: ROI QC ----
# Left panel shows library size per ROI and right panel shows Q3 signal against negative probe background
roi_order  <- names(cfg$rois)
roi_short  <- c(plaqueCortex = "Plaque-bearing\ncortex", nonplaqueCortex = "Plaque-free\ncortex",
                plaqueHippo = "Plaque-bearing\nhippocampus", nonplaqueHippo = "Plaque-free\nhippocampus",
                periportal = "Periportal\nliver", perivenous = "Perivenous\nliver")
animal_col <- c("6876" = "grey20", "6880" = "grey60", "6868" = "#1B9E77", "6870" = "#66C2A5")

for (ext in c("pdf", "png")) {
  out <- file.path(cfg$paths$results_dir, "figures", "supplementary", paste0("figS1_roi_qc.", ext))
  if (ext == "pdf") pdf(out, width = 7, height = 3.4) else png(out, width = 7, height = 3.4, units = "in", res = 300)

  layout(matrix(1:2, nrow = 1), widths = c(1.35, 1))
  par(mar = c(5.5, 4, 2, 0.5), mgp = c(2.4, 0.6, 0), cex = 0.7, las = 1)

  x_pos <- match(roi_qc$roi_type, roi_order) + (match(roi_qc$animal, names(animal_col)) - 2.5) * 0.15
  plot(x_pos, roi_qc$library_size / 1e6, pch = 16, col = animal_col[roi_qc$animal], xaxt = "n",
       xlim = c(0.5, length(roi_order) + 0.5), xlab = "", ylab = "Library size (million counts)",
       main = "Counts per ROI", font.main = 1)
  axis(1, at = seq_along(roi_order), labels = roi_short[roi_order], las = 2, cex.axis = 0.8)
  legend("topleft", bty = "n", pch = 16, col = animal_col, cex = 0.85,
         legend = c("6876 control", "6880 control", "6868 alcohol", "6870 alcohol"))

  par(mar = c(5.5, 4, 2, 1))
  tissue_col <- c(brain = "#7B3294", liver = "#E08214")
  lims <- range(c(roi_qc$neg_probe, roi_qc$q3))
  plot(roi_qc$neg_probe, roi_qc$q3, pch = 16, col = tissue_col[roi_qc$tissue], log = "xy", xlim = lims, ylim = lims,
       xlab = "Negative probe count", ylab = "Q3 count", main = "Signal over background", font.main = 1)
  abline(0, 1, lty = 2, col = "grey40")
  legend("topleft", bty = "n", pch = 16, col = tissue_col, legend = c("Brain", "Liver"), cex = 0.85)
  text(lims[2] * 0.95, lims[2] * 0.6, "Q3 = background", adj = c(1, 0.5), cex = 0.8, col = "grey40")
  dev.off()
}
