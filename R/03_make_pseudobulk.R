# Step 3 builds one pseudobulk sample per animal for each ROI type
# The ROIs from the same animal are not independent, so their counts are summed and the animal becomes the sample

pseudobulk <- list()

for (roi_name in names(cfg$rois)) {
  roi_def <- cfg$rois[[roi_name]]

  # Pick the ROIs of this type
  keep_roi <- meta$tissue == roi_def$tissue & meta$region == roi_def$region
  if (!is.null(roi_def$pathology)) keep_roi <- keep_roi & meta$pathology == roi_def$pathology
  roi_meta   <- meta[keep_roi, ]
  roi_counts <- counts[, roi_meta$sample_id]

  # Keep genes that are above the LOQ in at least 10% of these ROIs
  above_loq <- sweep(roi_counts, 2, roi_meta$loq, ">")
  keep_gene <- rowMeans(above_loq) >= cfg$geomx$gene_detection_rate
  roi_counts <- roi_counts[keep_gene, ]

  # Sum the ROI counts for each animal
  animals <- sort(unique(roi_meta$animal))
  pb_counts <- matrix(0L, nrow = nrow(roi_counts), ncol = length(animals),
                      dimnames = list(rownames(roi_counts), animals))

  for (a in animals) {
    pb_counts[, a] <- rowSums(roi_counts[, roi_meta$animal == a, drop = FALSE])
  }

  # Each animal's group, in the same order as the pseudobulk columns
  pb_group <- roi_meta %>% distinct(animal, Group) %>% arrange(animal)
  stopifnot(identical(pb_group$animal, colnames(pb_counts)))

  pseudobulk[[roi_name]] <- list(counts = pb_counts, group = pb_group)

  write_csv(as_tibble(pb_counts, rownames = "gene"),
            file.path(cfg$paths$results_dir, "pseudobulk_counts", paste0(roi_name, ".csv")))

  cat(sprintf("%-16s %2d ROIs summed into %d animals, %5d of %5d genes above LOQ\n",
              roi_name, nrow(roi_meta), length(animals), sum(keep_gene), length(keep_gene)))
}
