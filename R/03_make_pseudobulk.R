# Step 3 builds one pseudobulk sample per animal for each ROI type
# The ROIs from the same animal are not independent, so their raw counts are summed and the animal becomes the sample
# Counts are summed rather than averaged, which keeps them as counts for DESeq2
# The negative probe counts are summed the same way, giving each mouse its own background level

pseudobulk <- list()

for (roi_name in names(cfg$rois)) {
  # Pick the ROIs of this type that passed QC
  roi_meta   <- meta[meta$roi_type == roi_name, ]
  roi_counts <- counts[, roi_meta$sample_id]

  # Sum the ROI counts for each animal
  animals <- sort(unique(roi_meta$animal))
  pb_counts <- matrix(0L, nrow = nrow(roi_counts), ncol = length(animals),
                      dimnames = list(rownames(roi_counts), animals))

  pb_negprobe <- setNames(numeric(length(animals)), animals)

  for (a in animals) {
    pb_counts[, a]  <- rowSums(roi_counts[, roi_meta$animal == a, drop = FALSE])
    pb_negprobe[a]  <- sum(roi_meta$neg_probe[roi_meta$animal == a])
  }

  # Each animal's group, in the same order as the pseudobulk columns
  pb_group <- roi_meta %>% distinct(animal, Group) %>% arrange(animal)
  stopifnot(identical(pb_group$animal, colnames(pb_counts)))

  pseudobulk[[roi_name]] <- list(counts = pb_counts, group = pb_group, negprobe = pb_negprobe)

  write_csv(as_tibble(pb_counts, rownames = "gene"),
            file.path(cfg$paths$results_dir, "pseudobulk_counts", paste0(roi_name, ".csv")))

  cat(sprintf("%-16s %2d ROIs summed into %d animals\n", roi_name, nrow(roi_meta), length(animals)))
}
