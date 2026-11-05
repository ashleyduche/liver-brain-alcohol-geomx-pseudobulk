# Step 1 reads the GEO metadata and raw counts and lines them up

# The metadata sheet starts with notes, so the real header is the "*library name" row
raw_meta <- read_excel(cfg$paths$metadata_xlsx, sheet = cfg$paths$metadata_sheet,
                       col_names = FALSE, .name_repair = "minimal")
header_row <- which(raw_meta[[1]] == "*library name")
stopifnot(length(header_row) == 1)
colnames(raw_meta) <- as.character(raw_meta[header_row, ])

# Keep one row per ROI and pull the animal ID out of each sample name
meta <- raw_meta %>%
  select(`*library name`, `**tissue`, treatment, region, pathology) %>%   # the sheet has blank and duplicate headers
  dplyr::slice((header_row + 1):n()) %>%
  filter(!is.na(`**tissue`)) %>%
  transmute(
    sample_id = `*library name`,
    tissue    = `**tissue`,
    region,
    pathology,
    animal    = str_extract(sample_id, "[0-9]{4}"),
    Group     = factor(if_else(tolower(treatment) == "ethanol", "Alcohol", "Control"),
                       levels = c("Control", "Alcohol"))
  )

# Read the counts and set the negative probe row aside, since it measures background rather than a gene
counts <- read.csv(cfg$paths$raw_counts_csv, row.names = 1, check.names = FALSE)
neg_probe <- unlist(counts[cfg$paths$negative_probe, ])
counts <- counts[rownames(counts) != cfg$paths$negative_probe, ]
counts <- as.matrix(counts)

# DESeq2 needs raw integer counts, so check that no counts were normalized or rounded before
stopifnot(all(counts == round(counts)))
storage.mode(counts) <- "integer"

# Put the count columns in the same order as the metadata rows
stopifnot(setequal(meta$sample_id, colnames(counts)))
counts <- counts[, meta$sample_id]
meta$neg_probe <- as.numeric(neg_probe[meta$sample_id])

cat(sprintf("Read %d genes and %d ROIs from %d animals\n", nrow(counts), ncol(counts), n_distinct(meta$animal)),
    "Animals per group:\n",
    paste(capture.output(table(distinct(meta, animal, Group)$Group)), collapse = "\n"), "\n",
    sep = "")
