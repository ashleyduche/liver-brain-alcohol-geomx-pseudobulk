# Run from the project root with: Rscript run_pipeline.R
source("R/00_setup.R")
source("R/01_read_data.R")
source("R/02_roi_qc.R")
source("R/03_make_pseudobulk.R")
source("R/04_edger_test.R")
source("R/05_compare_paper_lists.R")
source("R/06_publication_figures.R")
source("R/07_deseq2_check.R")

# Save package versions so the run can be reproduced
writeLines(capture.output(sessionInfo()), file.path(cfg$paths$results_dir, "sessionInfo.txt"))

cat("\nDone. See results/\n")
