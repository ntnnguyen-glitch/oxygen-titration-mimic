# Full pipeline. Set MIMIC_DIR (and optionally DATA_DIR, OUT_DIR) before running:
#   MIMIC_DIR=/path/to/mimic-iv-3.1 Rscript run_all.R
source("R/00_setup.R")
source("R/01_extract.R")
source("R/02_cohort.R")
source("R/03_analysis.R")
source("R/04_sao2.R")
source("R/05_figures.R")
source("R/06_tables.R")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "session_info.txt"))
