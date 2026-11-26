# Paths and packages. MIMIC_DIR must point to the unpacked MIMIC-IV v3.1 release
# (folders hosp/ and icu/). DATA_DIR holds derived files and is not shared.
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table)
  library(sandwich); library(lmtest); library(WeightIt); library(MatchIt); library(cobalt)
  library(survival); library(cmprsk); library(mice); library(EValue); library(boot)
  library(ggplot2); library(patchwork); library(scales); library(grid)
  library(officer); library(flextable); library(splines)
})
MIMIC_DIR <- Sys.getenv("MIMIC_DIR")
DATA_DIR  <- Sys.getenv("DATA_DIR", "data")
OUT_DIR   <- Sys.getenv("OUT_DIR", "output")
stopifnot(nzchar(MIMIC_DIR), dir.exists(file.path(MIMIC_DIR, "icu")))
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(20261125)
src <- function(f) sprintf("read_csv('%s', header = true, all_varchar = true, sample_size = 20480)",
                           gsub("'", "''", file.path(MIMIC_DIR, f)))
pq  <- function(name) file.path(DATA_DIR, paste0(name, ".parquet"))
