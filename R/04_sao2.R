# Arterial oxygen saturation reported with the index blood gas (labevents itemid 50817, same specimen).
R <- readRDS(file.path(OUT_DIR, "results.rds")); d <- R$data
con <- dbConnect(duckdb()); duckdb_register(con, "sp", data.frame(specimen_id = d$specimen_id))
x <- as.data.table(dbGetQuery(con, sprintf("SELECT specimen_id::BIGINT specimen_id, avg(valuenum::DOUBLE) sao2 FROM %s
  WHERE itemid = '50817' AND valuenum IS NOT NULL AND valuenum <> '' AND specimen_id::BIGINT IN (SELECT specimen_id FROM sp)
  GROUP BY 1", src("hosp/labevents.csv.gz"))))
dbDisconnect(con, shutdown = TRUE)
m <- merge(d[, .(specimen_id, spo2, masked, group)], x, by = "specimen_id")[sao2 >= 50 & sao2 <= 100]
m[, gap := spo2 - sao2]
R$sao2 <- m[, .(n = .N, spo2_med = median(spo2), spo2_q1 = quantile(spo2, .25), spo2_q3 = quantile(spo2, .75),
                sao2_med = median(sao2), sao2_q1 = quantile(sao2, .25), sao2_q3 = quantile(sao2, .75),
                gap_med = median(gap), gap_q1 = quantile(gap, .25), gap_q3 = quantile(gap, .75),
                sao2_ge97 = sum(sao2 >= 97)), keyby = group]
R$sao2_total <- d[, .N, keyby = group]
saveRDS(R, file.path(OUT_DIR, "results.rds"))
