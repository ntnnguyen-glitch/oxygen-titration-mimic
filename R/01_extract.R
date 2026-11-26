# Extract the raw MIMIC-IV elements used in the study into parquet files.
con <- dbConnect(duckdb())
dbExecute(con, "SET threads = 12")
dbExecute(con, "SET memory_limit = '24GB'")
run <- function(sql) invisible(dbExecute(con, sql))

chart_items <- c(223835, 220277, 226732, 224684, 220339, 220052, 220181, 220045,
                 220210, 224690, 223762, 223761, 226512, 226730)
run(sprintf("COPY (
  SELECT stay_id::BIGINT stay_id, charttime::TIMESTAMP t, itemid::INT itemid,
         trim(value) value, try_cast(valuenum AS DOUBLE) v
  FROM %s WHERE itemid IN (%s)) TO '%s' (FORMAT parquet)",
  src("icu/chartevents.csv.gz"), paste(sprintf("'%d'", chart_items), collapse = ","), pq("chart")))

lab_items <- c(50821, 50820, 50818, 50813, 52033, 51222, 50912)
run(sprintf("COPY (
  SELECT subject_id::BIGINT subject_id, try_cast(hadm_id AS BIGINT) hadm_id,
         specimen_id::BIGINT specimen_id, itemid::INT itemid,
         charttime::TIMESTAMP t, try_cast(storetime AS TIMESTAMP) r,
         trim(value) value, try_cast(valuenum AS DOUBLE) v
  FROM %s WHERE itemid IN (%s)) TO '%s' (FORMAT parquet)",
  src("hosp/labevents.csv.gz"), paste(sprintf("'%d'", lab_items), collapse = ","), pq("lab")))

drug_items <- c(221906, 221289, 221749, 222315, 221662,      # vasopressors
                222168, 221668, 225150, 229420)              # sedative infusions
run(sprintf("COPY (
  SELECT stay_id::BIGINT stay_id, itemid::INT itemid, starttime::TIMESTAMP s, endtime::TIMESTAMP e
  FROM %s WHERE itemid IN (%s)) TO '%s' (FORMAT parquet)",
  src("icu/inputevents.csv.gz"), paste(sprintf("'%d'", drug_items), collapse = ","), pq("drug")))

run(sprintf("COPY (
  SELECT stay_id::BIGINT stay_id, starttime::TIMESTAMP s, endtime::TIMESTAMP e
  FROM %s WHERE itemid = '225792') TO '%s' (FORMAT parquet)",
  src("icu/procedureevents.csv.gz"), pq("imv")))

run(sprintf("COPY (
  SELECT i.subject_id::BIGINT subject_id, i.hadm_id::BIGINT hadm_id, i.stay_id::BIGINT stay_id,
         i.first_careunit unit, i.intime::TIMESTAMP intime, i.outtime::TIMESTAMP outtime,
         p.gender sex, p.anchor_age::INT + year(i.intime::TIMESTAMP) - p.anchor_year::INT age,
         p.anchor_year_group period, try_cast(p.dod AS DATE) dod,
         a.race, a.admission_type, try_cast(a.deathtime AS TIMESTAMP) deathtime
  FROM %s i JOIN %s p USING (subject_id) JOIN %s a ON a.hadm_id = i.hadm_id) TO '%s' (FORMAT parquet)",
  src("icu/icustays.csv.gz"), src("hosp/patients.csv.gz"), src("hosp/admissions.csv.gz"), pq("icu")))

run(sprintf("COPY (
  SELECT hadm_id::BIGINT hadm_id, icd_version::INT icd_version, trim(icd_code) icd_code
  FROM %s) TO '%s' (FORMAT parquet)", src("hosp/diagnoses_icd.csv.gz"), pq("dx")))

dbDisconnect(con, shutdown = TRUE)
