# Build the analytic cohort: one index arterial sample per patient.
con <- dbConnect(duckdb())
dbExecute(con, "SET threads = 12")
q   <- function(sql) dbGetQuery(con, sql)
run <- function(sql) invisible(dbExecute(con, sql))
rd  <- function(name) sprintf("read_parquet('%s')", pq(name))

run(sprintf("CREATE TABLE icu AS SELECT * FROM %s WHERE age >= 18", rd("icu")))
run(sprintf("CREATE VIEW drug AS SELECT * FROM %s", rd("drug")))
run(sprintf("CREATE VIEW imv AS SELECT * FROM %s", rd("imv")))
run(sprintf("CREATE TABLE ch AS SELECT * FROM %s", rd("chart")))
series <- function(name, items, lo, hi, scale_fraction = FALSE) {
  val <- if (scale_fraction) "CASE WHEN v <= 1 THEN v * 100 ELSE v END" else "v"
  run(sprintf("CREATE TABLE %s AS SELECT stay_id, t, median(x) x FROM
    (SELECT stay_id, t, %s x FROM ch WHERE itemid IN (%s)) WHERE x BETWEEN %s AND %s GROUP BY ALL",
    name, val, paste(items, collapse = ","), lo, hi))
}
series("fio", 223835, 21, 100, scale_fraction = TRUE)
series("spo", 220277, 50, 100)
series("vt", 224684, 150, 1200)
series("peep", 220339, 0, 35)
series("map", c(220052, 220181), 25, 180)
series("hr", 220045, 20, 250)
series("rr", c(220210, 224690), 3, 70)
run("CREATE TABLE temp AS SELECT stay_id, t, median(x) x FROM (
       SELECT stay_id, t, v x FROM ch WHERE itemid = 223762 AND v BETWEEN 30 AND 44
       UNION ALL SELECT stay_id, t, (v - 32) / 1.8 FROM ch WHERE itemid = 223761 AND v BETWEEN 86 AND 111)
     GROUP BY ALL")
run("CREATE TABLE dev AS SELECT stay_id, t, bool_or(value = 'Endotracheal tube') ett
     FROM ch WHERE itemid = 226732 AND value IS NOT NULL GROUP BY ALL")
run("CREATE TABLE anthro AS SELECT stay_id,
       median(v) FILTER (WHERE itemid = 226730 AND v BETWEEN 120 AND 220) height,
       first(v ORDER BY t) FILTER (WHERE itemid = 226512 AND v BETWEEN 30 AND 300) weight
     FROM ch WHERE itemid IN (226730, 226512) GROUP BY stay_id")

# Arterial specimens: specimen type ART. with PaO2; storage time taken from the PaO2 row.
run(sprintf("CREATE TABLE gas AS SELECT subject_id, any_value(hadm_id) hadm_id, specimen_id, min(t) t,
       max(r) FILTER (WHERE itemid = 50821) r,
       max(v) FILTER (WHERE itemid = 50821) pao2, max(v) FILTER (WHERE itemid = 50820) ph,
       max(v) FILTER (WHERE itemid = 50818) paco2, max(v) FILTER (WHERE itemid = 50813) lactate
     FROM %s WHERE itemid IN (50821, 50820, 50818, 50813, 52033)
     GROUP BY subject_id, specimen_id
     HAVING bool_or(itemid = 52033 AND value = 'ART.') AND max(v) FILTER (WHERE itemid = 50821) IS NOT NULL", rd("lab")))
run(sprintf("CREATE TABLE blood AS SELECT subject_id, t, itemid, v FROM %s
     WHERE itemid IN (51222, 50912) AND v IS NOT NULL", rd("lab")))

# Candidate samples: PaO2 >120 and <=650 mm Hg, drawn in the ICU, result stored within 60 min.
run("CREATE TABLE obs AS SELECT i.subject_id, i.stay_id, i.intime, i.outtime, i.deathtime,
       g.specimen_id, g.t, g.r, g.pao2, g.ph, g.paco2, g.lactate
     FROM icu i JOIN gas g ON g.subject_id = i.subject_id AND (g.hadm_id IS NULL OR g.hadm_id = i.hadm_id)
      AND g.t >= i.intime AND g.t < i.outtime
     WHERE g.pao2 > 120 AND g.pao2 <= 650 AND g.r >= g.t AND g.r <= least(i.outtime, g.t + INTERVAL 60 MINUTE)")

# Gates applied at the time of sampling, in the order reported in figure 1.
run("CREATE TABLE gated AS SELECT o.*, d.t dt, d.ett, v.t vtt, f.t ft, f.x fio, s.t st, s.x spo2
     FROM obs o
     ASOF LEFT JOIN dev d ON o.stay_id = d.stay_id AND o.t >= d.t
     ASOF LEFT JOIN vt v  ON o.stay_id = v.stay_id AND o.t >= v.t
     ASOF LEFT JOIN fio f ON o.stay_id = f.stay_id AND o.t >= f.t
     ASOF LEFT JOIN spo s ON o.stay_id = s.stay_id AND o.t >= s.t")
run("CREATE TABLE gated2 AS SELECT *,
       coalesce(ett AND dt >= t - INTERVAL 4 HOUR, false) g_tube,
       coalesce(vtt >= t - INTERVAL 2 HOUR, false) g_vol,
       coalesce(ft >= t - INTERVAL 1 HOUR AND fio >= 40, false) g_oxy,
       coalesce(st >= t - INTERVAL 15 MINUTE, false) g_sat
     FROM gated")
run("CREATE TABLE gated3 AS SELECT g.*,
       NOT EXISTS (SELECT 1 FROM fio x WHERE x.stay_id = g.stay_id AND x.t > g.t AND x.t <= g.r AND x.x <> g.fio)
       AND NOT EXISTS (SELECT 1 FROM dev z WHERE z.stay_id = g.stay_id AND NOT z.ett AND z.t > g.t AND z.t <= g.r) g_stable
     FROM gated2 g WHERE g_tube AND g_vol AND g_oxy AND g_sat")

flow <- list()
flow$adult_stays   <- q("SELECT count(*) n FROM icu")$n
flow$hyperox_stays <- q("SELECT count(DISTINCT stay_id) n FROM obs")$n
flow$hyperox_pts   <- q("SELECT count(DISTINCT subject_id) n FROM obs")$n
flow$tube   <- q("SELECT count(DISTINCT subject_id) n FROM gated2 WHERE g_tube")$n
flow$volume <- q("SELECT count(DISTINCT subject_id) n FROM gated2 WHERE g_tube AND g_vol")$n
flow$oxygen <- q("SELECT count(DISTINCT subject_id) n FROM gated2 WHERE g_tube AND g_vol AND g_oxy")$n
flow$paired <- q("SELECT count(DISTINCT subject_id) n FROM gated3")$n
flow$stable <- q("SELECT count(DISTINCT subject_id) n FROM gated3 WHERE g_stable")$n

# First qualifying sample of each patient (earliest ICU stay, earliest sample); saturation is
# applied afterwards so that the choice of index sample does not depend on the exposure.
run("CREATE TABLE idx AS SELECT * FROM gated3 WHERE g_stable
     QUALIFY row_number() OVER (PARTITION BY subject_id ORDER BY intime, t, r, specimen_id) = 1")
flow$sat_lt92 <- q("SELECT count(*) n FROM idx WHERE spo2 < 92")$n
run("DELETE FROM idx WHERE spo2 < 92")
flow$final <- q("SELECT count(*) n FROM idx")$n

# End of observation: ICU exit, first non-tube device after the result, or death.
run("CREATE TABLE idx2 AS SELECT i.*, least(i.outtime, coalesce(i.deathtime, i.outtime),
       coalesce((SELECT min(z.t) FROM dev z WHERE z.stay_id = i.stay_id AND NOT z.ett AND z.t > i.r), i.outtime)) stop
     FROM idx i")

# Covariates measured before sampling.
lastv <- function(tab, hours, name) sprintf("(SELECT x FROM %s w WHERE w.stay_id = i.stay_id AND w.t <= i.t
   AND w.t >= i.t - INTERVAL %d HOUR ORDER BY w.t DESC LIMIT 1) %s", tab, hours, name)
lastlab <- function(item, name) sprintf("(SELECT v FROM blood b WHERE b.subject_id = i.subject_id AND b.itemid = %d
   AND b.t <= i.t AND b.t >= i.t - INTERVAL 24 HOUR ORDER BY b.t DESC LIMIT 1) %s", item, name)
run(sprintf("CREATE TABLE cov AS SELECT i.stay_id, %s, %s, %s, %s, %s, %s, %s,
     EXISTS (SELECT 1 FROM drug d WHERE d.stay_id = i.stay_id AND d.itemid IN (221906,221289,221749,222315,221662)
             AND d.s <= i.t AND d.e >= i.t) vaso,
     EXISTS (SELECT 1 FROM drug d WHERE d.stay_id = i.stay_id AND d.itemid IN (222168,221668,225150,229420)
             AND d.s <= i.t AND d.e >= i.t) sedation,
     (SELECT max(m.s) FROM imv m WHERE m.stay_id = i.stay_id AND m.s <= i.t AND (m.e IS NULL OR m.e >= i.t)) imv_start
     FROM idx2 i", lastv("peep", 4, "peep"), lastv("map", 2, "map"), lastv("hr", 2, "hr"), lastv("rr", 2, "rr"),
     lastv("temp", 4, "temp"), lastlab(51222, "hb"), lastlab(50912, "creat")))

# Outcomes: FiO2 entries after result storage, up to 12 hours and before the end of observation.
run("CREATE TABLE fu AS SELECT i.stay_id, i.r, i.stop, i.fio fio0, f.t, f.x,
       date_diff('second', i.r, f.t) / 3600.0 h
     FROM idx2 i JOIN fio f ON f.stay_id = i.stay_id AND f.t > i.r AND f.t < i.stop
      AND f.t <= i.r + INTERVAL 12 HOUR")
out <- q("SELECT i.stay_id,
   date_diff('second', i.r, least(i.stop, i.r + INTERVAL 12 HOUR)) / 3600.0 fu_h,
   min(h) FILTER (WHERE fio0 - x >= 5) t_red,
   min(h) FILTER (WHERE fio0 - x >= 10) t_red10,
   min(h) rec_first
 FROM idx2 i LEFT JOIN fu USING (stay_id) GROUP BY i.stay_id, i.r, i.stop")
locf <- q("SELECT i.stay_id, (SELECT x FROM fio f WHERE f.stay_id = i.stay_id AND f.t <= i.r + INTERVAL 4 HOUR
             AND f.t < i.stop ORDER BY f.t DESC LIMIT 1) fio4,
           i.stop > i.r + INTERVAL 4 HOUR still4 FROM idx2 i")
nxt <- q("SELECT i.stay_id, g.pao2 pao2_next, date_diff('second', i.r, g.t) / 3600.0 h_next
 FROM idx2 i ASOF LEFT JOIN (SELECT * FROM gas ORDER BY t) g
   ON g.subject_id = i.subject_id AND g.t > i.r
 ")
dx <- q(sprintf("SELECT i.stay_id,
   bool_or((icd_version = 10 AND regexp_matches(icd_code, '^J1[2-8]')) OR (icd_version = 9 AND regexp_matches(icd_code, '^48[0-6]'))) pneumonia,
   bool_or((icd_version = 10 AND regexp_matches(icd_code, '^J80')) OR (icd_version = 9 AND icd_code = '51882')) ards,
   bool_or((icd_version = 10 AND regexp_matches(icd_code, '^(A40|A41|R652)')) OR (icd_version = 9 AND regexp_matches(icd_code, '^(038|99591|99592|78552)'))) sepsis,
   bool_or((icd_version = 10 AND regexp_matches(icd_code, '^J4[1-4]')) OR (icd_version = 9 AND regexp_matches(icd_code, '^(491|492|496)'))) copd,
   bool_or((icd_version = 10 AND regexp_matches(icd_code, '^I50')) OR (icd_version = 9 AND regexp_matches(icd_code, '^428'))) hf
 FROM idx2 i JOIN icu u USING (stay_id) LEFT JOIN %s d ON d.hadm_id = u.hadm_id GROUP BY i.stay_id", rd("dx")))
base <- q("SELECT i.*, u.unit, u.sex, u.age, u.period, u.race, u.admission_type,
   date_diff('second', u.intime, i.t) / 3600.0 icu_h, date_diff('second', i.st, i.t) / 60.0 sat_lag,
   date_diff('second', i.t, i.r) / 60.0 result_min, hour(i.t) hour_t
 FROM idx2 i JOIN icu u USING (stay_id)")
cov <- q("SELECT * FROM cov"); an <- q("SELECT * FROM anthro WHERE stay_id IN (SELECT stay_id FROM idx2)")
dbDisconnect(con, shutdown = TRUE)

d <- Reduce(function(a, b) merge(a, b, by = "stay_id", all.x = TRUE),
            lapply(list(base, cov, out, locf, nxt, dx, an), as.data.table))
d[, nxt_ok := !is.na(h_next) & h_next <= 12 & (r + h_next * 3600) < stop]
d[!(nxt_ok), `:=`(pao2_next = NA, h_next = NA)]
d[, imv_h := as.numeric(difftime(t, imv_start, units = "hours"))]
d[, bmi := weight / (height / 100)^2][!between(bmi, 12, 80), bmi := NA]
saveRDS(list(d = d, flow = flow), file.path(DATA_DIR, "cohort_raw.rds"))
