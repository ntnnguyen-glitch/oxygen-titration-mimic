# Tables 1-3 and supplementary tables as flextable objects (saved as .docx).
R <- readRDS(file.path(OUT_DIR, "results.rds")); raw <- R$raw
set_flextable_defaults(font.family = "Times New Roman", font.size = 9, padding = 2)
ft_style <- function(ft) ft |> theme_booktabs() |> bold(part = "header") |> align(j = -1, align = "center", part = "all") |> autofit()
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", ifelse(p < 0.05 & sprintf("%.3f", p) == "0.050", sprintf("%.4f", p), sprintf("%.3f", p)))
fk <- function(x, k) { s <- sprintf(paste0("%.", k, "f"), x); ifelse(x < 1 & x > 0.9 & s == sprintf(paste0("%.", k, "f"), 1), sprintf(paste0("%.", k + 2, "f"), x), s) }
ci_txt <- function(e, l, h, k = 2) sprintf("%s (%s to %s)", fk(e, k), fk(l, k), fk(h, k))
g1 <- raw$masked == 0; g2 <- raw$masked == 1
smd_num <- function(x) abs(mean(x[g2], na.rm = TRUE) - mean(x[g1], na.rm = TRUE)) / sqrt((var(x[g1], na.rm = TRUE) + var(x[g2], na.rm = TRUE)) / 2)
med <- function(x, k = 1) sprintf(paste0("%.", k, "f (%.", k, "f-%.", k, "f)"), median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
cnt <- function(x) sprintf("%s (%.1f)", format(sum(x, na.rm = TRUE), big.mark = ","), 100 * mean(x, na.rm = TRUE))
rows <- list()
addn <- function(lab, v, k = 1) rows[[length(rows) + 1]] <<- data.table(Characteristic = lab, a = med(raw[[v]][g1], k), b = med(raw[[v]][g2], k), SMD = sprintf("%.2f", smd_num(raw[[v]])))
addb <- function(lab, x) rows[[length(rows) + 1]] <<- data.table(Characteristic = lab, a = cnt(x[g1]), b = cnt(x[g2]), SMD = sprintf("%.2f", smd_num(as.numeric(x))))
addh <- function(lab) rows[[length(rows) + 1]] <<- data.table(Characteristic = lab, a = "", b = "", SMD = "")
addn("Age, years", "age", 0); addb("Female sex", raw$female == 1)
addh("Race")
for (r in c("White", "Black", "Hispanic", "Asian", "Other or unknown")) addb(paste0("   ", r), raw$race4 == r)
addh("ICU type")
for (u in c("Cardiac surgical", "Medical", "Surgical", "Trauma surgical", "Medical/surgical", "Coronary", "Other")) addb(paste0("   ", u), raw$unit2 == u)
addb("Emergency admission", raw$emerg == 1)
addn("Body mass index, kg/m2", "bmi"); addn("Time since ICU admission, hours", "icu_h")
addb("Sample drawn 19:00-06:59", raw$night == 1)
addh("At arterial sampling")
addn("   SpO2, %", "spo2"); addn("   FiO2, %", "fio", 0); addn("   PaO2, mm Hg", "pao2", 0); addn("   PaCO2, mm Hg", "paco2", 0)
addn("   Arterial pH", "ph", 2); addn("   PEEP, cm H2O", "peep"); addn("   Mean arterial pressure, mm Hg", "map", 0)
addn("   Heart rate, beats/min", "hr", 0); addn("   Temperature, °C", "temp"); addn("   Haemoglobin, g/dL", "hb"); addn("   Creatinine, mg/dL", "creat", 2)
addb("   Vasopressor infusion", raw$vaso == 1); addb("   Sedative infusion", raw$sedation == 1)
addh("Diagnoses during the admission")
for (z in list(c("   Pneumonia", "pneumonia"), c("   ARDS", "ards"), c("   Sepsis", "sepsis"), c("   COPD", "copd"), c("   Heart failure", "hf"))) addb(z[1], raw[[z[2]]] == 1)
addn("Minutes from SpO2 to arterial sampling", "sat_lag"); addn("Minutes from sampling to result storage", "result_min")
T1 <- rbindlist(rows)
n1 <- format(sum(g1), big.mark = ","); n2 <- format(sum(g2), big.mark = ",")
setnames(T1, c("a", "b"), c(sprintf("SpO2 >96%% (n=%s)", n1), sprintf("SpO2 92-96%% (n=%s)", n2)))
ft1 <- ft_style(flextable(T1)) |> align(j = 1, align = "left", part = "all")

# Table 2: outcomes.
ev <- R$events; e1 <- ev[group == "SpO2 >96%"]; e2 <- ev[group == "SpO2 92-96%"]
pc <- function(k, n) sprintf("%s (%.1f)", format(k, big.mark = ","), 100 * k / n)
rr <- function(lab, a, b, est, p) data.table(Outcome = lab, a = a, b = b, Estimate = est, P = p)
pm <- R$primary; T2 <- rbindlist(list(
  rr("Primary outcome: first FiO2 reduction within 12 hours", pc(e1$y12, e1$n), pc(e2$y12, e2$n), "", ""),
  rr("   Hazard ratio, model 1 (unadjusted)", "", "", ci_txt(pm[1, 1], pm[1, 2], pm[1, 3]), fmt_p(pm[1, 4])),
  rr("   Hazard ratio, model 2", "", "", ci_txt(pm[2, 1], pm[2, 2], pm[2, 3]), fmt_p(pm[2, 4])),
  rr("   Hazard ratio, model 3 (main analysis)", "", "", ci_txt(pm[3, 1], pm[3, 2], pm[3, 3]), fmt_p(pm[3, 4])),
  rr("   Subdistribution hazard ratio (Fine-Gray), model 3", "", "", ci_txt(R$finegray[1], R$finegray[2], R$finegray[3]), fmt_p(R$finegray[4])),
  rr("   Hazard ratio, inverse probability weighting", "", "", ci_txt(R$iptw["hr", 1], R$iptw["hr", 2], R$iptw["hr", 3]), fmt_p(R$iptw["hr", 4])),
  rr("   Hazard ratio, inverse probability weighting with covariate adjustment", "", "", ci_txt(R$iptw["hr_dr", 1], R$iptw["hr_dr", 2], R$iptw["hr_dr", 3]), fmt_p(R$iptw["hr_dr", 4])),
  rr("Secondary outcomes: FiO2 reduction by fixed time, adjusted risk difference, percentage points", "", "", "", ""),
  rr("   Within 1 hour", pc(e1$y1, e1$n), pc(e2$y1, e2$n), ci_txt(R$rd["y1", 1], R$rd["y1", 2], R$rd["y1", 3], 1), fmt_p(R$rd["y1", 4])),
  rr("   Within 2 hours", pc(e1$y2, e1$n), pc(e2$y2, e2$n), ci_txt(R$rd["y2", 1], R$rd["y2", 2], R$rd["y2", 3], 1), fmt_p(R$rd["y2", 4])),
  rr("   Within 4 hours", pc(e1$y4, e1$n), pc(e2$y4, e2$n), ci_txt(R$rd["y4", 1], R$rd["y4", 2], R$rd["y4", 3], 1), fmt_p(R$rd["y4", 4])),
  rr("   Within 6 hours", pc(e1$y6, e1$n), pc(e2$y6, e2$n), ci_txt(R$rd["y6", 1], R$rd["y6", 2], R$rd["y6", 3], 1), fmt_p(R$rd["y6", 4])),
  rr("   Within 2 hours, inverse probability weighting", "", "", ci_txt(R$iptw["rd2", 1], R$iptw["rd2", 2], R$iptw["rd2", 3], 1), fmt_p(R$iptw["rd2", 4])),
  rr("Change in FiO2 at 4 hours, percentage points, mean (SD)*",
     sprintf("%.1f (%.1f)", R$dfio4_means[group == "SpO2 >96%", mean], R$dfio4_means[group == "SpO2 >96%", sd]),
     sprintf("%.1f (%.1f)", R$dfio4_means[group == "SpO2 92-96%", mean], R$dfio4_means[group == "SpO2 92-96%", sd]),
     paste("Adjusted difference", ci_txt(R$dfio4[1], R$dfio4[2], R$dfio4[3], 1)), fmt_p(R$dfio4[4])),
  rr("PaO2 >120 mm Hg on the next arterial sample within 12 hours†",
     pc(R$next_n[group == "SpO2 >96%", hyper], R$next_n[group == "SpO2 >96%", n]),
     pc(R$next_n[group == "SpO2 92-96%", hyper], R$next_n[group == "SpO2 92-96%", n]),
     paste("Adjusted OR", ci_txt(R$next_or[1], R$next_or[2], R$next_or[3])), fmt_p(R$next_or[4]))))
setnames(T2, c("a", "b", "P"), c(sprintf("SpO2 >96%% (n=%s), n (%%)", n1), sprintf("SpO2 92-96%% (n=%s), n (%%)", n2), "P value"))
setnames(T2, "Estimate", "Estimate (95% CI)")
ft2 <- ft_style(flextable(T2)) |> align(j = 1, align = "left", part = "all")

# Table 3: saturation categories.
sn <- R$sp4_n; T3 <- data.table(`SpO2 before sampling` = c("100% (reference)", "99%", "97-98%", "92-96%"),
  Patients = format(sn[match(c("100", "99", "97-98", "92-96"), sp4), n], big.mark = ","),
  `Reduction within 2 hours, n (%)` = sn[match(c("100", "99", "97-98", "92-96"), sp4), pc(y2, n)],
  `Adjusted HR (95% CI)` = c("1", ci_txt(R$sp4["sp499", 1], R$sp4["sp499", 2], R$sp4["sp499", 3]),
                              ci_txt(R$sp4["sp497-98", 1], R$sp4["sp497-98", 2], R$sp4["sp497-98", 3]),
                              ci_txt(R$sp4["sp492-96", 1], R$sp4["sp492-96", 2], R$sp4["sp492-96", 3])),
  `P value` = c("", fmt_p(R$sp4["sp499", 4]), fmt_p(R$sp4["sp497-98", 4]), fmt_p(R$sp4["sp492-96", 4])))
T3 <- rbind(T3, data.table(`SpO2 before sampling` = "Per 1 percentage point lower SpO2", Patients = format(nrow(raw), big.mark = ","),
  `Reduction within 2 hours, n (%)` = "", `Adjusted HR (95% CI)` = ci_txt(R$per1[1], R$per1[2], R$per1[3], 3), `P value` = fmt_p(R$per1[4])))
ft3 <- ft_style(flextable(T3)) |> align(j = 1, align = "left", part = "all")

for (k in 1:3) save_as_docx(get(paste0("ft", k)), path = file.path(OUT_DIR, sprintf("Table%d.docx", k)))
saveRDS(list(ft1 = ft1, ft2 = ft2, ft3 = ft3, T1 = T1, T2 = T2, T3 = T3), file.path(OUT_DIR, "tables.rds"))
