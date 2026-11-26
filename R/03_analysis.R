# Analysis dataset, models and estimates. Results are written to OUT_DIR/results.rds.
# Main analyses use multiple imputation by chained equations (20 datasets) for missing covariates,
# with estimates combined by Rubin's rules.
x <- readRDS(file.path(DATA_DIR, "cohort_raw.rds")); d <- x$d; flow <- x$flow
flow$no_followup <- d[fu_h <= 0, .N]           # end of observation recorded before result storage
d <- d[fu_h > 0]
flow$analysed <- nrow(d)

d[, masked := as.integer(spo2 <= 96)]
d[, group := factor(fifelse(masked == 1, "SpO2 92-96%", "SpO2 >96%"), c("SpO2 >96%", "SpO2 92-96%"))]
d[, sp4 := cut(spo2, c(91, 96, 98, 99, 100), labels = c("92-96", "97-98", "99", "100"))]
d[, sp4 := relevel(sp4, "100")]
for (h in c(1, 2, 4, 6, 12)) d[, paste0("y", h) := as.integer(!is.na(t_red) & t_red <= h)]
d[, y10 := as.integer(!is.na(t_red10) & t_red10 <= 2)]
d[, rec2 := as.integer(!is.na(rec_first) & rec_first <= 2)]
d[, time := pmin(fifelse(is.na(t_red), fu_h, t_red), 12)]
d[, ev := as.integer(!is.na(t_red))]
d[, status := fifelse(ev == 1, 1L, fifelse(fu_h < 12, 2L, 0L))]   # 2 = observation ended first
d[, dfio4 := fio4 - fio]
d[, hyper_next := as.integer(pao2_next > 120)]
d[, unit2 := fcase(grepl("CVICU", unit), "Cardiac surgical", grepl("^Medical Intensive", unit), "Medical",
                   grepl("^Surgical Intensive", unit), "Surgical", grepl("TSICU", unit), "Trauma surgical",
                   grepl("MICU/SICU", unit), "Medical/surgical", grepl("CCU", unit), "Coronary", default = "Other")]
d[, unit2 := relevel(factor(unit2), "Cardiac surgical")]
d[, race4 := fcase(grepl("BLACK", race), "Black", grepl("WHITE", race), "White",
                   grepl("HISPANIC|LATINO", race), "Hispanic", grepl("ASIAN", race), "Asian", default = "Other or unknown")]
d[, race4 := relevel(factor(race4), "White")]
d[, emerg := as.integer(grepl("EMER|URGENT|EW", admission_type))]
d[, night := as.integer(hour_t >= 19 | hour_t < 7)]
d[, female := as.integer(sex == "F")]
d[, licu := log1p(icu_h)]
d[, period := factor(period)]
d[, cardiac := as.integer(unit2 == "Cardiac surgical")]
d[, late := as.integer(period %in% c("2017 - 2019", "2020 - 2022"))]
for (v in c("vaso", "sedation", "pneumonia", "ards", "sepsis", "copd", "hf")) d[, (v) := as.integer(fcoalesce(as.logical(get(v)), FALSE))]
d[, cc_tb := as.integer(!is.na(temp) & !is.na(bmi))]
raw <- copy(d)
num <- c("bmi", "ph", "paco2", "peep", "map", "hr", "temp", "hb", "creat")

X2 <- "age + female + race4 + unit2 + emerg + period"
X3 <- paste(X2, "+ bmi + licu + night + poly(fio, 2) + poly(pao2, 2) + ph + paco2 + peep + map + hr + temp +
  hb + creat + vaso + sedation + pneumonia + ards + sepsis + copd + hf + sat_lag + result_min")
fml <- function(lhs, rhs) as.formula(paste(lhs, "~", rhs))

# ---- Multiple imputation (outcome indicators and the Nelson-Aalen estimate are used as predictors)
impute <- function(extra = NULL, seed = 20261125) {
  keep <- c("time", "ev", "y2", "masked", "age", "female", "race4", "unit2", "emerg", "period", "licu", "night", "fio", "pao2",
            num, "vaso", "sedation", "pneumonia", "ards", "sepsis", "copd", "hf", "sat_lag", "result_min", extra)
  md <- as.data.frame(raw[, ..keep]); md$H0 <- nelsonaalen(md, time, ev)
  imp <- mice(md, m = 20, maxit = 10, printFlag = FALSE, seed = seed)
  lapply(seq_len(imp$m), function(i) { ci <- complete(imp, i); z <- copy(raw)
    for (v in c(num, extra)) set(z, j = v, value = ci[[v]]); z })
}
DL <- impute()
dmed <- copy(raw); for (v in num) dmed[is.na(get(v)), (v) := median(raw[[v]], na.rm = TRUE)]

# ---- Pooling helpers (Rubin's rules)
pool1 <- function(q, u, n, expo = TRUE, k = 1) {
  ps <- pool.scalar(q, u, n = n); se <- sqrt(ps$t); tq <- qt(0.975, ps$df); p <- 2 * pt(-abs(ps$qbar / se), ps$df)
  e <- c(ps$qbar, ps$qbar - tq * se, ps$qbar + tq * se)
  c(est = if (expo) exp(e[1]) else k * e[1], lo = if (expo) exp(e[2]) else k * e[2], hi = if (expo) exp(e[3]) else k * e[3], p = p)
}
over <- function(fun, L = DL, ...) { r <- lapply(L, fun, ...); list(q = sapply(r, `[`, 1), u = sapply(r, `[`, 2), n = nrow(L[[1]])) }
coxqu <- function(dd, rhs, term = "masked", w = NULL) {
  if (is.null(w)) fit <- coxph(fml("Surv(time, ev)", rhs), dd) else { dd <- copy(dd)[, .w := w]; fit <- coxph(fml("Surv(time, ev)", rhs), dd, weights = .w, robust = TRUE) }
  c(coef(fit)[term], vcov(fit)[term, term])
}
lmqu <- function(dd, y, rhs, w = NULL, term = "masked") {
  if (is.null(w)) fit <- lm(fml(y, rhs), dd) else { dd <- copy(dd)[, .w := w]; fit <- lm(fml(y, rhs), dd, weights = .w) }
  c(coef(fit)[term], vcovHC(fit, "HC0")[term, term])
}
pcox <- function(rhs = paste("masked +", X3), L = DL, term = "masked") { o <- over(coxqu, L, rhs = rhs, term = term); pool1(o$q, o$u, o$n) }
plm  <- function(y, rhs = paste("masked +", X3), L = DL, k = 100) { o <- over(lmqu, L, y = y, rhs = rhs); pool1(o$q, o$u, o$n, expo = FALSE, k = k) }
hr_row <- function(fit, term = "masked") {
  s <- summary(fit); ci <- s$conf.int[term, ]; p <- s$coefficients[term, ncol(s$coefficients)]
  c(est = unname(ci[1]), lo = unname(ci[3]), hi = unname(ci[4]), p = unname(p))
}
rd_row <- function(fit, vc, term = "masked", k = 100) {
  ct <- coeftest(fit, vc)[term, ]
  c(est = k * ct[[1]], lo = k * (ct[[1]] - 1.96 * ct[[2]]), hi = k * (ct[[1]] + 1.96 * ct[[2]]), p = ct[[4]])
}

R <- list(flow = flow, m = length(DL))
R$events <- d[, .(n = .N, y1 = sum(y1), y2 = sum(y2), y4 = sum(y4), y6 = sum(y6), y12 = sum(y12),
                  rec2 = sum(rec2), ended = sum(status == 2), next_gas = sum(!is.na(pao2_next)),
                  hyper_next = sum(hyper_next, na.rm = TRUE), still4 = sum(still4, na.rm = TRUE)), by = group]

# ---- Primary: cause-specific hazard of a first FiO2 reduction >=5 points within 12 hours.
R$primary <- rbind(model1 = hr_row(coxph(Surv(time, ev) ~ masked, d)),
                   model2 = hr_row(coxph(fml("Surv(time, ev)", paste("masked +", X2)), d)),
                   model3 = pcox())
fgqu <- function(dd) { mm <- model.matrix(fml("", paste("masked +", X3)), dd)[, -1]
  fg <- crr(dd$time, dd$status, cov1 = mm, failcode = 1, cencode = 0); j <- which(colnames(mm) == "masked")
  c(fg$coef[j], fg$var[j, j]) }
o <- over(fgqu); R$finegray <- pool1(o$q, o$u, o$n)
R$cif <- cuminc(d$time, d$status, group = d$group, cencode = 0)

# Proportional hazards: Schoenfeld residual test per imputed dataset, and hazard ratios for 0-2 h and 2-12 h.
zp <- sapply(DL, function(dd) cox.zph(coxph(fml("Surv(time, ev)", paste("masked +", X3)), dd, model = TRUE))$table["masked", "p"])
R$zph <- c(median = median(zp), min = min(zp), max = max(zp))
split_dl <- lapply(DL, function(dd) as.data.table(survSplit(Surv(time, ev) ~ ., data = as.data.frame(dd), cut = 2, episode = "per"))[, `:=`(m_early = masked * (per == 1), m_late = masked * (per == 2))])
ivqu <- function(dd, term) { fit <- coxph(fml("Surv(tstart, time, ev)", paste("m_early + m_late +", X3)), dd); c(coef(fit)[term], vcov(fit)[term, term]) }
R$interval <- rbind(h0_2 = { o <- over(ivqu, split_dl, term = "m_early"); pool1(o$q, o$u, o$n) },
                    h2_12 = { o <- over(ivqu, split_dl, term = "m_late"); pool1(o$q, o$u, o$n) })

# ---- Absolute differences at fixed windows (linear probability models, robust SE).
R$rd <- t(sapply(c("y1", "y2", "y4", "y6", "y12", "y10"), function(y) plm(y)))
R$rd_crude <- t(sapply(c("y1", "y2", "y4", "y6", "y12"), function(y) rd_row(lm(fml(y, "masked"), d), vcovHC(lm(fml(y, "masked"), d), "HC0"))))

# FiO2 four hours after the result (last value carried forward) among patients still intubated.
s4 <- lapply(DL, function(dd) dd[still4 == TRUE & !is.na(dfio4)])
R$dfio4 <- plm("dfio4", L = s4, k = 1)
R$dfio4_means <- d[still4 == TRUE & !is.na(dfio4), .(n = .N, mean = mean(dfio4), sd = sd(dfio4)), by = group]

# Next arterial sample within 12 hours (logistic regression, robust SE).
sn <- lapply(DL, function(dd) dd[!is.na(hyper_next)])
o <- over(function(dd) { f <- glm(fml("hyper_next", paste("masked +", X3)), binomial, dd); c(coef(f)["masked"], vcovHC(f, "HC0")["masked", "masked"]) }, sn)
R$next_or <- pool1(o$q, o$u, o$n)
R$next_n <- d[!is.na(hyper_next), .(n = .N, hyper = sum(hyper_next)), by = group]

# ---- Saturation categories, linear trend and spline (one interior knot at 98%).
R$sp4 <- t(sapply(c("sp492-96", "sp497-98", "sp499"), function(tm) pcox(paste("sp4 +", X3), term = tm)))
R$sp4_n <- d[, .(n = .N, y2 = sum(y2)), keyby = sp4]
R$per1 <- pcox(paste("I(100 - spo2) +", X3), term = "I(100 - spo2)")
KN <- 98; BK <- c(92, 100)
spl <- lapply(DL, function(dd) coxph(fml("Surv(time, ev)", paste("ns(spo2, knots = KN, Boundary.knots = BK) +", X3)), dd))
lin <- lapply(DL, function(dd) coxph(fml("Surv(time, ev)", paste("spo2 +", X3)), dd))
ix <- grep("^ns\\(spo2", names(coef(spl[[1]])))
Q <- sapply(spl, function(f) coef(f)[ix]); Ub <- Reduce(`+`, lapply(spl, function(f) vcov(f)[ix, ix])) / length(spl)
Bm <- cov(t(Q)); Tm <- Ub + (1 + 1 / length(spl)) * Bm; qb <- rowMeans(Q)
grid_sp <- seq(92, 100, by = 0.25)
Dm <- sweep(ns(grid_sp, knots = KN, Boundary.knots = BK), 2, ns(100, knots = KN, Boundary.knots = BK))
lp <- as.vector(Dm %*% qb); se <- sqrt(rowSums((Dm %*% Tm) * Dm))
R$spline <- data.table(spo2 = grid_sp, hr = exp(lp), lo = exp(lp - 1.96 * se), hi = exp(lp + 1.96 * se))
# Non-linearity: Wald test (pooled) that the spline coefficients lie on the linear direction.
gx <- seq(92, 100, by = 0.5); v <- qr.solve(ns(gx, knots = KN, Boundary.knots = BK), gx - 92); Lc <- c(v[2], -v[1])
R$nonlin_p <- 2 * pnorm(-abs(sum(Lc * qb) / sqrt(drop(t(Lc) %*% Tm %*% Lc))))
R$spline_knots <- KN

# ---- Propensity score weighting (stabilised inverse probability weights, ATE) within each imputed dataset.
WL <- lapply(DL, function(dd) weightit(fml("masked", X3), dd, method = "glm", estimand = "ATE", stabilize = TRUE))
wq <- lapply(WL, function(W) { q <- quantile(W$weights, c(.01, .99)); pmin(pmax(W$weights, q[1]), q[2]) })
pw <- function(fun) { r <- lapply(seq_along(DL), function(i) fun(DL[[i]], WL[[i]]$weights, wq[[i]])); list(q = sapply(r, `[`, 1), u = sapply(r, `[`, 2), n = nrow(d)) }
o1 <- pw(function(dd, w, wt) coxqu(dd, "masked", w = w))
o2 <- pw(function(dd, w, wt) coxqu(dd, paste("masked +", X3), w = w))
o3 <- pw(function(dd, w, wt) coxqu(dd, "masked", w = wt))
o4 <- pw(function(dd, w, wt) lmqu(dd, "y2", "masked", w = w))
R$iptw <- rbind(hr = pool1(o1$q, o1$u, o1$n), hr_dr = pool1(o2$q, o2$u, o2$n), hr_trunc = pool1(o3$q, o3$u, o3$n),
                rd2 = pool1(o4$q, o4$u, o4$n, expo = FALSE, k = 100))
ess <- sapply(WL, function(W) { e <- summary(W)$effective.sample.size; c(ctrl = e[2, 1], exp = e[2, 2]) })
R$ess <- rowMeans(ess)
R$w_range <- range(unlist(lapply(WL, `[[`, "weights")))
bl <- lapply(WL, function(W) { b <- bal.tab(W, un = TRUE, binary = "std", s.d.denom = "pooled")$Balance; data.table(var = rownames(b), type = b$Type, un = b$Diff.Un, w = b$Diff.Adj) })
R$bal <- rbindlist(bl)[type != "Distance", .(type = type[1], un = mean(abs(un)), w = mean(abs(w))), by = var]
R$ps <- data.table(ps = rowMeans(sapply(WL, `[[`, "ps")), group = d$group)
d[, w := rowMeans(sapply(WL, `[[`, "weights"))]
R$cif_w <- lapply(split(d, d$group), function(g) {
  f <- survfit(Surv(time, factor(status, 0:2)) ~ 1, data = g, weights = w)
  data.table(time = f$time, cif = f$pstate[, 2], group = g$group[1])
})

# ---- Effect modification by ICU type and calendar period.
R$int <- rbind(cardiac = pcox(paste("masked * cardiac +", X3), term = "masked:cardiac"),
               late = pcox(paste("masked * late +", X3), term = "masked:late"))
R$sub <- rbind(cardiac = pcox(L = lapply(DL, function(dd) dd[cardiac == 1])), other_icu = pcox(L = lapply(DL, function(dd) dd[cardiac == 0])),
               early = pcox(L = lapply(DL, function(dd) dd[late == 0])), late = pcox(L = lapply(DL, function(dd) dd[late == 1])))
R$sub_n <- rbind(cardiac = d[cardiac == 1, .(.N, sum(masked))], other_icu = d[cardiac == 0, .(.N, sum(masked))],
                 early = d[late == 0, .(.N, sum(masked))], late = d[late == 1, .(.N, sum(masked))])

# ---- Sensitivity analyses on the primary hazard ratio and the two-hour risk difference.
sens <- function(f, lab) { L <- lapply(DL, function(dd) dd[eval(f, dd)])
  c(label = lab, n = nrow(L[[1]]), n_exp = sum(L[[1]]$masked), pcox(L = L), setNames(plm("y2", L = L), paste0(c("est", "lo", "hi", "p"), "_rd"))) }
X3nd <- gsub("\\+ pneumonia \\+ ards \\+ sepsis ", "", X3)
L10 <- lapply(DL, function(dd) copy(dd)[, `:=`(ev = as.integer(!is.na(t_red10)), time = pmin(fifelse(is.na(t_red10), fu_h, t_red10), 12))])
S <- list(
  sens(quote(sat_lag <= 5), "SpO2 recorded within 5 minutes of sampling"),
  sens(quote(pao2 > 150), "Index PaO2 >150 mm Hg"),
  sens(quote(fio < 100), "Index FiO2 below 100%"),
  sens(quote(fio >= 50), "Index FiO2 50% or higher"),
  sens(quote(cardiac == 0), "Excluding the cardiac surgical ICU"),
  sens(quote(result_min <= 15), "Result stored within 15 minutes"),
  sens(quote(cc_tb == 1), "Complete records for temperature and BMI"),
  c(label = "Pneumonia, ARDS and sepsis removed from the model", n = nrow(d), n_exp = sum(d$masked), pcox(paste("masked +", X3nd)),
    setNames(plm("y2", paste("masked +", X3nd)), paste0(c("est", "lo", "hi", "p"), "_rd"))),
  c(label = "Reduction of at least 10 points", n = nrow(d), n_exp = sum(d$masked), pcox(L = L10),
    setNames(plm("y10", L = L10), paste0(c("est", "lo", "hi", "p"), "_rd"))),
  c(label = "Median imputation of missing covariates", n = nrow(d), n_exp = sum(d$masked),
    hr_row(coxph(fml("Surv(time, ev)", paste("masked +", X3)), dmed)),
    setNames(rd_row(lm(fml("y2", paste("masked +", X3)), dmed), vcovHC(lm(fml("y2", paste("masked +", X3)), dmed), "HC0")), paste0(c("est", "lo", "hi", "p"), "_rd"))))
DLl <- impute(extra = "lactate")
S[[length(S) + 1]] <- c(label = "Lactate added (multiple imputation)", n = nrow(d), n_exp = sum(d$masked),
  pcox(paste("masked +", X3, "+ lactate"), L = DLl), setNames(plm("y2", paste("masked +", X3, "+ lactate"), L = DLl), paste0(c("est", "lo", "hi", "p"), "_rd")))
R$sens <- rbindlist(lapply(S, as.list))

# ---- E-values: hazard ratio for a common outcome, and the 2-hour risk difference on the risk ratio scale.
pr <- R$primary["model3", ]
R$evalue_hr <- evalues.HR(pr["est"], pr["lo"], pr["hi"], rare = FALSE)
p0 <- mean(d$y2[d$masked == 0])
rr <- (p0 + R$rd["y2", "est"] / 100) / p0; rr_hi <- (p0 + R$rd["y2", "hi"] / 100) / p0
R$evalue_rd <- c(rr = rr, e = 1 / rr + sqrt(1 / rr * (1 / rr - 1)), e_ci = 1 / rr_hi + sqrt(1 / rr_hi * (1 / rr_hi - 1)))

R$data <- d; R$raw <- raw
saveRDS(R, file.path(OUT_DIR, "results.rds"))
