# Figures 1-4 (TIFF, 600 dpi) built with ggplot2.
R <- readRDS(file.path(OUT_DIR, "results.rds")); fl <- R$flow; d <- R$data
theme_set(theme_classic(base_size = 9, base_family = "Arial") +
          theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10)))
col2 <- c("SpO2 >96%" = "#00468B", "SpO2 92-96%" = "#ED0000")
lab2 <- c("SpO2 >96%" = expression(SpO[2] > 96*"%"), "SpO2 92-96%" = expression(SpO[2]~"92-96%"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT_DIR, paste0(name, ".tiff")), p, width = w, height = h, dpi = 600, compression = "lzw", bg = "white")
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}
fmt <- function(x) format(x, big.mark = ",")

# Figure 1: selection of patients. Arrows stop short of each box edge.
gap <- 0.6
main <- data.table(
  y = c(100, 82, 64, 46, 28, 10),
  lab = c(sprintf("Adult ICU stays in MIMIC-IV v3.1\n(n = %s)", fmt(fl$adult_stays)),
          sprintf("Patients with an arterial PaO2 >120 mm Hg drawn in the ICU,\nresult stored within 60 minutes (n = %s)", fmt(fl$hyperox_pts)),
          sprintf("Patients with a sample taken during endotracheal ventilation,\nFiO2 ≥40%% and SpO2 within 15 minutes (n = %s)", fmt(fl$paired)),
          sprintf("Patients with an unchanged setting until the result\n(n = %s); first such sample per patient", fmt(fl$stable)),
          sprintf("Analysed patients\n(n = %s)", fmt(fl$analysed)),
          ""))
side <- data.table(y = c(91, 73, 55, 37),
  lab = c(sprintf("No qualifying arterial sample\n(n = %s stays)", fmt(fl$adult_stays - fl$hyperox_stays)),
          sprintf("No endotracheal tube in 4 h (n = %s)\nNo set tidal volume in 2 h (n = %s)\nFiO2 <40%% or not recorded in 1 h (n = %s)\nNo SpO2 in 15 min (n = %s)",
                  fmt(fl$hyperox_pts - fl$tube), fmt(fl$tube - fl$volume), fmt(fl$volume - fl$oxygen), fmt(fl$oxygen - fl$paired)),
          sprintf("FiO2 changed or tube removed before\nthe result was stored (n = %s)", fmt(fl$paired - fl$stable)),
          sprintf("SpO2 <92%% (n = %s)\nObservation ended before result (n = %s)", fmt(fl$sat_lt92), fmt(fl$no_followup))))
ng <- d[, .N, by = group]
bx <- 30; bw <- 26; bh <- 6.5; sx <- 78; sw <- 19
p1 <- ggplot() + xlim(0, 100) + ylim(0, 108) + theme_void(base_family = "Arial") +
  geom_rect(data = main[1:5], aes(xmin = bx - bw, xmax = bx + bw, ymin = y - bh, ymax = y + bh), fill = "white", colour = "black", linewidth = 0.4) +
  geom_text(data = main[1:5], aes(x = bx, y = y, label = lab), size = 2.7, lineheight = 0.95) +
  geom_segment(data = data.table(y0 = main$y[1:4] - bh, y1 = main$y[2:5] + bh + gap), aes(x = bx, xend = bx, y = y0, yend = y1),
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"), linewidth = 0.4) +
  geom_rect(data = side, aes(xmin = sx - sw, xmax = sx + sw, ymin = y - 6, ymax = y + 6), fill = "white", colour = "black", linewidth = 0.4) +
  geom_text(data = side, aes(x = sx, y = y, label = lab), size = 2.4, lineheight = 0.95) +
  geom_segment(data = side, aes(x = bx, xend = sx - sw - gap, y = y, yend = y), arrow = arrow(length = unit(1.6, "mm"), type = "closed"), linewidth = 0.4)
grp <- data.table(x = c(bx - 15, bx + 15), y = 6,
                  lab = c(sprintf("SpO2 >96%%\n(n = %s)", fmt(ng[group == "SpO2 >96%", N])), sprintf("SpO2 92-96%%\n(n = %s)", fmt(ng[group == "SpO2 92-96%", N]))))
p1 <- p1 + geom_rect(data = grp, aes(xmin = x - 11, xmax = x + 11, ymin = y - 5, ymax = y + 5), fill = "white", colour = "black", linewidth = 0.4) +
  geom_text(data = grp, aes(x = x, y = y, label = lab), size = 2.7, lineheight = 0.95) +
  geom_segment(data = grp, aes(x = bx, xend = x, y = 28 - bh, yend = y + 5 + gap), arrow = arrow(length = unit(1.6, "mm"), type = "closed"), linewidth = 0.4)
save_fig(p1, "Figure1", 7.2, 6.4)

# Figure 2: cumulative incidence of a first FiO2 reduction, crude and weighted.
ci <- R$cif; ci_d <- rbindlist(lapply(names(ci)[grepl(" 1$", names(ci))], function(n)
  data.table(time = ci[[n]]$time, cif = ci[[n]]$est, group = sub(" 1$", "", n))))
cw <- rbindlist(R$cif_w)
pa <- ggplot(ci_d, aes(time, cif, colour = group)) + geom_step(linewidth = 0.6) +
  scale_colour_manual(values = col2, labels = lab2, name = NULL) +
  scale_x_continuous(breaks = seq(0, 12, 2), limits = c(0, 12)) + scale_y_continuous(labels = percent, limits = c(0, 0.8)) +
  labs(x = "Hours after the PaO2 result was stored", y = "Cumulative incidence of FiO2 reduction", title = "A  Unweighted")
pb <- pa + labs(title = "B  Inverse probability weighted")
pb$data <- cw
save_fig(pa + pb + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "Figure2", 7.2, 3.6)

# Figure 3: SpO2 and the hazard of FiO2 reduction (reference 100%).
sp <- R$spline; cat4 <- data.table(spo2 = c(94, 97.5, 99), est = R$sp4[, "est"], lo = R$sp4[, "lo"], hi = R$sp4[, "hi"],
                                   lab = c("92-96%", "97-98%", "99%"))
p3 <- ggplot(sp, aes(spo2, hr)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") + geom_line(linewidth = 0.6) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey40") +
  geom_pointrange(data = cat4, aes(x = spo2, y = est, ymin = lo, ymax = hi), colour = "#ED0000", size = 0.3) +
  scale_x_continuous(breaks = 92:100) + scale_y_log10(breaks = c(0.5, 0.6, 0.8, 1, 1.2)) +
  labs(x = "SpO2 before arterial sampling (%)", y = "Adjusted hazard ratio for FiO2 reduction\n(reference SpO2 100%)")
save_fig(p3, "Figure3", 5.2, 3.8)

# Figure 4: primary, alternative models and sensitivity analyses for the hazard ratio.
s <- copy(R$sens)[, (c("est", "lo", "hi", "p")) := lapply(.SD, as.numeric), .SDcols = c("est", "lo", "hi", "p")]
pr <- R$primary["model3", ]; iw <- R$iptw; fgr <- R$finegray
row <- function(l, v) data.table(label = l, est = v[["est"]], lo = v[["lo"]], hi = v[["hi"]])
fp <- rbind(row("Primary analysis (cause-specific Cox, model 3)", pr),
            row("Fine-Gray subdistribution hazard", fgr),
            row("IPTW", iw["hr", ]),
            row("IPTW with covariate adjustment", iw["hr_dr", ]),
            row("IPTW, weights truncated at 1st/99th centile", iw["hr_trunc", ]),
            s[, .(label, est, lo, hi)])
fp[, label := factor(label, rev(label))]
f2 <- function(x) ifelse(x < 1 & sprintf("%.2f", x) == "1.00", sprintf("%.4f", x), sprintf("%.2f", x))
fp[, txt := sprintf("%s (%s to %s)", f2(est), f2(lo), f2(hi))]
p4 <- ggplot(fp, aes(est, label)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, linewidth = 0.4, orientation = "y") + geom_point(shape = 15, size = 2, colour = "#00468B") +
  geom_text(aes(x = 1.25, label = txt), hjust = 0, size = 2.7) +
  scale_x_log10(breaks = c(0.6, 0.8, 1), limits = c(0.55, 1.7)) +
  labs(x = "Hazard ratio for FiO2 reduction, SpO2 92-96% vs >96%", y = NULL) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
save_fig(p4, "Figure4", 7.2, 4.6)

# Figure S1: absolute standardised mean differences (binary variables standardised), averaged over imputations.
lab <- c(age = "Age", female = "Female sex", emerg = "Emergency admission", bmi = "Body mass index", licu = "Time since ICU admission (log)",
         night = "Sampling 19:00-06:59", fio = "FiO2", pao2 = "PaO2", ph = "Arterial pH", paco2 = "PaCO2", peep = "PEEP",
         map = "Mean arterial pressure", hr = "Heart rate", temp = "Temperature", hb = "Haemoglobin", creat = "Creatinine",
         vaso = "Vasopressor infusion", sedation = "Sedative infusion", pneumonia = "Pneumonia", ards = "ARDS", sepsis = "Sepsis",
         copd = "COPD", hf = "Heart failure", sat_lag = "Minutes SpO2 to sampling", result_min = "Minutes sampling to result")
relab <- function(v) fifelse(v %in% names(lab), lab[v], sub("^race4_", "Race: ", sub("^unit2_", "ICU: ", sub("^period_", "Period ", v))))
b <- copy(R$bal)[, var := relab(var)]
b[, var := factor(var, b[order(un), var])]
bl <- melt(b, id.vars = "var", measure.vars = c("un", "w"), variable.name = "sample", value.name = "smd")
bl[, sample := factor(sample, c("un", "w"), c("Unweighted", "Weighted"))]
ps1 <- ggplot(bl, aes(smd, var, colour = sample, shape = sample)) + geom_vline(xintercept = 0.1, linetype = 2, colour = "grey40") +
  geom_point(size = 1.8) + scale_colour_manual(values = c(Unweighted = "#ED0000", Weighted = "#00468B"), name = NULL) +
  scale_shape_manual(values = c(Unweighted = 16, Weighted = 17), name = NULL) +
  labs(x = "Absolute standardised mean difference", y = NULL) + theme_classic(base_size = 8, base_family = "Arial") + theme(legend.position = "bottom")
save_fig(ps1, "FigureS1", 6.5, 7.5)

# Figure S2: distribution of the propensity score by group (averaged over imputations).
ps2 <- ggplot(R$ps, aes(ps, fill = group)) + geom_density(alpha = 0.45, colour = NA, adjust = 1.2) +
  scale_fill_manual(values = col2, labels = lab2, name = NULL) + scale_x_continuous(limits = c(0, 0.8)) +
  labs(x = "Propensity score (probability of SpO2 92-96%)", y = "Density")
save_fig(ps2, "FigureS2", 5.2, 3.4)
