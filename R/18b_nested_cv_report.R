# =============================================================================
# 18b_nested_cv_report.R — 基于 18 的 OOF 预测做评估与图（不重拟合 LCA）
#   修正 AUC CI（ci[1], ci[3]）；配对差值；校准十分位与 SFig2；DCA 与 SFig1。
# =============================================================================
suppressPackageStartupMessages({ library(pROC); library(ggplot2) })
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
STR <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_strict"
SEED <- 20261124
oofd <- read.csv(file.path(STR, "tab_nested_cv_oof_predictions.csv"), check.names = FALSE)
y <- oofd$y; n <- length(y)
mods <- setdiff(names(oofd), c("ID", "y"))
oof <- as.matrix(oofd[, mods])

auc_fast <- function(y, p) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
calib_one <- function(y, p) {
  lp <- qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8))
  mc <- glm(y ~ offset(lp), family = binomial()); ms <- glm(y ~ lp, family = binomial())
  ci_c <- confint.default(mc); ci_s <- confint.default(ms)
  c(citl = unname(coef(mc)[1]), citl_lo = ci_c[1, 1], citl_hi = ci_c[1, 2],
    slope = unname(coef(ms)[2]), slope_lo = ci_s[2, 1], slope_hi = ci_s[2, 2])
}
metrics <- do.call(rbind, lapply(mods, function(nm) {
  p <- oof[, nm]; r <- pROC::roc(y, p, quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  cal <- calib_one(y, p)
  data.frame(model = nm, n = n, events = sum(y), auc = auc_fast(y, p),
             auc_lo = ci[1], auc_hi = ci[3], brier = mean((p - y)^2),
             mean_pred = mean(p), citl = cal["citl"], citl_lo = cal["citl_lo"],
             citl_hi = cal["citl_hi"], slope = cal["slope"],
             slope_lo = cal["slope_lo"], slope_hi = cal["slope_hi"], row.names = NULL)
}))
write.csv(metrics, file.path(STR, "tab_nested_cv_metrics.csv"), row.names = FALSE)
cat("=== metrics ===\n"); print(metrics[, c("model","auc","auc_lo","auc_hi","brier","slope","slope_lo","slope_hi")], digits = 4, row.names = FALSE)

# ---- bootstrap differences ----
set.seed(SEED + 7); B <- 2000
idxB <- matrix(sample.int(n, n * B, replace = TRUE), n, B)
boot_auc <- sapply(mods, function(nm) apply(idxB, 2, function(ix) auc_fast(y[ix], oof[ix, nm])))
boot_brier <- sapply(mods, function(nm) apply(idxB, 2, function(ix) mean((oof[ix, nm] - y[ix])^2)))
colnames(boot_auc) <- colnames(boot_brier) <- mods
pa <- setNames(metrics$auc, mods); pb <- setNames(metrics$brier, mods)
pairs <- list(
  c("count","cov_only"), c("count","class3"), c("count_class3","count"),
  c("count_class3","class3"), c("count_spline","count"), c("ind12_ridge","count"),
  c("class4","count"), c("count_class4","count"), c("count_class4","class4"),
  c("bcesd","cov_only"), c("bcesd_count","bcesd"), c("bcesd_class3","bcesd"),
  c("bcesd_count_class3","bcesd_count"), c("bcesd_count_class3","bcesd"),
  c("bcesd_count","count"), c("bcesd_class3","class3"), c("bcesd_count","bcesd_class3"),
  c("bcesd_count","bcesd_class3"), c("ind12_ridge","count_spline"))
pairs <- unique(pairs)
get_p <- function(a, b) pROC::roc.test(pROC::roc(y, oof[, a], quiet = TRUE),
                                         pROC::roc(y, oof[, b], quiet = TRUE),
                                         method = "delong", paired = TRUE)$p.value
diffs <- do.call(rbind, lapply(pairs, function(pr) {
  a <- pr[1]; b <- pr[2]
  ba <- boot_auc[, a] - boot_auc[, b]; bb <- boot_brier[, a] - boot_brier[, b]
  data.frame(model = a, comparator = b, delta_auc = pa[a] - pa[b],
             da_lo = unname(quantile(ba, .025)), da_hi = unname(quantile(ba, .975)),
             p_delong = get_p(a, b), delta_brier = pb[a] - pb[b],
             db_lo = unname(quantile(bb, .025)), db_hi = unname(quantile(bb, .975)))
}))
write.csv(diffs, file.path(STR, "tab_nested_cv_diffs.csv"), row.names = FALSE)
cat("\n=== diffs ===\n"); print(diffs, digits = 4, row.names = FALSE)

# ---- calibration differences ----
set.seed(SEED + 8); Bc <- 1000
idxC <- matrix(sample.int(n, n * Bc, replace = TRUE), n, Bc)
cal_pairs <- list(c("count","class3"), c("count_class3","count"), c("class4","count"),
                  c("bcesd_count","bcesd"), c("bcesd_count_class3","bcesd_count"))
cal_diffs <- do.call(rbind, lapply(cal_pairs, function(pr) {
  a <- pr[1]; b <- pr[2]; ps <- oof[, a]; pb2 <- oof[, b]
  dsl <- dsq <- numeric(Bc)
  for (j in 1:Bc) {
    ix <- idxC[, j]; yj <- y[ix]
    la <- qlogis(pmin(pmax(ps[ix], 1e-8), 1 - 1e-8)); lb <- qlogis(pmin(pmax(pb2[ix], 1e-8), 1 - 1e-8))
    dsl[j] <- coef(glm(yj ~ la, family = binomial()))[2] - coef(glm(yj ~ lb, family = binomial()))[2]
    dsq[j] <- coef(glm(yj ~ offset(la), family = binomial()))[1] -
      coef(glm(yj ~ offset(lb), family = binomial()))[1]
  }
  ca <- calib_one(y, ps); cb <- calib_one(y, pb2)
  data.frame(model = a, comparator = b,
             delta_slope = ca["slope"] - cb["slope"],
             ds_lo = unname(quantile(dsl, .025)), ds_hi = unname(quantile(dsl, .975)),
             delta_citl = ca["citl"] - cb["citl"],
             dc_lo = unname(quantile(dsq, .025)), dc_hi = unname(quantile(dsq, .975)))
}))
write.csv(cal_diffs, file.path(STR, "tab_nested_calibration_diffs.csv"), row.names = FALSE)
cat("\n=== calibration diffs ===\n"); print(cal_diffs, digits = 4, row.names = FALSE)

# ---- deciles ----
decile_table <- function(p, label) {
  g <- cut(rank(p, ties.method = "first"), breaks = seq(0, n, length.out = 11),
           include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(1:10, function(gg) {
    ix <- g == gg; nn <- sum(ix); ee <- sum(y[ix]); ci <- binom.test(ee, nn)$conf.int
    data.frame(model = label, decile = gg, n = nn, events = ee, mean_pred = mean(p[ix]),
               obs = ee / nn, obs_lo = ci[1], obs_hi = ci[2])
  }))
}
dec <- rbind(decile_table(oof[, "count"], "count"),
             decile_table(oof[, "class3"], "class3"),
             decile_table(oof[, "count_class3"], "count_class3"),
             decile_table(oof[, "bcesd_count"], "bcesd_count"))
write.csv(dec, file.path(STR, "tab_nested_calibration_deciles.csv"), row.names = FALSE)
print(dec[dec$model %in% c("count","class3"), ], digits = 3, row.names = FALSE)

# ---- DCA ----
thr <- seq(0.05, 0.60, by = 0.01)
nb_vec <- function(yy, p) sapply(thr, function(t) {
  r <- p >= t; sum(r & yy == 1)/length(yy) - sum(r & yy == 0)/length(yy) * t/(1 - t)
})
dca_models <- c("cov_only","count","class3","count_class3","count_spline","ind12_ridge",
                "class4","count_class4","bcesd","bcesd_count","bcesd_class3","bcesd_count_class3")
nb_app <- sapply(dca_models, function(nm) nb_vec(y, oof[, nm]))
nb_all <- nb_vec(y, rep(1, n))
# bootstrap CIs at all thresholds for core models
set.seed(SEED + 9); Bd <- 2000
sel_thr <- c(0.10, 0.20, 0.30, 0.40)
core <- c("cov_only","count","class3","count_class3","bcesd","bcesd_count","bcesd_class3","bcesd_count_class3")
boot_sel <- array(NA_real_, c(Bd, length(sel_thr), length(core) + 1),
                  dimnames = list(NULL, sprintf("%.2f", sel_thr), c("treat_all", core)))
for (b in 1:Bd) {
  ix <- sample.int(n, n, replace = TRUE); yb <- y[ix]
  boot_sel[b, , "treat_all"] <- sapply(sel_thr, function(t) {
    r <- rep(1, n) >= t; sum(r & yb == 1)/n - sum(r & yb == 0)/n * t/(1 - t) })
  for (nm in core) boot_sel[b, , nm] <- sapply(sel_thr, function(t) {
    r <- oof[ix, nm] >= t; sum(r & yb == 1)/n - sum(r & yb == 0)/n * t/(1 - t) })
}
# point estimates at selected thresholds
nb_point <- function(yy, p, t) { r <- p >= t; sum(r & yy == 1)/length(yy) - sum(r & yy == 0)/length(yy) * t/(1 - t) }
dca_sel <- do.call(rbind, lapply(sel_thr, function(t) {
  data.frame(threshold = t, model = c("treat_all", core),
             net_benefit = c(nb_point(y, rep(1, n), t), sapply(core, function(nm) nb_point(y, oof[, nm], t))),
             lo = sapply(c("treat_all", core), function(nm) unname(quantile(boot_sel[, sprintf("%.2f", t), nm], .025))),
             hi = sapply(c("treat_all", core), function(nm) unname(quantile(boot_sel[, sprintf("%.2f", t), nm], .975))))
}))
write.csv(dca_sel, file.path(STR, "tab_nested_dca_selected.csv"), row.names = FALSE)
print(dca_sel, digits = 3, row.names = FALSE)

# contrasts at selected thresholds
con_pairs <- list(c("count_class3","count"), c("count","class3"), c("count","cov_only"),
                  c("bcesd_count_class3","bcesd_count"), c("bcesd_count","bcesd"),
                  c("bcesd_count","bcesd_class3"), c("count_spline","count"),
                  c("ind12_ridge","count"))
con <- do.call(rbind, lapply(con_pairs, function(pr) {
  a <- pr[1]; b <- pr[2]
  do.call(rbind, lapply(sel_thr, function(t) {
    db <- sapply(1:Bd, function(j) {
      ix <- sample.int(n, n, replace = TRUE); yb <- y[ix]; tt <- t
      ra <- oof[ix, a] >= tt; rb <- oof[ix, b] >= tt
      (sum(ra & yb == 1)/n - sum(ra & yb == 0)/n * tt/(1 - tt)) -
        (sum(rb & yb == 1)/n - sum(rb & yb == 0)/n * tt/(1 - tt))
    })
    data.frame(model = a, comparator = b, threshold = t,
               diff = nb_point(y, oof[, a], t) - nb_point(y, oof[, b], t),
               lo = unname(quantile(db, .025)), hi = unname(quantile(db, .975)),
               p_boot = min(1, 2 * min(mean(db <= 0), mean(db >= 0))))
  }))
}))
write.csv(con, file.path(STR, "tab_nested_dca_contrasts.csv"), row.names = FALSE)
cat("\n=== DCA contrasts ===\n"); print(con, digits = 3, row.names = FALSE)

# ---- SFig 2: nested calibration decile plot (count vs class3) ----
decp <- dec[dec$model %in% c("count","class3"), ]
decp$model <- factor(ifelse(decp$model == "count", "Covariates + disease count", "Covariates + LCA class"),
                     levels = c("Covariates + disease count", "Covariates + LCA class"))
p <- ggplot(decp, aes(x = mean_pred, y = obs, colour = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey45", linewidth = 0.45) +
  geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0.006, linewidth = 0.4) +
  geom_line(linewidth = 0.65) + geom_point(size = 2.1, shape = 16) +
  scale_colour_manual(values = c("Covariates + disease count" = "#B2182B",
                                 "Covariates + LCA class" = "#2166AC")) +
  scale_x_continuous(limits = c(0.10, 0.52), breaks = seq(0.10, 0.50, 0.05)) +
  scale_y_continuous(limits = c(0.05, 0.55), breaks = seq(0.1, 0.5, 0.1)) +
  labs(x = "Mean predicted 3-year risk within decile",
       y = "Observed proportion reaching\nCESD-10 >=10 at follow-up") +
  theme_classic(base_size = 9) +
  theme(legend.position = c(0.30, 0.88), legend.title = element_blank(),
        legend.background = element_rect(fill = alpha("white", 0)), legend.key.width = unit(14, "pt"),
        axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35))
ggsave(file.path(STR, "fig_nested_calibration.png"), p, width = 4.7, height = 4.15, dpi = 300)
ggsave(file.path(STR, "fig_nested_calibration.pdf"), p, width = 4.7, height = 4.15)

# ---- SFig 1: nested DCA with bootstrap CI ----
lab <- c(cov_only = "Covariates only", count = "Covariates + count",
         class3 = "Covariates + class", count_class3 = "Covariates + count + class")
curves <- do.call(rbind, lapply(names(lab), function(nm) data.frame(threshold = thr, net_benefit = nb_app[, nm], series = lab[nm])))
curves <- rbind(curves, data.frame(threshold = thr, net_benefit = nb_all, series = "Treat all"),
                data.frame(threshold = thr, net_benefit = 0, series = "Treat none"))
curves$series <- factor(curves$series, levels = c(unname(lab), "Treat all", "Treat none"))
cols <- setNames(c("#2F5597", "#C00000", "#00A06B", "#808080", "#404040", "#404040"), c(unname(lab), "Treat all", "Treat none"))
lty <- setNames(c("solid","solid","solid","dashed","dotted","dotted"), c(unname(lab), "Treat all", "Treat none"))
bars <- dca_sel[dca_sel$model %in% names(lab) & dca_sel$threshold %in% c(0.10, 0.20, 0.30), ]
bars$series <- factor(lab[bars$model], levels = levels(curves$series))
dodge <- setNames(c(-0.0075, -0.0025, 0.0025, 0.0075), names(lab))
bars$x <- bars$threshold + dodge[bars$model]
p1 <- ggplot() +
  geom_line(data = curves, aes(threshold, net_benefit, colour = series, linetype = series), linewidth = 0.45) +
  geom_errorbar(data = bars, aes(x = x, ymin = lo, ymax = hi, colour = series), width = 0.003, linewidth = 0.35, linetype = "solid") +
  geom_point(data = bars, aes(x = x, y = net_benefit, colour = series), size = 1.1, shape = 16) +
  scale_colour_manual(values = cols, breaks = levels(curves$series), name = NULL) +
  scale_linetype_manual(values = lty, breaks = levels(curves$series), name = NULL) +
  scale_x_continuous(breaks = seq(0.1, 0.6, 0.1), limits = c(0.045, 0.605)) +
  scale_y_continuous(breaks = seq(0, 0.25, by = 0.05), labels = function(z) sprintf("%.2f", z)) +
  coord_cartesian(ylim = c(-0.02, 0.25)) +
  labs(x = "Threshold probability", y = "Net benefit") +
  theme_classic(base_size = 9) +
  theme(legend.position = c(0.80, 0.80), legend.background = element_blank(),
        legend.key.width = grid::unit(1.5, "lines"), legend.text = element_text(size = 8),
        legend.key.height = grid::unit(0.9, "lines"), legend.spacing.y = grid::unit(0.05, "lines"),
        plot.margin = margin(6, 8, 4, 4))
ggsave(file.path(STR, "fig_nested_dca.png"), p1, width = 5.42, height = 3.40, dpi = 300)
ggsave(file.path(STR, "fig_nested_dca.pdf"), p1, width = 5.42, height = 3.40)
cat("\nDONE report; outputs in", STR, "\n")
