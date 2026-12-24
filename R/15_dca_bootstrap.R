# =============================================================================
# 15_dca_bootstrap.R — 回应批注 47（DCA 无 CI）
# 与 06_extensions.R 完全同一数据（complete-case N=2,015）、同一四个 logistic 模型、
# 同一净获益定义与阈值网格 0.05–0.60。对参与者做非参数 bootstrap
# （B = 2,000，有放回，n = 2,015），每个重抽样内重新拟合四个模型并在该重抽样内
# 计算各阈值净获益（与表 2 apparent 净获益同口径）；2.5/97.5 百分位为 95% CI。
# 同时给出配对差值（count − class、count+class − count）的 bootstrap 分布。
# 输出：output_extra/tab_ext_dca_net_benefit_ci.csv、tab_ext_dca_contrasts_ci.csv、
#       fig_ext_dca_ci.png/.pdf
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2) })
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
EXT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_extra"
dir.create(EXT, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261124; B <- 2000

d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
d$lca_class <- factor(d$lca_class, levels = paste0("Class ", 1:3))
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")
dd <- d[stats::complete.cases(d[, c(COV, "lca_class", "incident_depression",
                                    "multimorbidity_count")]), ]
y <- dd$incident_depression
cat("n =", nrow(dd), " events =", sum(y), " rate =", round(mean(y), 4), "\n")

f0 <- as.formula(paste("incident_depression ~", paste(COV, collapse = " + ")))
forms <- list(
  covariates_only = f0,
  count = update(f0, . ~ . + multimorbidity_count),
  lca_class = update(f0, . ~ . + lca_class),
  count_plus_class = update(f0, . ~ . + multimorbidity_count + lca_class)
)
thr <- seq(0.05, 0.60, by = 0.01)
netbenefit <- function(p, y, t) {
  pb <- p >= t; tp <- sum(pb & y == 1); fp <- sum(pb & y == 0)
  tp / length(y) - fp / length(y) * t / (1 - t)
}
mods <- lapply(forms, function(f) glm(f, data = dd, family = binomial()))
pred <- lapply(mods, predict, type = "response", newdata = dd)
app <- data.frame(
  threshold = thr,
  treat_all = sapply(thr, function(t) netbenefit(rep(1, length(y)), y, t)),
  covariates_only = sapply(thr, function(t) netbenefit(pred$covariates_only, y, t)),
  count = sapply(thr, function(t) netbenefit(pred$count, y, t)),
  lca_class = sapply(thr, function(t) netbenefit(pred$lca_class, y, t)),
  count_plus_class = sapply(thr, function(t) netbenefit(pred$count_plus_class, y, t))
)
ref <- read.csv(file.path(OUT, "tab_ext_dca_net_benefit.csv"))
stopifnot(max(abs(app$treat_all - ref$treat_all)) < 1e-12,
          max(abs(app$count - ref$count)) < 1e-12,
          max(abs(app$lca_class - ref$lca_class)) < 1e-12,
          max(abs(app$count_plus_class - ref$count_plus_class)) < 1e-12,
          max(abs(app$covariates_only - ref$covariates_only)) < 1e-12)
cat("点估计与 06_extensions.R 的 tab_ext_dca_net_benefit.csv 全网格一致（差 < 1e-12）\n")

set.seed(SEED)
models <- c("treat_all", "covariates_only", "count", "lca_class", "count_plus_class")
boot <- array(NA_real_, dim = c(B, length(thr), length(models)),
              dimnames = list(NULL, sprintf("%.2f", thr), models))
t0 <- Sys.time()
for (b in 1:B) {
  idx <- sample(nrow(dd), replace = TRUE)
  db <- dd[idx, ]
  yb <- db$incident_depression
  boot[b, , "treat_all"] <- sapply(thr, function(t) netbenefit(rep(1, length(yb)), yb, t))
  for (nm in names(forms)) {
    mb <- glm(forms[[nm]], data = db, family = binomial())
    pb <- predict(mb, type = "response", newdata = db)
    boot[b, , nm] <- sapply(thr, function(t) netbenefit(pb, yb, t))
  }
  if (b %% 500 == 0) cat("  bootstrap", b, "/", B, " elapsed",
                         round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n")
}
cat("bootstrap 用时", round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n")

out <- do.call(rbind, lapply(models, function(nm) {
  data.frame(threshold = thr, model = nm, net_benefit = app[[nm]],
             boot_mean = apply(boot[, , nm], 2, mean),
             boot_sd = apply(boot[, , nm], 2, sd),
             lo = apply(boot[, , nm], 2, quantile, 0.025, names = FALSE),
             hi = apply(boot[, , nm], 2, quantile, 0.975, names = FALSE),
             n_boot = B, n = nrow(dd), events = sum(y))
}))
write.csv(out, file.path(EXT, "tab_ext_dca_net_benefit_ci.csv"), row.names = FALSE)

# 配对差值（同一重抽样内相减）
con <- list(count_minus_class = "count" , count_plus_class_minus_count = "count_plus_class")
conlst <- list(
  count_minus_class = c("count", "lca_class"),
  count_plus_class_minus_count = c("count_plus_class", "count"),
  count_minus_covariates = c("count", "covariates_only")
)
conres <- do.call(rbind, lapply(names(conlst), function(cn) {
  a <- conlst[[cn]][1]; c2 <- conlst[[cn]][2]
  db <- boot[, , a] - boot[, , c2]
  data.frame(threshold = thr, contrast = cn, diff = app[[a]] - app[[c2]],
             lo = apply(db, 2, quantile, 0.025, names = FALSE),
             hi = apply(db, 2, quantile, 0.975, names = FALSE),
             p_boot = pmin(1, 2 * pmin(colMeans(db <= 0), colMeans(db >= 0))),
             n_boot = B)
}))
write.csv(conres, file.path(EXT, "tab_ext_dca_contrasts_ci.csv"), row.names = FALSE)

cat("\n选定阈值（0.10/0.20/0.30/0.40）净获益与 95% CI：\n")
for (t in c(0.10, 0.20, 0.30, 0.40)) {
  s <- out[abs(out$threshold - t) < 1e-9, ]
  cat(sprintf("t=%.2f: ", t))
  cat(paste(sprintf("%s %.3f (%.3f-%.3f)", s$model, s$net_benefit, s$lo, s$hi), collapse = " | "), "\n")
}
cat("\n配对差值：\n")
print(conres[conres$threshold %in% c(0.10, 0.20, 0.30, 0.40), ], digits = 3, row.names = FALSE)

# ---------- 图：SFig 1（加 95% CI 误差棒）----------
lab <- c(count_plus_class = "Count + class", count = "Count only",
         lca_class = "LCA class only", covariates_only = "Covariates only",
         treat_all = "Treat all", treat_none = "Treat none")
curves <- out
curves$series <- factor(lab[curves$model], levels = unname(lab))
none <- data.frame(threshold = thr, net_benefit = 0, series = "Treat none")
curves <- rbind(curves[, c("threshold", "net_benefit", "series")], none)
cols <- c("Count + class" = "#2F5597", "Count only" = "#C00000",
          "LCA class only" = "#00A06B", "Covariates only" = "#808080",
          "Treat all" = "#404040", "Treat none" = "#404040")
lty <- c("Count + class" = "solid", "Count only" = "solid", "LCA class only" = "solid",
         "Covariates only" = "dashed", "Treat all" = "dotted", "Treat none" = "dotted")

bars <- out[out$model %in% c("covariates_only", "count", "lca_class", "count_plus_class") &
              out$threshold %in% c(0.10, 0.20, 0.30), ]
bars$series <- factor(lab[bars$model], levels = unname(lab)[1:4])
dodge <- c(covariates_only = -0.0075, count = -0.0025, lca_class = 0.0025, count_plus_class = 0.0075)
bars$x <- bars$threshold + dodge[bars$model]

p <- ggplot() +
  geom_line(data = curves, aes(threshold, net_benefit, colour = series, linetype = series),
            linewidth = 0.45) +
  geom_errorbar(data = bars, aes(x = x, ymin = lo, ymax = hi, colour = series),
                width = 0.003, linewidth = 0.35, linetype = "solid") +
  geom_point(data = bars, aes(x = x, y = net_benefit, colour = series),
             size = 1.1, shape = 16) +
  scale_colour_manual(values = cols, breaks = unname(lab), name = NULL) +
  scale_linetype_manual(values = lty, breaks = unname(lab), name = NULL) +
  scale_x_continuous(breaks = seq(0.1, 0.6, 0.1), limits = c(0.045, 0.605)) +
  scale_y_continuous(breaks = seq(0, 0.25, by = 0.05), labels = function(x) sprintf("%.2f", x)) +
  coord_cartesian(ylim = c(-0.02, 0.25)) +
  labs(x = "Threshold probability", y = "Net benefit") +
  theme_classic(base_size = 9) +
  theme(legend.position = c(0.83, 0.80), legend.background = element_blank(),
        legend.key.width = grid::unit(1.5, "lines"), legend.text = element_text(size = 8),
        legend.key.height = grid::unit(0.9, "lines"),
        legend.spacing.y = grid::unit(0.05, "lines"),
        plot.margin = margin(6, 8, 4, 4))
ggsave(file.path(EXT, "fig_ext_dca_ci.png"), p, width = 5.42, height = 3.40, dpi = 300)
ggsave(file.path(EXT, "fig_ext_dca_ci.pdf"), p, width = 5.42, height = 3.40)
cat("\n图已保存：fig_ext_dca_ci.png / .pdf\n完成。输出：", EXT, "\n")
