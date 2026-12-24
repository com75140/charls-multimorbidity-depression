# =============================================================================
# 13_calibration.R — 校准评估（回应批注 34）
# 四个 logistic 模型（与 06_extensions.R 的 AUC/DCA 完全同一模型、同一样本）
# 输出：apparent 与 10 折交叉验证的 calibration-in-the-large、calibration slope
#       十分位校准表、校准图
# =============================================================================
suppressPackageStartupMessages({
  library(pROC); library(ggplot2)
})
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
CAL <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_calibration"
dir.create(CAL, showWarnings=FALSE, recursive=TRUE)
SEED <- 20261124

d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
d$lca_class <- factor(d$lca_class, levels = paste0("Class ", 1:3))
COV <- c("age", "female", "education", "married", "urban",
         "smoking", "drinking", "adl", "bmi")
dd <- d[stats::complete.cases(d[, c(COV, "lca_class", "incident_depression",
                                     "multimorbidity_count")]), ]
y <- dd$incident_depression
cat("n =", nrow(dd), "events =", sum(y), "rate =", mean(y), "\n")

f0 <- as.formula(paste("incident_depression ~", paste(COV, collapse = " + ")))
mods <- list(
  covariates_only = glm(f0, data = dd, family = binomial()),
  count = glm(update(f0, . ~ . + multimorbidity_count), data = dd, family = binomial()),
  lca_class = glm(update(f0, . ~ . + lca_class), data = dd, family = binomial()),
  count_plus_class = glm(update(f0, . ~ . + multimorbidity_count + lca_class),
                         data = dd, family = binomial())
)
lp <- lapply(mods, predict, type = "link", newdata = dd)
pr <- lapply(mods, predict, type = "response", newdata = dd)

# --- 10 折交叉验证的 out-of-fold 预测（与 06 同一 seed 与切片方式）---
set.seed(SEED)
folds <- sample(rep(1:10, length.out = nrow(dd)))
cv_pr <- lapply(mods, function(m) numeric(nrow(dd)))
for (k in 1:10) {
  te <- folds == k
  for (nm in names(mods)) {
    mk <- glm(formula(mods[[nm]]), data = dd[!te, ], family = binomial())
    cv_pr[[nm]][te] <- predict(mk, newdata = dd[te, ], type = "response")
  }
}
logit <- function(p) qlogis(p)

calib_one <- function(y, p, label, type) {
  l <- logit(p)
  m_citl <- glm(y ~ offset(l), family = binomial())
  ci_citl <- confint.default(m_citl)
  m_slope <- glm(y ~ l, family = binomial())
  ci_slope <- confint.default(m_slope)
  # 同时给出 slope 模型里的 intercept（综合校准截距）
  data.frame(model = label, estimates = type,
             n = length(y), events = sum(y),
             mean_pred = mean(p), obs_rate = mean(y),
             oe_ratio = mean(y) / mean(p),
             citl = unname(coef(m_citl)[1]),
             citl_lo = ci_citl[1, 1], citl_hi = ci_citl[1, 2],
             slope = unname(coef(m_slope)[2]),
             slope_lo = ci_slope[2, 1], slope_hi = ci_slope[2, 2],
             slope_int = unname(coef(m_slope)[1]),
             slope_int_lo = ci_slope[1, 1], slope_int_hi = ci_slope[1, 2],
             brier = mean((p - y)^2))
}

res <- do.call(rbind, c(
  lapply(names(mods), function(nm) calib_one(y, pr[[nm]], nm, "apparent")),
  lapply(names(mods), function(nm) calib_one(y, cv_pr[[nm]], nm, "cv10"))
))
res <- res[order(match(res$model, names(mods)), match(res$estimates, c("apparent", "cv10"))), ]
write.csv(res, file.path(CAL, "tab_calibration_summary.csv"), row.names = FALSE)
print(res[, c("model", "estimates", "mean_pred", "obs_rate", "oe_ratio", "citl",
              "slope", "slope_lo", "slope_hi")], row.names = FALSE, digits = 4)

# --- 十分位校准表（apparent），按预测风险排序均分 10 组 ---
decile_table <- function(p, label) {
  g <- cut(rank(p, ties.method = "first"), breaks = quantile(rank(p, ties.method = "first"),
            probs = seq(0, 1, 0.1)), include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(sort(unique(g)), function(gg) {
    idx <- g == gg
    n <- sum(idx); e <- sum(y[idx])
    ci <- binom.test(e, n)$conf.int
    data.frame(model = label, decile = gg, n = n, events = e,
               mean_pred = mean(p[idx]),
               obs = e / n, obs_lo = ci[1], obs_hi = ci[2])
  }))
}
dec <- rbind(decile_table(pr$count, "count"),
             decile_table(pr$lca_class, "lca_class"),
             decile_table(pr$count_plus_class, "count_plus_class"))
write.csv(dec, file.path(CAL, "tab_calibration_deciles.csv"), row.names = FALSE)
print(dec[dec$model == "count", ], row.names = FALSE, digits = 3)

# --- 交叉验证口径下的十分位（用于核对与绘图）---
cv_dec <- do.call(rbind, lapply(c("count","lca_class"), function(nm) {
  out <- decile_table(cv_pr[[nm]], nm); out$estimates <- "cv10"; out
}))
dec$estimates <- "apparent"
write.csv(rbind(dec, cv_dec), file.path(CAL, "tab_calibration_deciles.csv"), row.names = FALSE)

# 与 06 的 CV AUC 对照，确认折分一致
for (nm in names(mods)) {
  cat(sprintf("CV AUC %-16s %.4f\n", nm, as.numeric(pROC::roc(y, cv_pr[[nm]], quiet = TRUE)$auc)))
}

# --- 校准图：disease count 与 LCA class ---
decp <- cv_dec[cv_dec$model %in% c("count", "lca_class"), ]
decp$model <- factor(ifelse(decp$model == "count", "Disease count", "LCA class"),
                     levels = c("Disease count", "LCA class"))
p <- ggplot(decp, aes(x = mean_pred, y = obs, colour = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey45", linewidth = 0.45) +
  geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0.006, linewidth = 0.4) +
  geom_line(linewidth = 0.65) +
  geom_point(size = 2.1, shape = 16) +
  scale_colour_manual(values = c("Disease count" = "#B2182B", "LCA class" = "#2166AC")) +
  scale_x_continuous(limits = c(0.10, 0.52), breaks = seq(0.10, 0.50, 0.05)) +
  scale_y_continuous(limits = c(0.05, 0.55), breaks = seq(0.1, 0.5, 0.1)) +
  labs(x = "Mean predicted 3-year risk within decile",
       y = "Observed proportion with incident\ndepressive symptoms") +
  theme_classic(base_size = 9) +
  theme(legend.position = c(0.24, 0.88), legend.title = element_blank(),
        legend.background = element_rect(fill = alpha("white", 0)),
        legend.key.width = unit(14, "pt"),
        axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35))
ggsave(file.path(CAL, "fig_calibration.png"), p, width = 4.7, height = 4.15, dpi = 300)
ggsave(file.path(CAL, "fig_calibration.pdf"), p, width = 4.7, height = 4.15)
print(decp[, c("model","decile","n","events","mean_pred","obs","obs_lo","obs_hi")], row.names = FALSE, digits = 3)
