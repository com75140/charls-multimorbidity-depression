# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# =============================================================================
# 06_extensions.R — 四项补充分析（回应评审遗留项）
#   A. AUC / 决策曲线：共病计数 vs LCA 类别 头对头预测性能比较
#   B. LCA bootstrap 稳定性：类别数选择、条件概率重现、分类一致性(ARI)
#   C. 真实缺失多重插补：mice (m=20) + Rubin 规则合并
#   D. 失访 IPW 敏感性：稳定化权重 + 加权 Cox/Logistic
#
# 用法：
#   Rscript 06_extensions.R auc mice ipw       # 快分析
#   Rscript 06_extensions.R boot                # bootstrap（较慢）
#   Rscript 06_extensions.R                     # 全部
# 输出：output_prospective/ 下 tab_ext_*.csv 与 fig_ext_dca.png
# =============================================================================

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(poLCA); library(survival)
  library(pROC); library(mice); library(sandwich); library(lmtest)
})
OUT <- DIR_PROSPECTIVE
SEED <- 20261124
COV <- c("age", "female", "education", "married", "urban",
         "smoking", "drinking", "adl", "bmi")
LCA_IND <- c("dyslipidemia","diabetes","cancer","lung_disease","liver_disease",
             "heart_disease","stroke","kidney_disease","digestive_disease",
             "arthritis","asthma","memory_disease")
args <- commandArgs(trailingOnly = TRUE)
RUN <- if (length(args) == 0) c("auc", "mice", "ipw", "boot") else args

load_analytic <- function() {
  d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
  d$lca_class <- factor(d$lca_class, levels = paste0("Class ", 1:3))
  d
}

fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# =============================================================================
# A. AUC / 决策曲线头对头比较
# =============================================================================
if ("auc" %in% RUN) {
  cat("\n===== A. AUC / 决策曲线 =====\n")
  d <- load_analytic()
  dd <- d[stats::complete.cases(d[, c(COV, "lca_class", "incident_depression",
                                       "multimorbidity_count")]), ]
  y <- dd$incident_depression
  cat("AUC 分析样本 n =", nrow(dd), "; 事件 =", sum(y), "\n")

  f0 <- as.formula(paste("incident_depression ~", paste(COV, collapse = " + ")))
  mods <- list(
    covariates_only = glm(f0, data = dd, family = binomial()),
    count = glm(update(f0, . ~ . + multimorbidity_count), data = dd, family = binomial()),
    lca_class = glm(update(f0, . ~ . + lca_class), data = dd, family = binomial()),
    count_plus_class = glm(update(f0, . ~ . + multimorbidity_count + lca_class),
                           data = dd, family = binomial())
  )
  pred <- lapply(mods, predict, type = "response", newdata = dd)
  rocs <- lapply(pred, function(p) pROC::roc(y, p, quiet = TRUE))
  auc_ci <- lapply(rocs, function(r) as.numeric(pROC::ci.auc(r, method = "delong")))

  # DeLong 配对检验：计数 vs 类别；计数 vs 计数+类别
  cmp <- list(
    count_vs_class = pROC::roc.test(rocs$count, rocs$lca_class,
                                    method = "delong", paired = TRUE)$p.value,
    count_vs_both  = pROC::roc.test(rocs$count, rocs$count_plus_class,
                                    method = "delong", paired = TRUE)$p.value
  )

  # 10 折交叉验证（乐观校正）
  set.seed(SEED)
  folds <- sample(rep(1:10, length.out = nrow(dd)))
  cv_pred <- lapply(mods, function(m) numeric(nrow(dd)))
  for (k in 1:10) {
    te <- folds == k
    for (nm in names(mods)) {
      mk <- glm(formula(mods[[nm]]), data = dd[!te, ], family = binomial())
      cv_pred[[nm]][te] <- predict(mk, newdata = dd[te, ], type = "response")
    }
  }
  cv_auc_by_fold <- sapply(names(cv_pred), function(nm) {
    ps <- numeric(nrow(dd))
    for (k in 1:10) {
      te <- folds == k
      mk <- glm(formula(mods[[nm]]), data = dd[!te, ], family = binomial())
      ps[te] <- predict(mk, newdata = dd[te, ], type = "response")
    }
    as.numeric(pROC::roc(y, ps, quiet = TRUE)$auc)
  })
  cv_brier <- sapply(cv_pred, function(p) mean((p - y)^2))
  brier <- sapply(pred, function(p) mean((p - y)^2))

  res <- data.frame(
    model = names(mods),
    n = nrow(dd),
    events = sum(y),
    auc = sapply(auc_ci, function(x) x[2]),
    auc_lo = sapply(auc_ci, function(x) x[1]),
    auc_hi = sapply(auc_ci, function(x) x[3]),
    brier = brier[names(mods)],
    cv_auc = cv_auc_by_fold[names(mods)],
    cv_brier = cv_brier[names(mods)],
    p_vs_count = c(NA, NA, cmp$count_vs_class, cmp$count_vs_both),
    stringsAsFactors = FALSE
  )
  write.csv(res, file.path(OUT, "tab_ext_auc.csv"), row.names = FALSE)
  cat("AUC 比较结果：\n"); print(res, row.names = FALSE)

  # 决策曲线：净获益 (Vickers/Elavson 形式)
  thr <- seq(0.05, 0.60, by = 0.01)
  netbenefit <- function(p, t) {
    pb <- p >= t
    tp <- sum(pb & y == 1); fp <- sum(pb & y == 0)
    tp / length(y) - fp / length(y) * t / (1 - t)
  }
  nb <- data.frame(
    threshold = thr,
    treat_all = sapply(thr, function(t) netbenefit(rep(1, length(y)), t)),
    treat_none = rep(0, length(thr)),
    covariates_only = sapply(thr, function(t) netbenefit(pred$covariates_only, t)),
    count = sapply(thr, function(t) netbenefit(pred$count, t)),
    lca_class = sapply(thr, function(t) netbenefit(pred$lca_class, t)),
    count_plus_class = sapply(thr, function(t) netbenefit(pred$count_plus_class, t))
  )
  write.csv(nb, file.path(OUT, "tab_ext_dca_net_benefit.csv"), row.names = FALSE)
  cat("阈值 0.10/0.20/0.30 处净获益：\n")
  print(nb[nb$threshold %in% c(0.10, 0.20, 0.30), ], row.names = FALSE, digits = 4)

  png(file.path(OUT, "fig_ext_dca.png"), width = 1600, height = 1100, res = 200)
  plot(thr, nb$count_plus_class, type = "l", lwd = 2, col = "#2F5597",
       ylim = c(min(nb$treat_none) - 0.01, max(nb$treat_all) + 0.02),
       xlab = "Threshold probability", ylab = "Net benefit",
       main = "Decision curve: incident depression (complete-case N=2,015)")
  lines(thr, nb$count, lwd = 2, col = "#C00000")
  lines(thr, nb$lca_class, lwd = 2, col = "#00A06B")
  lines(thr, nb$covariates_only, lwd = 1.5, lty = 2, col = "#808080")
  lines(thr, nb$treat_all, lwd = 1.2, lty = 3, col = "#404040")
  lines(thr, nb$treat_none, lwd = 1.2, lty = 3, col = "#404040")
  legend("topright", c("Count + class", "Count only", "LCA class only",
                       "Covariates only", "Treat all", "Treat none"),
         col = c("#2F5597", "#C00000", "#00A06B", "#808080", "#404040", "#404040"),
         lwd = c(2, 2, 2, 1.5, 1.2, 1.2),
         lty = c(1, 1, 1, 2, 3, 3), bty = "n", cex = 0.85)
  dev.off()
  cat("A 完成\n")
}

# =============================================================================
# C. 真实缺失多重插补
# =============================================================================
if ("mice" %in% RUN) {
  cat("\n===== C. 多重插补 =====\n")
  d <- load_analytic()
  md <- d[, c("incident_depression", "follow_years", "lca_class", COV,
              "multimorbidity_count", "r3cesd10")]
  md$class2 <- as.integer(md$lca_class == "Class 2")
  md$class3 <- as.integer(md$lca_class == "Class 3")
  md$lca_class <- NULL
  cat("插补前缺失：BMI", sum(is.na(md$bmi)), "; ADL", sum(is.na(md$adl)), "\n")

  meth <- make.method(md)
  meth[c("incident_depression", "follow_years", "class2", "class3")] <- ""
  meth["bmi"] <- "pmm"; meth["adl"] <- "pmm"
  pred_mat <- make.predictorMatrix(md)
  pred_mat[, ] <- 1; diag(pred_mat) <- 0
  pred_mat[c("incident_depression", "follow_years", "class2", "class3"), ] <- 0
  # 结局作为协变量缺失项的预测因子（不插补结局本身）
  pred_mat["bmi", "incident_depression"] <- 1
  pred_mat["adl", "incident_depression"] <- 1

  set.seed(SEED)
  imp <- mice(md, m = 20, maxit = 20, method = meth,
              predictorMatrix = pred_mat, seed = SEED, print = FALSE)
  cat("mice 收敛完成，m =", imp$m, "\n")

  f_cox  <- as.formula(paste("Surv(follow_years, incident_depression) ~ class2 + class3 +",
                             paste(COV, collapse = " + ")))
  f_log  <- as.formula(paste("incident_depression ~ class2 + class3 +",
                             paste(COV, collapse = " + ")))
  terms_use <- c("class2", "class3")

  rubin_pool <- function(fit_list, pars, transform) {
    est <- sapply(fit_list, function(f) coef(f)[pars])
    vv <- sapply(fit_list, function(f) diag(vcov(f))[pars])
    m <- length(fit_list)
    qbar <- rowMeans(est)
    b <- apply(est, 1, var)
    ub <- rowMeans(vv)
    t <- ub + (1 + 1 / m) * b
    se <- sqrt(t)
    df <- (m - 1) * (1 + ub / ((1 + 1 / m) * b))^2
    df[!is.finite(df) | b <= 0] <- Inf
    est_t <- transform(qbar)
    lo_t <- transform(qbar - qt(0.975, df) * se)
    hi_t <- transform(qbar + qt(0.975, df) * se)
    p_t <- 2 * pt(abs(qbar / se), df = df, lower.tail = FALSE)
    data.frame(term = pars, estimate = qbar, est_transformed = est_t,
               lo = lo_t, hi = hi_t, p = p_t,
               fraction_missing_info = b / t, df = df)
  }

  fits_cox <- lapply(1:imp$m, function(i) {
    coxph(f_cox, data = mice::complete(imp, i))
  })
  fits_log <- lapply(1:imp$m, function(i) {
    glm(f_log, data = mice::complete(imp, i), family = binomial())
  })
  r_cox <- rubin_pool(fits_cox, terms_use, exp)
  r_log <- rubin_pool(fits_log, terms_use, exp)
  r_cox$analysis <- "Cox_HR"; r_log$analysis <- "Logistic_OR"
  out <- rbind(r_cox, r_log)
  out$analysis <- factor(out$analysis, levels = c("Cox_HR", "Logistic_OR"))
  out <- out[order(out$analysis, out$term), ]
  write.csv(out, file.path(OUT, "tab_ext_mice.csv"), row.names = FALSE)
  cat("多重插补合并结果：\n"); print(out, row.names = FALSE, digits = 4)

  # 与完整案例对比
  cc <- md[stats::complete.cases(md[, c(COV, "class2", "class3", "incident_depression")]), ]
  cc_cox <- coxph(f_cox, data = cc)
  cc_cf <- summary(cc_cox)$coefficients
  cc_log <- glm(f_log, data = cc, family = binomial())
  cc_lf <- summary(cc_log)$coefficients
  cc_res <- data.frame(
    analysis = rep(c("Cox_HR", "Logistic_OR"), each = 2),
    term = rep(terms_use, 2),
    cc_est = c(exp(cc_cf[terms_use, 1]), exp(cc_lf[terms_use, 1])),
    cc_p = c(cc_cf[terms_use, 5], cc_lf[terms_use, 4])
  )
  write.csv(cc_res, file.path(OUT, "tab_ext_mice_completecase.csv"), row.names = FALSE)
  cat("\n完整案例对照：\n"); print(cc_res, row.names = FALSE, digits = 4)
  cat("C 完成\n")
}

# =============================================================================
# D. 失访 IPW 敏感性分析
# =============================================================================
if ("ipw" %in% RUN) {
  cat("\n===== D. 失访 IPW =====\n")
  r <- read.csv(file.path(OUT, "baseline_risk_set_with_class.csv"))
  r$lca_class <- factor(r$lca_class, levels = paste0("Class ", 1:3))
  r$incident_depression <- as.integer(r$r4cesd10 >= 10)
  cat("风险集 n =", nrow(r), "; 失访 n =", sum(r$outcome_available == 0), "\n")

  ps_cov <- c(COV, "multimorbidity_count", "r3cesd10", "lca_class")
  rp <- r[stats::complete.cases(r[, ps_cov]), ]
  cat("失访模型可用 n =", nrow(rp), "\n")
  f_ps <- as.formula(paste("outcome_available ~", paste(ps_cov, collapse = " + ")))
  ps <- glm(f_ps, data = rp, family = binomial())
  rp$ps <- as.numeric(predict(ps, type = "response"))
  ps_auc <- as.numeric(pROC::roc(rp$outcome_available, rp$ps, quiet = TRUE)$auc)

  # 稳定化权重：分子 = 边际保留概率
  p_keep <- mean(rp$outcome_available)
  rp$sw <- ifelse(rp$outcome_available == 1, p_keep / rp$ps, 0)
  q <- quantile(rp$sw[rp$outcome_available == 1], c(0.01, 0.99))
  rp$sw_t <- pmin(pmax(rp$sw, q[1]), q[2])

  ra <- rp[rp$outcome_available == 1, ]
  cat("加权分析样本 n =", nrow(ra), "; 事件 =", sum(ra$incident_depression), "\n")
  ess <- sum(ra$sw_t)^2 / sum(ra$sw_t^2)
  cat("稳定化权重 范围 =", sprintf("%.3f–%.3f", min(ra$sw_t), max(ra$sw_t)),
      "; 均值 =", sprintf("%.3f", mean(ra$sw_t)),
      "; ESS =", round(ess), "\n")

  f_cox <- as.formula(paste("Surv(follow_years, incident_depression) ~ lca_class +",
                            paste(COV, collapse = " + ")))
  f_log <- as.formula(paste("incident_depression ~ lca_class +",
                            paste(COV, collapse = " + ")))
  pars <- c("lca_classClass 2", "lca_classClass 3")

  m_cox_w <- coxph(f_cox, data = ra, weights = sw_t, robust = TRUE)
  cw <- summary(m_cox_w)$coefficients
  m_log_w <- glm(f_log, data = ra, weights = sw_t, family = binomial())
  lw <- coeftest(m_log_w, vcov = vcovHC(m_log_w, type = "HC0"))

  m_cox_u <- coxph(f_cox, data = ra)
  cu <- summary(m_cox_u)$coefficients
  m_log_u <- glm(f_log, data = ra, family = binomial())
  lu <- summary(m_log_u)$coefficients

  res <- data.frame(
    analysis = rep(c("Cox_HR_weighted", "Cox_HR_unweighted",
                     "Logistic_OR_weighted", "Logistic_OR_unweighted"), each = 2),
    term = rep(c("Class 2", "Class 3"), 4),
    estimate = c(exp(cw[pars, 1]), exp(cu[pars, 1]),
                 exp(lw[pars, 1]), exp(lu[pars, 1])),
    lo = c(exp(cw[pars, 1] - 1.96 * cw[pars, 4]),   # robust se 在第4列
           exp(cu[pars, 1] - 1.96 * cu[pars, 3]),
           exp(lw[pars, 1] - 1.96 * lw[pars, 2]),
           exp(lu[pars, 1] - 1.96 * lu[pars, 2])),
    hi = c(exp(cw[pars, 1] + 1.96 * cw[pars, 4]),
           exp(cu[pars, 1] + 1.96 * cu[pars, 3]),
           exp(lw[pars, 1] + 1.96 * lw[pars, 2]),
           exp(lu[pars, 1] + 1.96 * lu[pars, 2])),
    p = c(cw[pars, 6], cu[pars, 5], lw[pars, 4], lu[pars, 4])  # robust p 在第6列
  )
  write.csv(res, file.path(OUT, "tab_ext_ipw.csv"), row.names = FALSE)
  meta <- data.frame(ps_model_auc = ps_auc, p_keep = p_keep,
                     weight_lo = q[1], weight_hi = q[2],
                     weight_mean = mean(ra$sw_t), ess = ess,
                     risk_set_n = nrow(r), lost_n = sum(r$outcome_available == 0),
                     ps_model_n = nrow(rp), weighted_n = nrow(ra))
  write.csv(meta, file.path(OUT, "tab_ext_ipw_weights.csv"), row.names = FALSE)
  cat("IPW 结果：\n"); print(res, row.names = FALSE, digits = 4)
  cat("权重诊断：\n"); print(meta, row.names = FALSE, digits = 4)
  cat("D 完成\n")
}

# =============================================================================
# B. LCA bootstrap 稳定性
# =============================================================================
if ("boot" %in% RUN) {
  cat("\n===== B. LCA bootstrap 稳定性（较慢）=====\n")
  d <- load_analytic()
  prob_file <- read.csv(file.path(OUT, "tab_lca_item_probabilities.csv"))
  orig_prob <- as.matrix(prob_file[, LCA_IND])
  rownames(orig_prob) <- paste0("Class ", 1:3)
  orig_class <- as.integer(d$lca_class)
  lca_df <- as.data.frame(lapply(d[, LCA_IND], function(x) as.integer(x) + 1L))
  f <- as.formula(paste("cbind(", paste(LCA_IND, collapse = ", "), ") ~ 1"))

  adj_rand <- function(a, b) {
    a <- as.integer(as.factor(a)); b <- as.integer(as.factor(b))
    n <- length(a)
    tab <- table(a, b)
    c2 <- function(x) sum(x * (x - 1) / 2)
    ij <- c2(tab); ia <- c2(rowSums(tab)); ib <- c2(colSums(tab))
    tot <- choose(n, 2)
    expv <- ia * ib / tot; mx <- (ia + ib) / 2
    if (mx == expv) return(1)
    (ij - expv) / (mx - expv)
  }
  perms3 <- rbind(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))

  B <- 100
  res_b <- matrix(NA_real_, B, 4,
                  dimnames = list(NULL, c("corr_prob", "max_abs_diff", "ari", "k_best")))
  for (b in 1:B) {
    idx <- sample(nrow(lca_df), replace = TRUE)
    db <- lca_df[idx, , drop = FALSE]
    set.seed(SEED + 10000 + b)
    mb <- poLCA(f, data = db, nclass = 3, nrep = 2, maxiter = 3000,
                verbose = FALSE, graphs = FALSE, na.rm = TRUE)
    pb <- sapply(mb$probs, function(m) m[, 2])   # 12 x 3
    pb <- as.matrix(pb)
    # 对齐类别顺序（枚举 6 种排列，最小化与原始条件概率的距离）
    ds <- apply(perms3, 1, function(pm) sum((pb[pm, , drop = FALSE] - orig_prob)^2))
    pm <- perms3[which.min(ds), ]
    mapv <- integer(3); mapv[pm] <- 1:3
    res_b[b, "corr_prob"] <- cor(as.vector(pb[pm, , drop = FALSE]), as.vector(orig_prob))
    res_b[b, "max_abs_diff"] <- max(abs(pb[pm, , drop = FALSE] - orig_prob))
    res_b[b, "ari"] <- adj_rand(orig_class[idx], mapv[mb$predclass])
    # 类别数稳定性（同一 bootstrap 样本上另拟合 k=2..5）
    bicv <- numeric(4)
    for (j in 1:4) {
      k <- j + 1
      if (k == 3) { bicv[j] <- mb$bic; next }   # 复用上面 k=3 的拟合
      set.seed(SEED + 20000 + b * 10 + k)
      mk <- poLCA(f, data = db, nclass = k, nrep = 2, maxiter = 3000,
                  verbose = FALSE, graphs = FALSE, na.rm = TRUE)
      bicv[j] <- mk$bic
    }
    res_b[b, "k_best"] <- (1:4)[which.min(bicv)] + 1
    if (b %% 10 == 0) cat("  bootstrap", b, "/", B, "\n")
  }
  rb <- as.data.frame(res_b)
  write.csv(rb, file.path(OUT, "tab_ext_bootstrap_replicates.csv"), row.names = FALSE)
  summ <- data.frame(
    metric = c("B", "k_selected_3_pct", "k_selected_4_pct", "corr_prob_mean",
               "corr_prob_sd", "max_abs_diff_median", "ari_mean", "ari_sd", "ari_q025", "ari_q975"),
    value = c(B,
              100 * mean(rb$k_best == 3, na.rm = TRUE),
              100 * mean(rb$k_best == 4, na.rm = TRUE),
              mean(rb$corr_prob, na.rm = TRUE),
              sd(rb$corr_prob, na.rm = TRUE),
              median(rb$max_abs_diff, na.rm = TRUE),
              mean(rb$ari, na.rm = TRUE),
              sd(rb$ari, na.rm = TRUE),
              quantile(rb$ari, 0.025, na.rm = TRUE),
              quantile(rb$ari, 0.975, na.rm = TRUE))
  )
  write.csv(summ, file.path(OUT, "tab_ext_bootstrap_summary.csv"), row.names = FALSE)
  cat("Bootstrap 汇总：\n"); print(summ, row.names = FALSE, digits = 4)
  cat("B 完成\n")
}

cat("\n全部选定分析已完成。输出目录：", OUT, "\n")
