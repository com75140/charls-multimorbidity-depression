# =============================================================================
# 18_nested_cv.R — 严格复核 M2/M3：完整流程嵌套 10 折交叉验证
#   每个外层训练折内重新拟合 LCA（k=3 主方案；k=4 并列方案），
#   以训练折参数计算验证折后验并作模态分配；结局模型仅在训练折拟合；
#   验证折仅用于预测。固定三类/四类方案（不在折内选类数）。
#   同时评估加入基线 CESD-10 后的预测模型、计数非线性（限制立方样条）
#   与 12 项原始指标岭回归参照。
# 输出：output_strict/
# =============================================================================
suppressPackageStartupMessages({
  library(poLCA); library(pROC); library(splines); library(glmnet); library(ggplot2)
})
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
STR <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_strict"
dir.create(STR, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261124
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")
LCA_IND <- c("dyslipidemia","diabetes","cancer","lung_disease","liver_disease",
             "heart_disease","stroke","kidney_disease","digestive_disease",
             "arthritis","asthma","memory_disease")

d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
d$lca_class <- factor(d$lca_class, levels = paste0("Class ", 1:3))
cc <- stats::complete.cases(d[, c(COV, "lca_class", "incident_depression",
                                  "multimorbidity_count", "r3cesd10")])
dd <- d[cc, ]
y <- dd$incident_depression
n <- nrow(dd)
cat("complete-case n =", n, " events =", sum(y), "\n")

# ---- 后验计算：训练折 LCA 参数应用于任意受试者 ----------------------------
post_from_fit <- function(m, X, k) {
  # X: data.frame 0/1 indicators named LCA_IND
  p <- matrix(NA_real_, k, length(LCA_IND),
              dimnames = list(NULL, LCA_IND))
  for (j in seq_along(LCA_IND)) p[, j] <- m$probs[[j]][, 2]
  p <- pmin(pmax(p, 1e-10), 1 - 1e-10)
  Xm <- as.matrix(X[, LCA_IND])
  lp <- matrix(0, nrow(Xm), k)
  for (c in 1:k) {
    lp[, c] <- log(m$P[c]) +
      rowSums(Xm * log(matrix(p[c, ], nrow(Xm), length(LCA_IND), byrow = TRUE)) +
              (1 - Xm) * log(1 - matrix(p[c, ], nrow(Xm), length(LCA_IND), byrow = TRUE)))
  }
  lp <- lp - apply(lp, 1, max)
  post <- exp(lp); post <- post / rowSums(post)
  # 按平均病种负担（行和）升序排列类别，固定标签
  ord <- order(rowSums(p))
  post <- post[, ord, drop = FALSE]
  att <- list(probs = p[ord, , drop = FALSE], prior = m$P[ord])
  colnames(post) <- paste0("Class ", seq_len(k))
  list(post = post, att = att)
}

# 验证：全样本拟合的类别顺序与 analysis_data_with_class 一致
lca_full <- as.data.frame(lapply(d[, LCA_IND], function(z) as.integer(z) + 1L))
# 与完整病例分析样本同序的 LCA 输入（2026-12-23 再次评审问题 1：训练折 LCA 必须与 dtr 严格对齐）
lca_cc <- lca_full[cc, , drop = FALSE]
stopifnot(nrow(lca_cc) == nrow(dd), identical(rownames(lca_cc), rownames(dd)))
f_lca <- as.formula(paste("cbind(", paste(LCA_IND, collapse = ","), ") ~ 1"))
set.seed(SEED + 3)
m_ver <- poLCA(f_lca, data = lca_full, nclass = 3, nrep = 20, maxiter = 5000,
               verbose = FALSE, graphs = FALSE, na.rm = TRUE)
pv <- post_from_fit(m_ver, d, 3)
cat("full-fit modal class reproduction:", mean(max.col(pv$post) == as.integer(d$lca_class)), "\n")

# ---- 外层折 ---------------------------------------------------------------
set.seed(SEED)
folds <- sample(rep(1:10, length.out = n))
cat("fold sizes:", paste(tabulate(folds), collapse = "/"), "\n")

mods <- c("cov_only", "count", "count_spline", "ind12_ridge", "class3",
          "count_class3", "class4", "count_class4",
          "bcesd", "bcesd_count", "bcesd_class3", "bcesd_count_class3")
oof <- matrix(NA_real_, n, length(mods), dimnames = list(NULL, mods))
foldinfo <- list()

for (k in 1:10) {
  tr <- folds != k; te <- folds == k
  dtr <- dd[tr, ]; dte <- dd[te, ]
  set.seed(SEED + 1000 + k)
  dat_tr <- lca_cc[tr, , drop = FALSE]
  stopifnot(nrow(dat_tr) == nrow(dtr),
            identical(rownames(dat_tr), rownames(dtr)),
            !any(rownames(dat_tr) %in% rownames(dte)))
  # ---- LCA k=3 ----
  m3 <- poLCA(f_lca, data = dat_tr, nclass = 3, nrep = 20, maxiter = 5000,
              verbose = FALSE, graphs = FALSE, na.rm = TRUE)
  p3tr <- post_from_fit(m3, dtr, 3); p3te <- post_from_fit(m3, dte, 3)
  cls3_tr <- factor(max.col(p3tr$post), levels = 1:3)
  cls3_te <- factor(max.col(p3te$post), levels = 1:3)
  dtr$cls3 <- cls3_tr; dte$cls3 <- cls3_te
  # ---- LCA k=4 ----
  set.seed(SEED + 2000 + k)
  m4 <- poLCA(f_lca, data = dat_tr, nclass = 4, nrep = 20, maxiter = 5000,
              verbose = FALSE, graphs = FALSE, na.rm = TRUE)
  p4tr <- post_from_fit(m4, dtr, 4); p4te <- post_from_fit(m4, dte, 4)
  dtr$cls4 <- factor(max.col(p4tr$post), levels = 1:4)
  dte$cls4 <- factor(max.col(p4te$post), levels = 1:4)

  fit_pred <- function(f, label, d_train = dtr, d_test = dte) {
    m <- glm(f, data = d_train, family = binomial())
    oof[te, label] <<- predict(m, newdata = d_test, type = "response")
  }
  f0 <- as.formula(paste("incident_depression ~", paste(COV, collapse = " + ")))
  fit_pred(f0, "cov_only")
  fit_pred(update(f0, . ~ . + multimorbidity_count), "count")
  fit_pred(update(f0, . ~ . + splines::ns(multimorbidity_count, df = 3)), "count_spline")
  fit_pred(update(f0, . ~ . + cls3), "class3")
  fit_pred(update(f0, . ~ . + multimorbidity_count + cls3), "count_class3")
  fit_pred(update(f0, . ~ . + cls4), "class4")
  fit_pred(update(f0, . ~ . + multimorbidity_count + cls4), "count_class4")
  fit_pred(update(f0, . ~ . + r3cesd10), "bcesd")
  fit_pred(update(f0, . ~ . + r3cesd10 + multimorbidity_count), "bcesd_count")
  fit_pred(update(f0, . ~ . + r3cesd10 + cls3), "bcesd_class3")
  fit_pred(update(f0, . ~ . + r3cesd10 + multimorbidity_count + cls3), "bcesd_count_class3")

  # 12 指标岭回归（内部 10 折 cv.glmnet 选 lambda.min；含共同协变量）
  xvars <- c(COV, LCA_IND)
  xm_tr <- as.matrix(dtr[, xvars]); xm_te <- as.matrix(dte[, xvars])
  set.seed(SEED + 3000 + k)
  ridge <- cv.glmnet(xm_tr, dtr$incident_depression, family = "binomial",
                     alpha = 0, standardize = TRUE, nfolds = 10, type.measure = "deviance")
  oof[te, "ind12_ridge"] <- as.vector(predict(ridge, newx = xm_te, s = "lambda.min", type = "response"))

  foldinfo[[k]] <- data.frame(
    fold = k, n_train = sum(tr), n_test = sum(te), lca_train_n = nrow(dat_tr),
    lca3_iter = m3$numiter, lca3_ll = m3$llik,
    lca3_starts_at_max = sum(abs(m3$attempts - max(m3$attempts)) < 1e-6),
    lca4_iter = m4$numiter, lca4_ll = m4$llik,
    lca4_starts_at_max = sum(abs(m4$attempts - max(m4$attempts)) < 1e-6),
    lca3_boundary = sum(p3tr$att$probs < 1e-4 | p3tr$att$probs > 1 - 1e-4),
    lca4_boundary = sum(p4tr$att$probs < 1e-4 | p4tr$att$probs > 1 - 1e-4),
    ridge_lambda = ridge$lambda.min)
  cat(sprintf("fold %2d done: n_lca_train=%d (n_train=%d) iter3=%d iter4=%d\n",
              k, nrow(dat_tr), nrow(dtr), m3$numiter, m4$numiter))
}
foldinfo <- do.call(rbind, foldinfo)
write.csv(foldinfo, file.path(STR, "tab_nested_cv_foldinfo.csv"), row.names = FALSE)
write.csv(data.frame(ID = dd$ID, y = y, oof, check.names = FALSE),
          file.path(STR, "tab_nested_cv_oof_predictions.csv"), row.names = FALSE)

# =============================================================================
# 评价：AUC / Brier / 校准 / 配对差值与 bootstrap CI
# =============================================================================
auc_fast <- function(y, p) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
calib_one <- function(y, p) {
  lp <- qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8))
  mc <- glm(y ~ offset(lp), family = binomial())
  ms <- glm(y ~ lp, family = binomial())
  ci_c <- confint.default(mc); ci_s <- confint.default(ms)
  c(citl = unname(coef(mc)[1]), citl_lo = ci_c[1, 1], citl_hi = ci_c[1, 2],
    slope = unname(coef(ms)[2]), slope_lo = ci_s[2, 1], slope_hi = ci_s[2, 2])
}
metrics <- do.call(rbind, lapply(mods, function(nm) {
  p <- oof[, nm]
  r <- pROC::roc(y, p, quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  cal <- calib_one(y, p)
  data.frame(model = nm, n = n, events = sum(y), auc = auc_fast(y, p),
             auc_lo = ci[1], auc_hi = ci[3], brier = mean((p - y)^2),
             mean_pred = mean(p), citl = cal["citl"],
             citl_lo = cal["citl_lo"], citl_hi = cal["citl_hi"],
             slope = cal["slope"], slope_lo = cal["slope_lo"], slope_hi = cal["slope_hi"],
             row.names = NULL)
}))
write.csv(metrics, file.path(STR, "tab_nested_cv_metrics.csv"), row.names = FALSE)
print(metrics[, c("model","auc","auc_lo","auc_hi","brier","slope","slope_lo","slope_hi")],
      digits = 4, row.names = FALSE)

# ---- 配对差值（bootstrap 百分位 CI）---------------------------------------
set.seed(SEED + 7)
B <- 2000
idxB <- matrix(sample.int(n, n * B, replace = TRUE), n, B)
boot_auc <- boot_brier <- NULL
for (nm in mods) {
  p <- oof[, nm]
  boot_auc <- cbind(boot_auc, apply(idxB, 2, function(ix) auc_fast(y[ix], p[ix])))
  boot_brier <- cbind(boot_brier, apply(idxB, 2, function(ix) mean((p[ix] - y[ix])^2)))
}
colnames(boot_auc) <- colnames(boot_brier) <- mods
point_auc <- metrics$auc; names(point_auc) <- mods
point_brier <- metrics$brier; names(point_brier) <- mods

pairs <- list(
  c("count", "cov_only"), c("count", "class3"), c("count_class3", "count"),
  c("count_class3", "class3"), c("count_spline", "count"), c("ind12_ridge", "count"),
  c("class4", "count"), c("count_class4", "count"),
  c("bcesd", "cov_only"), c("bcesd_count", "bcesd"), c("bcesd_class3", "bcesd"),
  c("bcesd_count_class3", "bcesd_count"), c("bcesd_count_class3", "bcesd"),
  c("bcesd_count", "count"), c("bcesd_class3", "class3"), c("bcesd_count", "bcesd_class3")
)
get_p <- function(a, b) {
  pROC::roc.test(pROC::roc(y, oof[, a], quiet = TRUE),
                 pROC::roc(y, oof[, b], quiet = TRUE),
                 method = "delong", paired = TRUE)$p.value
}
diffs <- do.call(rbind, lapply(pairs, function(pr) {
  a <- pr[1]; b <- pr[2]
  da <- point_auc[a] - point_auc[b]
  db <- point_brier[a] - point_brier[b]
  ba <- boot_auc[, a] - boot_auc[, b]
  bb <- boot_brier[, a] - boot_brier[, b]
  data.frame(model = a, comparator = b, delta_auc = da,
             da_lo = unname(quantile(ba, .025)), da_hi = unname(quantile(ba, .975)),
             p_delong = get_p(a, b),
             delta_brier = db,
             db_lo = unname(quantile(bb, .025)), db_hi = unname(quantile(bb, .975)))
}))
write.csv(diffs, file.path(STR, "tab_nested_cv_diffs.csv"), row.names = FALSE)
print(diffs, digits = 4, row.names = FALSE)

# ---- 校准差值 bootstrap（斜率 / CITL）-------------------------------------
set.seed(SEED + 8)
Bc <- 1000
idxC <- matrix(sample.int(n, n * Bc, replace = TRUE), n, Bc)
cal_diffs <- list()
for (pr in list(c("count","class3"), c("count_class3","count"), c("class4","count"),
                c("bcesd_count","bcesd"), c("bcesd_count_class3","bcesd_count"))) {
  a <- pr[1]; b <- pr[2]; ps <- oof[, a]; pb <- oof[, b]
  dsl <- dsq <- numeric(Bc)
  for (j in 1:Bc) {
    ix <- idxC[, j]
    la <- qlogis(pmin(pmax(ps[ix], 1e-8), 1 - 1e-8))
    lb <- qlogis(pmin(pmax(pb[ix], 1e-8), 1 - 1e-8))
    yj <- y[ix]
    sa <- tryCatch(coef(glm(yj ~ la, family = binomial()))[2], error = function(e) NA)
    sb <- tryCatch(coef(glm(yj ~ lb, family = binomial()))[2], error = function(e) NA)
    dsl[j] <- sa - sb
    ca <- tryCatch(coef(glm(yj ~ offset(la), family = binomial()))[1], error = function(e) NA)
    cb <- tryCatch(coef(glm(yj ~ offset(lb), family = binomial()))[1], error = function(e) NA)
    dsq[j] <- ca - cb
  }
  cal_a <- calib_one(y, ps); cal_b <- calib_one(y, pb)
  cal_diffs[[length(cal_diffs) + 1]] <- data.frame(
    model = a, comparator = b,
    delta_slope = cal_a["slope"] - cal_b["slope"],
    ds_lo = unname(quantile(dsl, .025, na.rm = TRUE)), ds_hi = unname(quantile(dsl, .975, na.rm = TRUE)),
    delta_citl = cal_a["citl"] - cal_b["citl"],
    dc_lo = unname(quantile(dsq, .025, na.rm = TRUE)), dc_hi = unname(quantile(dsq, .975, na.rm = TRUE)))
}
cal_diffs <- do.call(rbind, cal_diffs)
write.csv(cal_diffs, file.path(STR, "tab_nested_calibration_diffs.csv"), row.names = FALSE)
print(cal_diffs, digits = 4, row.names = FALSE)
cat("part 1 done\n")
