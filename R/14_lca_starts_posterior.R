# =============================================================================
# 14_lca_starts_posterior.R — 回应批注 26（各 k 的 LL 命中次数）与批注 41
# （4 类解 Class 4 的后验概率分布）
# 复跑 05_prospective_wave3.R 的 LCA：同数据、同种子 set.seed(SEED + k)、
# 同 nrep = 20、同 maxiter = 5000，读取 poLCA 返回的 attempts 向量（20 个起点
# 各自达到的最大 LL）与 k=4 的 posterior 矩阵。
# 输出：output_extra/
# =============================================================================
suppressPackageStartupMessages({ library(poLCA) })
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
EXT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_extra"
dir.create(EXT, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261124; NREP <- 20; MAXITER <- 5000
LCA_IND <- c("dyslipidemia","diabetes","cancer","lung_disease","liver_disease",
             "heart_disease","stroke","kidney_disease","digestive_disease",
             "arthritis","asthma","memory_disease")

d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
lca_df12 <- as.data.frame(lapply(d[, LCA_IND], function(x) as.integer(x) + 1L))
f <- as.formula(paste("cbind(", paste(LCA_IND, collapse = ", "), ") ~ 1"))
ref <- read.csv(file.path(OUT, "tab0_lca_fit_indices.csv"))

cat("=== 1. k = 2..5：最大 LL 与 20 个起点的命中次数 ===\n")
hits <- list(); models <- list()
for (k in 2:5) {
  set.seed(SEED + k)
  m <- poLCA(f, data = lca_df12, nclass = k, nrep = NREP, maxiter = MAXITER,
             verbose = FALSE, graphs = FALSE, na.rm = TRUE)
  models[[as.character(k)]] <- m
  att <- m$attempts
  stopifnot(length(att) == NREP)
  mx <- max(att)
  # 命中：与最大 LL 之差在数值误差内（< 1e-6）
  nhit <- sum(abs(att - mx) < 1e-6)
  tolll <- ref$logLik[ref$k == k]
  cat(sprintf("k=%d: llik=%.6f (ref %.6f, diff %.2e) | max(attempts)=%.6f | hits=%d/%d | sorted unique diffs: %s\n",
              k, m$llik, tolll, m$llik - tolll, mx, nhit, NREP,
              paste(signif(sort(unique(round(att - mx, 6)), decreasing = TRUE), 4), collapse = ", ")))
  hits[[as.character(k)]] <- data.frame(
    k = k, n_starts = NREP, logLik_max = m$llik,
    n_starts_at_max = nhit,
    max_ll_gap_among_nonmax = if (nhit < NREP) max(mx - att[abs(att - mx) >= 1e-6]) else 0,
    n_distinct_ll = length(unique(round(att, 4))))
}
hits <- do.call(rbind, hits)
write.csv(hits, file.path(EXT, "tab_lca_starts_hits.csv"), row.names = FALSE)
print(hits, digits = 8, row.names = FALSE)

cat("\n=== 2. k = 3 后验复核（对照 S3 脚注）===\n")
m3 <- models[["3"]]
p3 <- sapply(m3$probs, function(mm) mm[, 2]); if (is.vector(p3)) p3 <- matrix(p3, nrow = 3)
colnames(p3) <- LCA_IND; bur3 <- rowSums(p3)
ord3 <- c(which.min(bur3), setdiff(order(bur3), which.min(bur3)))
post3 <- m3$posterior[, ord3, drop = FALSE]
pred3 <- max.col(post3, ties.method = "first")
s3 <- do.call(rbind, lapply(1:3, function(k) {
  idx <- pred3 == k
  data.frame(class = k, n = sum(idx), mean_post = mean(post3[idx, k]),
             prop_lt_0.60 = mean(post3[idx, k] < 0.60) * 100)
}))
print(s3, digits = 5, row.names = FALSE)

cat("\n=== 3. k = 4：类别排序与 S6 对齐；Class 4 后验分布 ===\n")
m4 <- models[["4"]]
p4 <- sapply(m4$probs, function(mm) mm[, 2]); if (is.vector(p4)) p4 <- matrix(p4, nrow = 4)
colnames(p4) <- LCA_IND; bur4 <- rowSums(p4)
ord4 <- c(which.min(bur4), setdiff(order(bur4), which.min(bur4)))
p4o <- p4[ord4, , drop = FALSE]
cat("重排后 item-response 概率（应与 S6 一致）:\n"); print(round(p4o, 2))
post4 <- m4$posterior[, ord4, drop = FALSE]
colnames(post4) <- paste0("Class ", 1:4)
pred4 <- max.col(post4, ties.method = "first")
cat("全样本 n =", nrow(d), "类别 n =", paste(tabulate(pred4), collapse = "/"), "\n")
cc <- stats::complete.cases(d[, c("age","female","education","married","urban","smoking",
                                  "drinking","adl","bmi","incident_depression","multimorbidity_count")])
cc <- cc & !is.na(d$incident_depression)
cat("完整案例 n =", sum(cc), " 类别 n =", paste(tabulate(pred4[cc]), collapse = "/"),
    " 事件 =", paste(tapply(d$incident_depression[cc], pred4[cc], sum), collapse = "/"), "\n")

res4 <- do.call(rbind, lapply(1:4, function(k) {
  idx <- pred4 == k
  v <- post4[idx, k]
  data.frame(class = paste0("Class ", k), n_full = sum(idx),
             mean_posterior = mean(v), median_posterior = median(v),
             q25 = unname(quantile(v, .25)), q75 = unname(quantile(v, .75)),
             min_posterior = min(v), max_posterior = max(v),
             prop_lt_0.60 = mean(v < 0.60) * 100,
             prop_lt_0.80 = mean(v < 0.80) * 100,
             mean_max_posterior = mean(apply(post4[idx, , drop = FALSE], 1, max)))
}))
print(res4, digits = 4, row.names = FALSE)
write.csv(res4, file.path(EXT, "tab_lca4_posterior.csv"), row.names = FALSE)

c4 <- res4[res4$class == "Class 4", ]
cat(sprintf("\nClass 4 (k=4, full n=%d): mean=%.3f median=%.3f IQR %.3f–%.3f range %.3f–%.3f, <0.60 %.1f%%, <0.80 %.1f%%\n",
            c4$n_full, c4$mean_posterior, c4$median_posterior, c4$q25, c4$q75,
            c4$min_posterior, c4$max_posterior, c4$prop_lt_0.60, c4$prop_lt_0.80))
cat("\n完成。输出：", EXT, "\n")
