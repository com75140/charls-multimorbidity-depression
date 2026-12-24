# =============================================================================
# 19_stability_bootstrap.R — 严格复核 M4：以充分迭代与多起点重做 LCA 稳定性
#   样本：2,399 名基线分析样本（12 指标完整），与原 3 类解同数据
#   每个重抽样：k=3 用 20 个随机起点、maxiter=5,000；k=2,4,5 用 5 个起点、
#   maxiter=5,000 用于 BIC 类别数选择。种子固定；并行执行。
#   报告：达到迭代上限次数、每起点是否达全局最大 LL、边界估计、标签对齐、
#   原始 2,399 人上应用 bootstrap 参数后的 ARI（主）及重抽样样本内 ARI（次）。
# 输出：output_strict/tab_stability_*.csv
# =============================================================================
suppressPackageStartupMessages({ library(poLCA); library(parallel) })
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
STR <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_strict"
dir.create(STR, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261124
B <- as.integer(Sys.getenv("STAB_B", "300"))
NW <- as.integer(Sys.getenv("STAB_WORKERS", "12"))
LCA_IND <- c("dyslipidemia","diabetes","cancer","lung_disease","liver_disease",
             "heart_disease","stroke","kidney_disease","digestive_disease",
             "arthritis","asthma","memory_disease")
d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
x01 <- as.matrix(d[, LCA_IND])                 # 0/1
x12 <- as.data.frame(lapply(d[, LCA_IND], function(z) as.integer(z) + 1L))
f <- as.formula(paste("cbind(", paste(LCA_IND, collapse = ","), ") ~ 1"))
lca0 <- as.integer(factor(d$lca_class, levels = paste0("Class ", 1:3)))

# 原 3 类解（与主分析同种子）
set.seed(SEED + 3)
m0 <- poLCA(f, data = x12, nclass = 3, nrep = 20, maxiter = 5000,
            verbose = FALSE, graphs = FALSE, na.rm = TRUE)
p0 <- sapply(m0$probs, function(mm) mm[, 2]); if (is.vector(p0)) p0 <- matrix(p0, nrow = 3)
colnames(p0) <- LCA_IND
bur0 <- rowSums(p0); ord0 <- c(which.min(bur0), setdiff(order(bur0), which.min(bur0)))
p0 <- p0[ord0, , drop = FALSE]; prior0 <- m0$P[ord0]
post0 <- m0$posterior[, ord0, drop = FALSE]
cls0 <- max.col(post0, ties.method = "first")
cat("original k=3 modal matches lca_class:", identical(cls0, lca0), "\n")

ari_fun <- function(tab) {
  n <- sum(tab); a <- rowSums(tab); b <- colSums(tab)
  sij <- sum(choose(tab, 2)); sa <- sum(choose(a, 2)); sb <- sum(choose(b, 2)); sn <- choose(n, 2)
  ex <- sa * sb / sn; mx <- (sa + sb) / 2
  if (mx == ex) return(NA_real_)
  (sij - ex) / (mx - ex)
}
rowsums_logp <- function(X01, P, prior) {
  k <- nrow(P); n <- nrow(X01)
  lp <- matrix(0, n, k)
  for (c in seq_len(k)) {
    pc <- pmin(pmax(P[c, ], 1e-10), 1 - 1e-10)
    lp[, c] <- log(prior[c]) +
      as.vector(X01 %*% log(pc) + (1 - X01) %*% log(1 - pc))
  }
  lp <- lp - apply(lp, 1, max)
  post <- exp(lp); post / rowSums(post)
}
perms3 <- function() {
  g <- function(v) if (length(v) == 1) matrix(v, 1) else do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], g(v[-i]))))
  g(1:3)
}
PERM <- perms3()
align3 <- function(P) {
  best <- NULL; bs <- Inf
  for (ii in 1:nrow(PERM)) {
    idx <- PERM[ii, ]
    s <- sum((P[idx, , drop = FALSE] - p0)^2)
    if (s < bs) { bs <- s; best <- idx }
  }
  list(idx = best, sse = bs)
}

one_rep <- function(b) {
  set.seed(SEED + 9000 + b)
  idx <- sample.int(nrow(x12), nrow(x12), replace = TRUE)
  xb <- x12[idx, , drop = FALSE]
  # ---- k=3 主稳定性（20 起点，maxiter 5000）----
  set.seed(SEED + 7000 + b)
  m3 <- poLCA(f, data = xb, nclass = 3, nrep = 20, maxiter = 5000,
              verbose = FALSE, graphs = FALSE, na.rm = TRUE)
  P3 <- sapply(m3$probs, function(mm) mm[, 2]); if (is.vector(P3)) P3 <- matrix(P3, nrow = 3)
  colnames(P3) <- LCA_IND
  al <- align3(P3)
  P3a <- P3[al$idx, , drop = FALSE]; prior3 <- m3$P[al$idx]
  # 应用参数到原始 2,399 人
  post_new <- rowsums_logp(x01, P3a, prior3)
  cls_new <- max.col(post_new, ties.method = "first")
  ari_orig <- ari_fun(table(lca0, cls_new))
  # 重抽样样本内（bootstrap 参数应用于重抽样数据；对比原类别标签）
  post_bs <- rowsums_logp(x01[idx, , drop = FALSE], P3a, prior3)
  cls_bs <- max.col(post_bs, ties.method = "first")
  ari_bs <- ari_fun(table(lca0[idx], cls_bs))
  rp <- cor(as.vector(P3a), as.vector(p0))
  # ---- BIC 选择 k=2..5：k=3 复用上面的 20 起点解；2,4,5 用 5 起点 ----
  bics <- c(k2 = NA, k3 = m3$bic, k4 = NA, k5 = NA)
  hit <- c(k2 = NA, k3 = as.integer(m3$numiter >= 5000), k4 = NA, k5 = NA)
  nhm <- c(k2 = NA, k3 = sum(abs(m3$attempts - max(m3$attempts)) < 1e-6), k4 = NA, k5 = NA)
  for (k in c(2, 4, 5)) {
    set.seed(SEED + 7100 + k * 100 + b)
    mk <- tryCatch(poLCA(f, data = xb, nclass = k, nrep = 5, maxiter = 5000,
                         verbose = FALSE, graphs = FALSE, na.rm = TRUE),
                   error = function(e) NULL)
    if (!is.null(mk)) {
      bics[paste0("k", k)] <- mk$bic
      hit[paste0("k", k)] <- as.integer(mk$numiter >= 5000)
      nhm[paste0("k", k)] <- sum(abs(mk$attempts - max(mk$attempts)) < 1e-6)
    }
  }
  sel <- names(which.min(bics))
  data.frame(
    rep = b, llik = m3$llik, bic3 = m3$bic, iter3 = m3$numiter,
    hit_limit3 = as.integer(m3$numiter >= 5000),
    starts_at_max3 = sum(abs(m3$attempts - max(m3$attempts)) < 1e-6),
    max_ll_gap3 = max(m3$attempts) - min(m3$attempts),
    boundary3 = as.integer(any(P3a < 1e-4 | P3a > 1 - 1e-4)),
    prior_min3 = min(prior3),
    align_sse = al$sse, cor_probs = rp,
    ari_original = ari_orig, ari_resample = ari_bs,
    sel_k = sel, bic2 = bics["k2"], bic4 = bics["k4"], bic5 = bics["k5"],
    hit_k2 = hit["k2"], hit_k4 = hit["k4"], hit_k5 = hit["k5"],
    starts_at_max_k2 = nhm["k2"], starts_at_max_k4 = nhm["k4"], starts_at_max_k5 = nhm["k5"],
    row.names = NULL)
}

cat("start parallel B =", B, " workers =", NW, "\n")
t0 <- Sys.time()
cl <- makeCluster(NW)
on.exit(stopCluster(cl))
clusterEvalQ(cl, suppressPackageStartupMessages(library(poLCA)))
clusterExport(cl, c("x12", "x01", "p0", "lca0", "f", "LCA_IND", "SEED", "PERM",
                    "ari_fun", "rowsums_logp", "align3", "one_rep"))
res <- parLapplyLB(cl, seq_len(B), function(b) {
  r <- tryCatch(one_rep(b), error = function(e) data.frame(rep = b, error = conditionMessage(e)))
  if (b %% 25 == 0) cat("done rep", b, "\n")
  r
})
stopCluster(cl)
el <- round(as.numeric(Sys.time() - t0, units = "secs"), 1)
cat("elapsed", el, "s\n")
res <- do.call(rbind, lapply(res, function(r) { for (nm in c("error","sel_k")) if (!(nm %in% names(r))) r[[nm]] <- NA; r }))
ok <- res[is.na(res$error) | res$error == "", ]
write.csv(res, file.path(STR, "tab_stability_replicates.csv"), row.names = FALSE)

cat("\n=== summary ===\n")
cat("valid reps:", nrow(ok), "/", B, "\n")
cat("k=3 hit maxiter:", sum(ok$hit_limit3, na.rm = TRUE), "/", nrow(ok),
    sprintf("(%.1f%%)\n", 100 * mean(ok$hit_limit3, na.rm = TRUE)))
cat("k=3 starts at max distribution:/n"); print(table(ok$starts_at_max3))
cat("k=3 boundary any:", sum(ok$boundary3, na.rm = TRUE), "/", nrow(ok), "\n")
cat("k=3 all 20 starts identical LL (gap<1e-6):", sum(ok$max_ll_gap3 < 1e-6), "/", nrow(ok), "\n")
cat("ARI original: mean", round(mean(ok$ari_original, na.rm = TRUE), 3),
    "median", round(median(ok$ari_original, na.rm = TRUE), 3),
    "2.5-97.5%", paste(round(quantile(ok$ari_original, c(.025, .975), na.rm = TRUE), 3), collapse = "-"), "\n")
cat("ARI resample: mean", round(mean(ok$ari_resample, na.rm = TRUE), 3),
    "2.5-97.5%", paste(round(quantile(ok$ari_resample, c(.025, .975), na.rm = TRUE), 3), collapse = "-"), "\n")
cat("cor_probs: mean", round(mean(ok$cor_probs, na.rm = TRUE), 3),
    "SD", round(sd(ok$cor_probs, na.rm = TRUE), 3), "\n")
cat("selected k:/n"); print(table(ok$sel_k))
cat("selected k %:\n"); print(round(100 * prop.table(table(ok$sel_k)), 1))
cat("hit maxiter by k (k2/k4/k5):", sum(ok$hit_k2, na.rm=TRUE), sum(ok$hit_k4, na.rm=TRUE), sum(ok$hit_k5, na.rm=TRUE), "\n")
cat("starts at max mean (k2/k3/k4/k5):", round(mean(ok$starts_at_max_k2, na.rm=TRUE),2), round(mean(ok$starts_at_max3),2), round(mean(ok$starts_at_max_k4, na.rm=TRUE),2), round(mean(ok$starts_at_max_k5, na.rm=TRUE),2), "\n")
cat("prior min3 range:", paste(round(range(ok$prior_min3, na.rm=TRUE), 4), collapse = "-"), "\n")
cat("bic3 range:", paste(round(range(ok$bic3, na.rm=TRUE), 1), collapse = "-"), "\n")
