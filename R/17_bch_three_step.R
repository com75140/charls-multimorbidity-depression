# =============================================================================
# 17_bch_three_step.R — BCH 三步校正（Bolck-Croon-Hagenaars, 2004；Vermunt 2010）
# 目的：对“模态分配当作无误差暴露”做偏差校正，替换 S16 注中“BCH 未做”。
#   step 1：同 05/16 设定（k=3, nrep=20, maxiter=5000, set.seed(SEED+3)）复现 3 类 LCA 后验
#   step 2：D[x,c] = P(W=c | X=x)，估计式 D[x,c] = sum_{i:W_i=c} post[ix] / sum_i post[ix]；
#           BCH 权重矩阵 A = (D^{-1})^T，A[x,c] 为真实类 x 对模态类 c 的交叉权重（含负值）
#   step 3：长格式（每人 3 行，第 g 行权重 A[g, W_i]），求解 modified Poisson 得分方程
#           incident_depression ~ Class + 9 协变量；个体聚类 sandwich 方差
# 检查：sum_i A[g, W_i] 应等于 n*P(X=g)；D=I 时应复现主分析（RR 1.225 / 1.385）
# 输出：output_extra/tab_bch_three_step.csv、tab_bch_classification_matrix_{Dfull,Dcc}.csv
# =============================================================================
suppressPackageStartupMessages({ library(poLCA); library(nleqslv) })
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
EXT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_extra"
dir.create(EXT, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261124
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")
LCA_IND <- c("dyslipidemia","diabetes","cancer","lung_disease","liver_disease",
             "heart_disease","stroke","kidney_disease","digestive_disease",
             "arthritis","asthma","memory_disease")

d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
lca_df12 <- as.data.frame(lapply(d[, LCA_IND], function(x) as.integer(x) + 1L))
f_lca <- as.formula(paste("cbind(", paste(LCA_IND, collapse = ","), ") ~ 1"))
t0 <- Sys.time()
set.seed(SEED + 3)
m3 <- poLCA(f_lca, data = lca_df12, nclass = 3, nrep = 20, maxiter = 5000,
            verbose = FALSE, graphs = FALSE, na.rm = TRUE)
cat("LCA 重拟合用时", round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n")
p3 <- sapply(m3$probs, function(mm) mm[, 2]); if (is.vector(p3)) p3 <- matrix(p3, nrow = 3)
colnames(p3) <- LCA_IND; bur <- rowSums(p3)
low <- which.min(bur); ord <- c(low, setdiff(order(bur), low))
post <- m3$posterior[, ord, drop = FALSE]; colnames(post) <- paste0("Class ", 1:3)
pred <- max.col(post, ties.method = "first")
stopifnot(identical(paste0("Class ", pred), as.character(d$lca_class)))
cat("modal 类别与 analysis_data_with_class.csv 逐行一致\n")

D_of <- function(post, w) {
  eN <- colSums(post); D <- matrix(0, 3, 3,
       dimnames = list(paste0("X", 1:3), paste0("W", 1:3)))
  for (x in 1:3) for (c in 1:3) D[x, c] <- sum(post[w == c, x]) / eN[x]
  D
}
cc <- complete.cases(d[, c(COV, "lca_class", "incident_depression", "multimorbidity_count")])
Dfull <- D_of(post, pred); Dcc <- D_of(post[cc, ], pred[cc])
cat("\nD (全样本 N=2,399):\n"); print(round(Dfull, 4))
cat("\nD (complete-case N=", sum(cc), "):\n", sep = ""); print(round(Dcc, 4))
cat("\nBCH 权重矩阵 A = (D^{-1})^T (complete-case):\n"); print(round(t(solve(Dcc)), 4))
cat("负元素个数:", sum(t(solve(Dcc)) < 0), " 最小:", round(min(t(solve(Dcc))), 4), "\n")
write.csv(data.frame(Dfull), file.path(EXT, "tab_bch_classification_matrix_Dfull.csv"))
write.csv(data.frame(Dcc), file.path(EXT, "tab_bch_classification_matrix_Dcc.csv"))

dd <- d[cc, ]; y <- dd$incident_depression; wi <- pred[cc]; n <- nrow(dd)

build <- function(Dmat) {
  A <- t(solve(Dmat))
  id <- rep(seq_len(n), each = 3); g <- rep(1:3, n)
  wts <- A[cbind(g, wi[id])]
  X <- cbind(1, as.numeric(g == 2), as.numeric(g == 3), as.matrix(dd[id, COV]))
  colnames(X) <- c("(Intercept)", "Class2", "Class3", COV)
  list(X = X, wts = wts, id = id, y = y[id], g = g, A = A)
}

solve_bch <- function(dat, b0) {
  X <- dat$X; w <- dat$wts; yy <- dat$y
  Sf <- function(b) { mu <- exp(as.vector(X %*% b)); as.vector(crossprod(X, w * (yy - mu))) }
  r <- nleqslv(b0, Sf, method = "Newton", jacobian = TRUE,
               control = list(maxit = 500, ftol = 1e-12, xtol = 1e-12))
  b <- r$x
  S <- Sf(b); mu <- exp(as.vector(X %*% b))
  A <- -crossprod(X, (w * mu) * X)
  Si <- rowsum((w * (yy - mu)) * X, dat$id)
  Ainv <- solve(A)
  V <- Ainv %*% crossprod(Si) %*% t(Ainv)
  list(b = b, V = V, termcd = r$termcd, norm_s = sqrt(sum(S^2)), mu = mu)
}

m0 <- glm(incident_depression ~ lca_class + age + female + education + married +
            urban + smoking + drinking + adl + bmi, data = dd, family = poisson(link = "log"))
b0 <- c(coef(m0)[["(Intercept)"]], coef(m0)[["lca_classClass 2"]], coef(m0)[["lca_classClass 3"]],
        coef(m0)[COV])

# --- 验证 1：D = I 退化为加权 0/1，应复现主分析 ---
fid <- solve_bch(build(diag(3)), b0)
cat("\nD=I 退化检验: RR =", sprintf("%.4f", exp(fid$b[2:3])),
    " 主分析 RR =", sprintf("%.4f", exp(coef(m0)[2:3])),
    " max|diff| =", signif(max(abs(fid$b - b0)), 4), "\n")

# --- 验证 2：权重和恒等式（应等于 n*P(X=g)），以及加权事件率 ---
for (nm in c("full", "cc")) {
  Dm <- if (nm == "full") Dfull else Dcc
  dat <- build(Dm)
  cat("\nD 来源 =", nm, "：sum_i A[g,W_i] vs n*P(X=g):\n")
  for (g in 1:3) cat(sprintf("  g=%d  sum=%.1f  n*P=%.1f\n", g,
                             sum(dat$wts[dat$g == g]), n * mean(post[cc, g])))
}

res <- list()
for (nm in c("full", "cc")) {
  Dm <- if (nm == "full") Dfull else Dcc
  dat <- build(Dm); f <- solve_bch(dat, b0)
  se <- sqrt(diag(f$V))[2:3]
  res[[nm]] <- data.frame(
    D_source = nm, term = c("Class 2 vs Class 1", "Class 3 vs Class 1"),
    RR = exp(f$b[2:3]), lo = exp(f$b[2:3] - 1.96 * se), hi = exp(f$b[2:3] + 1.96 * se),
    p = 2 * pnorm(-abs(f$b[2:3] / se)), termcd = f$termcd, norm_score = f$norm_s)
  cat("\n=== BCH 三步（D 来自", nm, "）===\n")
  print(res[[nm]][, c("term", "RR", "lo", "hi", "p")], digits = 4, row.names = FALSE)
}
out <- do.call(rbind, res)
write.csv(out, file.path(EXT, "tab_bch_three_step.csv"), row.names = FALSE)
f_cc <- solve_bch(build(Dcc), b0)

# --- 附：分类矩阵摘要（对照 S16 注/主文） ---
cat("\nD 摘要：模态准确率（对角均值加权）= ",
    round(sum(diag(Dcc) * as.vector(table(wi))) / n, 4),
    "; 后验均值 own = ", round(mean(post[cbind(1:nrow(post), pred)]), 4), "\n")
A_cc <- t(solve(Dcc))
cat("BCH 校正后类别比例: ",
    paste(sprintf("%.3f", as.vector(A_cc %*% (as.vector(table(wi)) / n))), collapse = " / "),
    " | 模型期望比例: ",
    paste(sprintf("%.3f", colSums(post[cc, ]) / n), collapse = " / "), "\n")

# --- 附加：bootstrap（重抽样个体；由重抽样后验重算 D，再解得分方程）---
B <- as.integer(Sys.getenv("BCH_B", "1000"))
if (B > 0) {
  set.seed(SEED)
  t0 <- Sys.time(); bmat <- matrix(NA_real_, B, 2); fail <- 0L
  post_cc <- post[cc, ]; wi_cc <- pred[cc]
  for (b in 1:B) {
    idx <- sample(n, replace = TRUE)
    Db <- D_of(post_cc[idx, ], wi_cc[idx])
    Ab <- tryCatch(t(solve(Db)), error = function(e) NULL)
    if (is.null(Ab) || any(!is.finite(Ab))) { fail <- fail + 1L; next }
    id <- rep(seq_along(idx), each = 3); g <- rep(1:3, times = length(idx))
    wts <- Ab[cbind(g, wi_cc[idx][id])]
    Xb <- cbind(1, as.numeric(g == 2), as.numeric(g == 3), as.matrix(dd[idx, COV][id, ]))
    colnames(Xb) <- c("(Intercept)", "Class2", "Class3", COV)
    yb <- y[idx][id]
    Sfb <- function(bb) { mu <- exp(as.vector(Xb %*% bb)); as.vector(crossprod(Xb, wts * (yb - mu))) }
    rb <- tryCatch(nleqslv(f_cc$b, Sfb, method = "Newton", jacobian = TRUE,
                           control = list(maxit = 100, ftol = 1e-10, xtol = 1e-10)),
                   error = function(e) NULL)
    if (is.null(rb) || rb$termcd != 1) { fail <- fail + 1L; next }
    bmat[b, ] <- rb$x[2:3]
    if (b %% 250 == 0) cat("  bootstrap", b, "/", B, " elapsed",
                           round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n")
  }
  ok <- bmat[stats::complete.cases(bmat), , drop = FALSE]
  cat("bootstrap 完成：有效", nrow(ok), "/", B, "；用时",
      round(as.numeric(Sys.time() - t0, units = "secs"), 1), "s\n")
  bsum <- data.frame(
    term = c("Class 2 vs Class 1", "Class 3 vs Class 1"),
    boot_mean = colMeans(ok), boot_sd = apply(ok, 2, sd),
    boot_lo = apply(exp(ok), 2, quantile, 0.025, names = FALSE),
    boot_hi = apply(exp(ok), 2, quantile, 0.975, names = FALSE),
    RR = exp(f_cc$b[2:3]), se_sand = sqrt(diag(f_cc$V))[2:3], B_valid = nrow(ok))
  print(bsum, digits = 4, row.names = FALSE)
  write.csv(bsum, file.path(EXT, "tab_bch_three_step_bootstrap.csv"), row.names = FALSE)
}
cat("完成。输出:", EXT, "\n")
