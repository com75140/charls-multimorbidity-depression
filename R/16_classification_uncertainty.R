# =============================================================================
# 16_classification_uncertainty.R — 回应批注 39（classify-analyze / BCH / 后验加权）
# 主分析把 modal 分配的类别当作无误差暴露。本脚本补两类敏感性分析：
#   (A) 后验概率加权 modified Poisson：权重 = 个体被分入其 modal 类别的后验概率
#   (B) 伪类别抽样多重插补（M = 200 次从后验概率抽样类别）→ modified Poisson
#       → Rubin 规则合并（含类别划分不确定性）
# 样本、协变量、模型形式与主分析（07/08/13）完全一致：complete-case N = 2,015，
# 553 事件；3 类 LCA 用同一种子 set.seed(SEED + 3)、nrep = 20、maxiter = 5000 复现。
# 输出：output_extra/tab_rev_class_uncertainty.csv, tab_rev_posterior_weight_summary.csv
# =============================================================================
suppressPackageStartupMessages({
  library(poLCA); library(sandwich)
})
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
EXT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_extra"
dir.create(EXT, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261124; M_IMP <- 200
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")
LCA_IND <- c("dyslipidemia","diabetes","cancer","lung_disease","liver_disease",
             "heart_disease","stroke","kidney_disease","digestive_disease",
             "arthritis","asthma","memory_disease")

d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
d$lca_class <- factor(d$lca_class, levels = paste0("Class ", 1:3))

cat("=== 0. 复现 3 类 LCA 后验（n=2,399）===\n")
lca_df12 <- as.data.frame(lapply(d[, LCA_IND], function(x) as.integer(x) + 1L))
f_lca <- as.formula(paste("cbind(", paste(LCA_IND, collapse = ", "), ") ~ 1"))
set.seed(SEED + 3)
m3 <- poLCA(f_lca, data = lca_df12, nclass = 3, nrep = 20, maxiter = 5000,
            verbose = FALSE, graphs = FALSE, na.rm = TRUE)
p3 <- sapply(m3$probs, function(mm) mm[, 2]); if (is.vector(p3)) p3 <- matrix(p3, nrow = 3)
colnames(p3) <- LCA_IND; bur <- rowSums(p3)
low <- which.min(bur); ord <- c(low, setdiff(order(bur), low))
post <- m3$posterior[, ord, drop = FALSE]
colnames(post) <- paste0("Class ", 1:3)
pred <- max.col(post, ties.method = "first")
stopifnot(identical(paste0("Class ", pred), as.character(d$lca_class)))
cat("modal 类别与 analysis_data_with_class.csv 逐行一致；n =", nrow(d), "\n")
p_own <- post[cbind(seq_len(nrow(post)), pred)]
cat(sprintf("全样本 own posterior: mean %.4f, median %.4f, <0.60 %.1f%%, <0.80 %.1f%%\n",
            mean(p_own), median(p_own), 100*mean(p_own < .6), 100*mean(p_own < .8)))

cc <- stats::complete.cases(d[, c(COV, "lca_class", "incident_depression", "multimorbidity_count")])
dd <- d[cc, ]; post_cc <- post[cc, ]; w_cc <- p_own[cc]
cat("complete-case n =", nrow(dd), " events =", sum(dd$incident_depression), "\n")
cat(sprintf("complete-case own posterior: mean %.4f, median %.4f, <0.60 %.1f%%, <0.80 %.1f%%\n",
            mean(w_cc), median(w_cc), 100*mean(w_cc < .6), 100*mean(w_cc < .8)))

f_pois <- as.formula(paste("incident_depression ~ lca_class +", paste(COV, collapse = " + ")))
pars <- c("lca_classClass 2", "lca_classClass 3")

# 主分析（复核）：未加权 modal assignment，HC3
m0 <- glm(f_pois, data = dd, family = poisson(link = "log"))
v0 <- vcovHC(m0, type = "HC3")
b0 <- coef(m0)[pars]; se0 <- sqrt(diag(v0))[pars]

# ---------- (A) 后验概率加权 ----------
cat("\n=== A. 后验概率加权 modified Poisson ===\n")
mA <- glm(f_pois, data = dd, family = poisson(link = "log"), weights = w_cc)
vA <- vcovHC(mA, type = "HC3")
bA <- coef(mA)[pars]; seA <- sqrt(diag(vA))[pars]
cat("weights: min", round(min(w_cc), 3), " Q1", round(quantile(w_cc, .25), 3),
    " median", round(median(w_cc), 3), " mean", round(mean(w_cc), 3), "\n")
print(data.frame(term = pars, RR = exp(bA), lo = exp(bA - 1.96*seA), hi = exp(bA + 1.96*seA),
                 p = 2*pnorm(-abs(bA/seA))), digits = 4, row.names = FALSE)

# ---------- (B) 伪类别抽样多重插补（M = 200）----------
cat("\n=== B. 伪类别抽样多重插补 (M =", M_IMP, ") ===\n")
set.seed(SEED)
est <- matrix(NA_real_, M_IMP, 2); vv <- matrix(NA_real_, M_IMP, 2)
cprob <- post_cc / rowSums(post_cc)
for (m in 1:M_IMP) {
  # 联立地按个体后验抽样（每行向量一次）
  u <- runif(nrow(cprob))
  draw <- 1L + rowSums(u > t(apply(cprob, 1, cumsum))[, -3, drop = FALSE])
  # 更稳妥：逐行抽样（与上等价但避免边界）
  draw <- apply(cprob, 1, function(p) sample.int(3, 1, prob = p))
  dd$draw <- factor(paste0("Class ", draw), levels = paste0("Class ", 1:3))
  fm <- glm(update(f_pois, . ~ . - lca_class + draw), data = dd, family = poisson(link = "log"))
  vc <- vcovHC(fm, type = "HC3")
  est[m, ] <- coef(fm)[c("drawClass 2", "drawClass 3")]
  vv[m, ] <- diag(vc)[c("drawClass 2", "drawClass 3")]
  if (m %% 50 == 0) cat("  imputation", m, "/", M_IMP, "\n")
}
qbar <- colMeans(est); ub <- colMeans(vv); b <- apply(est, 2, var)
tt <- ub + (1 + 1/M_IMP) * b; seB <- sqrt(tt)
df <- (M_IMP - 1) * (1 + ub / ((1 + 1/M_IMP) * b))^2
pB <- 2 * pt(abs(qbar / seB), df = df, lower.tail = FALSE)
print(data.frame(term = pars, RR = exp(qbar), lo = exp(qbar - qt(.975, df)*seB),
                 hi = exp(qbar + qt(.975, df)*seB), p = pB, df = df,
                 fmi = b / tt), digits = 4, row.names = FALSE)

# ---------- 汇总输出 ----------
mk <- function(method, beta, se, p, note) data.frame(
  method = method, term = c("Class 2 vs Class 1", "Class 3 vs Class 1"),
  RR = exp(beta), lo = exp(beta - 1.96*se), hi = exp(beta + 1.96*se),
  p = p, note = note)
res <- rbind(
  mk("Primary modal assignment (unweighted)", b0, se0, 2*pnorm(-abs(b0/se0)), "HC3 robust SE"),
  mk("Posterior-probability-weighted", bA, seA, 2*pnorm(-abs(bA/seA)), "weights = posterior probability of assigned class; HC3 robust SE"),
  mk(sprintf("Pseudo-class-draw MI (M=%d)", M_IMP), qbar, seB, pB, "Rubin's rules; HC3 within-draw variance; t df")
)
write.csv(res, file.path(EXT, "tab_rev_class_uncertainty.csv"), row.names = FALSE)
print(res[, c("method", "term", "RR", "lo", "hi", "p")], digits = 4, row.names = FALSE)

wsum <- data.frame(
  sample = c("full_2399", "complete_case_2015"),
  n = c(nrow(d), nrow(dd)), mean_own_posterior = c(mean(p_own), mean(w_cc)),
  median_own_posterior = c(median(p_own), median(w_cc)),
  min = c(min(p_own), min(w_cc)),
  p10 = c(unname(quantile(p_own, .1)), unname(quantile(w_cc, .1))),
  prop_lt_060 = c(mean(p_own < .6), mean(w_cc < .6)),
  prop_lt_080 = c(mean(p_own < .8), mean(w_cc < .8))
)
write.csv(wsum, file.path(EXT, "tab_rev_posterior_weight_summary.csv"), row.names = FALSE)
print(wsum, digits = 4, row.names = FALSE)
cat("\n完成。输出：", EXT, "\n")
