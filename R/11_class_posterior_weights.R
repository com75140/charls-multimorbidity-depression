# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# 11_class_posterior_weights.R
# 补算两项稿件缺口（不改变任何既有结果，仅新增输出）：
#   (1) 分类别平均后验概率（posterior classification probability per class）
#   (2) IPW 稳定化权重的分布（1/5/25/50/75/95/99 分位）
# 复现 05_prospective_wave3.R 的 LCA 设定（set.seed(SEED+3), nrep=20, maxiter=5000）
# 与 08_revision_mice_ipw_poisson.R 的权重构造（稳定化 + 1st/99th 截断）
suppressPackageStartupMessages({
  library(haven); library(dplyr); library(poLCA); library(pROC)
})
SEED <- 20261124; NREP <- 20; CESD_CUT <- 10
OUT  <- DIR_REVISION
ORIG <- DIR_PROSPECTIVE
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")
LCA_R3 <- c(dyslipidemia="r3dyslipe", diabetes="r3diabe", cancer="r3cancre",
            lung_disease="r3lunge", liver_disease="r3livere", heart_disease="r3hearte",
            stroke="r3stroke", kidney_disease="r3kidneye", digestive_disease="r3digeste",
            arthritis="r3arthre", asthma="r3asthmae", memory_disease="r3memrye")
LCA_IND <- names(LCA_R3)
COLS <- c("ID","ragender","raeduc_c", unname(LCA_R3), "r3hibpe","r3cesd10","r4cesd10",
          "r3agey","r3mbmi","r3mstat","r3hukou","r3smokev","r3drinkev","r3adlfive")

cat("=== 1. 读取并重建分析样本 ===\n")
d <- haven::read_dta(CHARLS_DTA,
                     col_select = dplyr::all_of(COLS))
d <- d[, COLS]
d <- d %>% mutate(across(everything(), function(x) if (inherits(x,"haven_labelled")) as.numeric(x) else x))
d$female <- as.integer(d$ragender == 2); d$education <- d$raeduc_c
d$married <- as.integer(d$r3mstat %in% c(1,3)); d$urban <- as.integer(d$r3hukou %in% c(2,3))
d$smoking <- as.integer(d$r3smokev == 1); d$drinking <- as.integer(d$r3drinkev == 1)
d$adl <- d$r3adlfive; d$age <- d$r3agey; d$bmi <- d$r3mbmi
d$bmi[!is.na(d$bmi) & (d$bmi < 10 | d$bmi > 60)] <- NA
for (ln in LCA_IND) d[[ln]] <- d[[LCA_R3[ln]]]
d$multimorbidity_count <- rowSums(d[, LCA_IND], na.rm = TRUE)
d0 <- d %>% filter(!is.na(age), age >= 45, r3hibpe == 1, !is.na(r3cesd10))
d0 <- d0 %>% filter(if_all(all_of(LCA_IND), ~ !is.na(.)))
dbase <- d0 %>% filter(r3cesd10 < CESD_CUT)
dbase <- dbase %>% filter(!is.na(r4cesd10))
dbase$incident_depression <- as.integer(dbase$r4cesd10 >= CESD_CUT)
cat("分析样本 n =", nrow(dbase), "| 事件 =", sum(dbase$incident_depression), "\n")

cat("\n=== 2. 3 类 LCA（与原分析同设定）===\n")
lca_df12 <- as.data.frame(lapply(dbase[, LCA_IND], function(x) as.integer(x) + 1L))
f <- as.formula(paste("cbind(", paste(LCA_IND, collapse = ", "), ") ~ 1"))
set.seed(SEED + 3)
m3 <- poLCA(f, data = lca_df12, nclass = 3, nrep = NREP, maxiter = 5000,
            verbose = FALSE, graphs = FALSE, na.rm = TRUE)
probs <- sapply(m3$probs, function(m) m[, 2])
if (is.vector(probs)) probs <- matrix(probs, nrow = ncol(m3$probs))
colnames(probs) <- LCA_IND
burden <- rowSums(probs)
low <- which.min(burden)
order_vec <- c(low, setdiff(order(burden), low))
post <- m3$posterior[, order_vec, drop = FALSE]
colnames(post) <- paste0("Class ", 1:3)
pred <- max.col(post, ties.method = "first")

cat("logLik =", round(m3$llik,1), "| BIC =", round(m3$bic,1),
    "| avg max posterior =", round(mean(apply(post,1,max)), 6), "\n")
cat("类别 n:", paste(tabulate(pred), collapse = "/"), "(稿件: 1470/674/255)\n")

res <- data.frame()
for (k in 1:3) {
  idx <- pred == k
  v <- post[idx, k]
  mx <- apply(post[idx, , drop = FALSE], 1, max)
  q <- quantile(v, c(.10,.25,.50,.75,.90))
  res <- rbind(res, data.frame(
    class = paste0("Class ", k), n = sum(idx),
    mean_own_posterior = mean(v), median_own = median(v),
    q10 = q[1], q25 = q[2], q75 = q[4], q90 = q[5], min_own = min(v),
    mean_max_posterior = mean(mx),
    prop_ge_0.8 = mean(v >= 0.8), prop_lt_0.6 = mean(v < 0.6)))
}
overall <- data.frame(class = "Overall", n = length(pred),
                      mean_own_posterior = mean(apply(post,1,max)),
                      median_own = median(apply(post,1,max)),
                      q10 = NA, q25 = NA, q75 = NA, q90 = NA, min_own = NA,
                      mean_max_posterior = mean(apply(post,1,max)),
                      prop_ge_0.8 = mean(apply(post,1,max) >= 0.8),
                      prop_lt_0.6 = mean(apply(post,1,max) < 0.6))
res <- rbind(res, overall)
print(res, digits = 4, row.names = FALSE)
write.csv(res, file.path(OUT, "tab_rev_class_posterior.csv"), row.names = FALSE)

cat("\n=== 3. IPW 权重分布 ===\n")
r <- read.csv(file.path(ORIG, "baseline_risk_set_with_class.csv"))
r$lca_class <- factor(r$lca_class, levels = paste0("Class ", 1:3))
r$incident_depression <- as.integer(r$r4cesd10 >= 10)
ps_cov <- c(COV, "multimorbidity_count", "r3cesd10", "lca_class")
rp <- r[stats::complete.cases(r[, ps_cov]), ]
f_ps <- as.formula(paste("outcome_available ~", paste(ps_cov, collapse = " + ")))
ps <- glm(f_ps, data = rp, family = binomial())
rp$ps <- as.numeric(predict(ps, type = "response"))
ps_auc <- as.numeric(pROC::roc(rp$outcome_available, rp$ps, quiet = TRUE)$auc)
p_keep <- mean(rp$outcome_available)
rp$sw <- ifelse(rp$outcome_available == 1, p_keep / rp$ps, 0)
q <- quantile(rp$sw[rp$outcome_available == 1], c(0.01, 0.99))
rp$sw_t <- pmin(pmax(rp$sw, q[1]), q[2])
ra <- rp[rp$outcome_available == 1, ]
ess <- sum(ra$sw_t)^2 / sum(ra$sw_t^2)
qs <- c(0, .01, .05, .25, .50, .75, .95, .99, 1)
wd <- data.frame(quantile = paste0("p", qs*100),
                 sw = as.numeric(quantile(ra$sw, qs)),
                 sw_truncated = as.numeric(quantile(ra$sw_t, qs)))
cat("risk set n =", nrow(r), "| retained =", nrow(ra),
    "| PS AUC =", round(ps_auc,4), "| ESS =", round(ess), "\n")
cat("truncation points (1st, 99th of sw):", round(q[1],4), round(q[2],4), "\n")
cat("mean sw =", round(mean(ra$sw),4), "| mean sw_t =", round(mean(ra$sw_t),4),
    "| sd sw_t =", round(sd(ra$sw_t),4), "\n")
print(wd, digits = 4, row.names = FALSE)
write.csv(wd, file.path(OUT, "tab_rev_ipw_weight_dist.csv"), row.names = FALSE)
cat("\n=== DONE ===\n")
