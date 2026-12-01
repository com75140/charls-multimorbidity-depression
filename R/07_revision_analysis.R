# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# =============================================================================
# 07_revision_analysis.R — 按评修意见的重跑分析（C02方案A + C04方案A）
# 输出目录：output_revision/（不覆盖 output_prospective/ 原始结果）
#
# A. C02/C25/C03：主分析 Cox -> modified Poisson (log link, robust SE)，直接报 RR
#    理由：个体事件时间不可得，固定3年轴上 Cox 部分似然退化、PH不可检验，HR实为3年RR。
#    modified Poisson 直接估计 RR，无 PH 假设。
# B. C04：4类 LCA 作为并列方案重跑，并与3类做预测头对头（AUC/DeLong/CV/DCA）
# =============================================================================
suppressPackageStartupMessages({
  library(haven); library(dplyr); library(poLCA); library(sandwich)
  library(pROC); library(ggplot2)
})
if (!requireNamespace("lmtest", quietly=TRUE)) install.packages("lmtest", quiet=TRUE)
library(lmtest)

HARMONIZED_PATH <- CHARLS_DTA
OUT_DIR <- DIR_REVISION
ORIG_DIR <- DIR_PROSPECTIVE
SEED <- 20261124
NREP <- 20
CESD_CUT <- 10
dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)

LCA_R3 <- c(dyslipidemia="r3dyslipe", diabetes="r3diabe", cancer="r3cancre",
            lung_disease="r3lunge", liver_disease="r3livere", heart_disease="r3hearte",
            stroke="r3stroke", kidney_disease="r3kidneye", digestive_disease="r3digeste",
            arthritis="r3arthre", asthma="r3asthmae", memory_disease="r3memrye")
LCA_INDICATORS <- names(LCA_R3)
COVARIATES <- c("age", "female", "education", "married", "urban",
                "smoking", "drinking", "adl", "bmi")

COLS <- c("ID","ragender","raeduc_c", unname(LCA_R3), "r3hibpe","r3cesd10","r4cesd10",
          "r3agey","r3mbmi","r3mstat","r3hukou","r3smokev","r3drinkev","r3adlfive")

cat("=== 1. 读取数据（与05脚本完全相同）===\n")
d <- haven::read_dta(HARMONIZED_PATH, col_select=dplyr::all_of(COLS))
d <- d[, COLS]
d <- d %>% mutate(across(everything(), function(x) if (inherits(x,"haven_labelled")) as.numeric(x) else x))
d$female <- as.integer(d$ragender==2)
d$education <- d$raeduc_c
d$married <- as.integer(d$r3mstat %in% c(1,3))
d$urban   <- as.integer(d$r3hukou %in% c(2,3))
d$smoking <- as.integer(d$r3smokev==1)
d$drinking<- as.integer(d$r3drinkev==1)
d$adl <- d$r3adlfive; d$age <- d$r3agey; d$bmi <- d$r3mbmi
d$bmi[!is.na(d$bmi) & (d$bmi<10 | d$bmi>60)] <- NA
for (ln in LCA_INDICATORS) d[[ln]] <- d[[LCA_R3[ln]]]
d$multimorbidity_count <- rowSums(d[, LCA_INDICATORS], na.rm=TRUE)

d0 <- d %>% filter(!is.na(age), age>=45, r3hibpe==1, !is.na(r3cesd10))
d0 <- d0 %>% filter(if_all(all_of(LCA_INDICATORS), ~ !is.na(.)))
dbase <- d0 %>% filter(r3cesd10 < CESD_CUT)
d_risk <- dbase
d_risk$outcome_available <- as.integer(!is.na(d_risk$r4cesd10))
dbase <- dbase %>% filter(!is.na(r4cesd10))
dbase$incident_depression <- as.integer(dbase$r4cesd10 >= CESD_CUT)
dbase$follow_years <- 3
cat("分析样本 n =", nrow(dbase), "| 新发 =", sum(dbase$incident_depression), "\n")

dat <- dbase[, c("ID","incident_depression","follow_years","multimorbidity_count",
                 LCA_INDICATORS, COVARIATES)]
dat <- dat[stats::complete.cases(dat[, c("incident_depression", COVARIATES)]), ]
cat("回归完整案例 n =", nrow(dat), "| 事件 =", sum(dat$incident_depression), "\n")

# ---------- 共用：LCA 拟合与类别命名函数 ----------
fit_and_label <- function(k) {
  lca_df <- dbase[, LCA_INDICATORS]
  lca_df12 <- as.data.frame(lapply(lca_df, function(x) as.integer(x)+1L))
  f <- as.formula(paste("cbind(", paste(LCA_INDICATORS, collapse=", "), ") ~ 1"))
  set.seed(SEED + k)
  m <- poLCA(f, data=lca_df12, nclass=k, nrep=NREP, maxiter=5000,
             verbose=FALSE, graphs=FALSE, na.rm=TRUE)
  probs <- sapply(m$probs, function(mm) mm[,2])
  if (is.vector(probs)) probs <- matrix(probs, nrow=k)
  colnames(probs) <- LCA_INDICATORS
  burden <- rowSums(probs)
  low <- which.min(burden); high <- which.max(burden)
  nm <- rep("", k)
  nm[low] <- "Low multimorbidity"; nm[high] <- "High multimorbidity"
  for (i in setdiff(seq_len(k), c(low,high))) {
    p <- probs[i,]; top <- names(sort(p, decreasing=TRUE)[1:3])
    if (all(c("dyslipidemia","diabetes") %in% top) || (p["dyslipidemia"]>0.6 && p["diabetes"]>0.4))
      nm[i] <- "Cardiometabolic"
    else if (p["lung_disease"]>0.5 || p["asthma"]>0.4) nm[i] <- "Respiratory"
    else if (p["digestive_disease"]>0.5 && p["arthritis"]>0.5) nm[i] <- "Gastrointestinal-musculoskeletal"
    else nm[i] <- paste0("Mixed(", paste(top, collapse="/"), ")")
  }
  order_vec <- c(low, setdiff(order(burden), low))
  map <- setNames(seq_along(order_vec), paste0("Class ", order_vec))
  pred <- m$predclass
  cls <- factor(paste0("Class ", map[paste0("Class ", pred)]), levels=paste0("Class ", 1:k))
  list(model=m, probs=probs[order_vec,,drop=FALSE],
       cls=cls, names=setNames(nm[order_vec], paste0("Class ",1:k)),
       posterior=m$posterior[, order_vec, drop=FALSE])
}

# =============================================================================
# PART A：modified Poisson 报 RR（替换 Cox）
# =============================================================================
cat("\n=== PART A: modified Poisson (log link, robust SE) -> RR ===\n")
# 用原始3类 LCA 的类别分配（从 output_prospective 读取，保证与原分析一致）
orig <- read.csv(file.path(ORIG_DIR, "analysis_data_with_class.csv"))
dat3 <- orig[stats::complete.cases(orig[, c("incident_depression", COVARIATES)]), ]
dat3$lca_class <- factor(dat3$lca_class, levels=paste0("Class ",1:3))
cat("Part A 完整案例 n =", nrow(dat3), "| 事件 =", sum(dat3$incident_depression), "\n")

f_pois <- as.formula(paste("incident_depression ~ lca_class +", paste(COVARIATES, collapse=" + ")))
m_pois <- glm(f_pois, data=dat3, family=poisson(link="log"))
co <- coef(summary(m_pois))
rows <- grepl("^lca_class", rownames(co))
vc <- vcovHC(m_pois, type="HC3")
se_r <- sqrt(diag(vc))[rownames(co)[rows]]
beta <- co[rows,1]
res_rr <- data.frame(term=gsub("lca_class","",rownames(co)[rows]),
                     RR=exp(beta), lo=exp(beta-1.96*se_r), hi=exp(beta+1.96*se_r),
                     # P 必须与 CI 同源于 HC3 稳健方差；原先取 co[rows,4]（模型型 SE）会造成同一行 CI 与 P 不自洽
                     p=2*pnorm(-abs(beta/se_r)))
write.csv(res_rr, file.path(OUT_DIR,"tab_rev_poisson_RR_3class.csv"), row.names=FALSE)
cat("modified Poisson RR (3类):\n"); print(res_rr)

# logistic 也重算（与原一致，作为对照）
m_log <- glm(f_pois, data=dat3, family=binomial())
cl <- coef(summary(m_log)); rl <- grepl("^lca_class", rownames(cl))
res_or <- data.frame(term=gsub("lca_class","",rownames(cl)[rl]),
                     OR=exp(cl[rl,1]), lo=exp(cl[rl,1]-1.96*cl[rl,2]),
                     hi=exp(cl[rl,1]+1.96*cl[rl,2]), p=cl[rl,4])
write.csv(res_or, file.path(OUT_DIR,"tab_rev_logistic_3class.csv"), row.names=FALSE)

# 重新计算3类 AUC / DCA（用新RR模型预测概率，与logistic等价排序）
pred3 <- predict(m_log, type="response")
roc3 <- roc(dat3$incident_depression, pred3, quiet=TRUE)
auc3 <- as.numeric(roc3$auc)
ci3 <- ci.auc(roc3)
cat("3类 logistic AUC =", round(auc3,3), "\n")

# 计数模型 AUC（需重新算，用于头对头）
f_cnt <- as.formula(paste("incident_depression ~ multimorbidity_count +", paste(COVARIATES, collapse=" + ")))
m_cnt <- glm(f_cnt, data=dat3, family=binomial())
pred_cnt <- predict(m_cnt, type="response")
roc_cnt <- roc(dat3$incident_depression, pred_cnt, quiet=TRUE)
auc_cnt <- as.numeric(roc_cnt$auc)
D <- pROC::roc.test(roc_cnt, roc3, method="delong")
cat("count AUC =", round(auc_cnt,3), "| class AUC =", round(auc3,3),
    "| DeLong p =", signif(D$p.value,4), "\n")
auc_tab <- data.frame(model=c("count","class3"),
                      auc=c(auc_cnt,auc3),
                      lo=c(ci.auc(roc_cnt)[1], ci3[1]),
                      hi=c(ci.auc(roc_cnt)[3], ci3[3]))
write.csv(auc_tab, file.path(OUT_DIR,"tab_rev_auc_3class.csv"), row.names=FALSE)

# =============================================================================
# PART B：4类 LCA 并列方案
# =============================================================================
cat("\n=== PART B: 4-class LCA parallel solution ===\n")
fit4 <- fit_and_label(4)
write.csv(data.frame(class=names(fit4$names), name=as.vector(fit4$names)),
          file.path(OUT_DIR,"tab_rev_class4_names.csv"), row.names=FALSE)
write.csv(data.frame(fit4$probs, class=paste0("Class ",1:4)),
          file.path(OUT_DIR,"tab_rev_class4_item_probabilities.csv"), row.names=FALSE)
cat("4类命名:\n"); print(fit4$names)

# 4类完整案例（用 dbase 中的 class 分配对齐 dat）
dat4 <- dbase[, c("ID","incident_depression","multimorbidity_count",
                  LCA_INDICATORS, COVARIATES)]
dat4$lca_class <- fit4$cls
dat4 <- dat4[stats::complete.cases(dat4[, c("incident_depression", COVARIATES)]), ]
dat4$lca_class <- factor(dat4$lca_class, levels=paste0("Class ",1:4))
cat("Part B 完整案例 n =", nrow(dat4), "\n")

# 4类 modified Poisson
m4p <- glm(as.formula(paste("incident_depression ~ lca_class +", paste(COVARIATES,collapse=" + "))),
           data=dat4, family=poisson(link="log"))
co4 <- coef(summary(m4p)); r4 <- grepl("^lca_class", rownames(co4))
vc4 <- vcovHC(m4p, type="HC3"); se4 <- sqrt(diag(vc4))[rownames(co4)[r4]]
res4 <- data.frame(term=gsub("lca_class","",rownames(co4)[r4]),
                   RR=exp(co4[r4,1]), lo=exp(co4[r4,1]-1.96*se4),
                   hi=exp(co4[r4,1]+1.96*se4), p=2*pnorm(-abs(co4[r4,1]/se4)))
write.csv(res4, file.path(OUT_DIR,"tab_rev_poisson_RR_4class.csv"), row.names=FALSE)
cat("modified Poisson RR (4类):\n"); print(res4)

# 4类 logistic + AUC
m4l <- glm(as.formula(paste("incident_depression ~ lca_class +", paste(COVARIATES,collapse=" + "))),
           data=dat4, family=binomial())
cl4 <- coef(summary(m4l)); rl4 <- grepl("^lca_class", rownames(cl4))
or4 <- data.frame(term=gsub("lca_class","",rownames(cl4)[rl4]),
                  OR=exp(cl4[rl4,1]), lo=exp(cl4[rl4,1]-1.96*cl4[rl4,2]),
                  hi=exp(cl4[rl4,1]+1.96*cl4[rl4,2]), p=cl4[rl4,4])
write.csv(or4, file.path(OUT_DIR,"tab_rev_logistic_4class.csv"), row.names=FALSE)
pred4 <- predict(m4l, type="response")
roc4 <- roc(dat4$incident_depression, pred4, quiet=TRUE)
auc4 <- as.numeric(roc4$auc)
write.csv(data.frame(model="class4", auc=auc4, lo=ci.auc(roc4)[1], hi=ci.auc(roc4)[3]),
          file.path(OUT_DIR,"tab_rev_auc_4class.csv"), row.names=FALSE)
cat("4类 AUC =", round(auc4,3), "\n")

# 计数 vs 4类 DeLong：必须在同一 dat4 样本内重算 count 模型，才是配对比较
m_cnt4 <- glm(as.formula(paste("incident_depression ~ multimorbidity_count +",
                               paste(COVARIATES, collapse=" + "))),
              data=dat4, family=binomial())
pred_cnt4 <- predict(m_cnt4, type="response")
roc_cnt4 <- roc(dat4$incident_depression, pred_cnt4, quiet=TRUE)
D4 <- pROC::roc.test(roc_cnt4, roc4, method="delong")
cat("count AUC (in dat4) =", round(as.numeric(roc_cnt4$auc),3),
    "| class4 AUC =", round(auc4,3),
    "| count vs class4 DeLong p =", signif(D4$p.value,4), "\n")
write.csv(data.frame(comparison=c("count_vs_class3","count_vs_class4"),
                     p=c(D$p.value, D4$p.value)),
          file.path(OUT_DIR,"tab_rev_auc_comparison.csv"), row.names=FALSE)

# 3类 vs 4类 样本一致性检查（CSV 中 ID 丢了前导零，数值化后比对）
cat("3类与4类 complete-case 样本一致(as.numeric ID): ",
    setequal(as.numeric(dat3$ID), as.numeric(dat4$ID)), "\n")

cat("\n=== DONE: output_revision/ ===\n")
