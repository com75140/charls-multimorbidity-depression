# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# =============================================================================
# 05_prospective_wave3.R — 真正的前瞻设计重跑（评审 R1 根本修复）
#
# 与旧脚本 04_real_data.R 的关键区别：
#   旧：LCA 用 2018(r4*) 慢病，与 2018 抑郁结局同期 → 时序倒置
#   新：LCA 用 2015(r3*) 慢病（基线暴露），排除 2015 抑郁者，随访到 2018 看新发抑郁
#       → 暴露确实先于结局，可做真正的前瞻性声称
#
# 设计：
#   基线 2015 (wave3)：
#     - 纳入：r3hibpe==1（基线患高血压）、年龄 r3agey>=45
#     - 暴露：12 项 r3* 慢病 → LCA 分型
#     - 排除：r3cesd10>=10（基线已有抑郁）
#     - 协变量：全部基线 r3* 值（年龄 r3agey、BMI r3mbmi、婚姻 r3mstat、
#               户籍 r3hukou、吸烟 r3smokev、饮酒 r3drinkev、ADL r3adlfive；
#               教育 raeduc_c / 性别 ragender 跨 wave 固定）
#   随访结局 2018 (wave4)：r4cesd10>=10 = 新发抑郁
#   时间轴：2015→2018 约 3 年（个体事件时间不可得，仍用固定 3 年，但暴露在基线）
#
# 输出目录：output_prospective/（与旧 output_real/ 分开，便于对照）
# 修复的已知 bug（继承前作）：poLCA 1/2 编码、posterior 字段、ncol 推类别数、
#   coxph 第3列 SE、label switching 重排、reorder 映射 paste0("Class ", pred)
# =============================================================================

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(poLCA); library(survival); library(ggplot2)
})

HARMONIZED_PATH <- CHARLS_DTA
OUT_DIR <- DIR_PROSPECTIVE
SEED <- 20261124
MAX_K <- 5
NREP <- 20
CESD_CUT <- 10

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# 12 项 LCA 指示变量（r3 版本，交互变量名与旧脚本一致以便复用函数）
LCA_R3 <- c(dyslipidemia="r3dyslipe", diabetes="r3diabe", cancer="r3cancre",
            lung_disease="r3lunge", liver_disease="r3livere", heart_disease="r3hearte",
            stroke="r3stroke", kidney_disease="r3kidneye", digestive_disease="r3digeste",
            arthritis="r3arthre", asthma="r3asthmae", memory_disease="r3memrye")

# 全部需读取的列
COLS <- c("ID", "ragender", "raeduc_c",
          unname(LCA_R3), "r3hibpe", "r3cesd10", "r4cesd10",
          "r3agey", "r3mbmi", "r3mstat", "r3hukou",
          "r3smokev", "r3drinkev", "r3adlfive")

cat("=== 1. 读取基线(2015)数据 ===\n")
d <- haven::read_dta(HARMONIZED_PATH, col_select = dplyr::all_of(COLS))
# read_dta 返回列顺序按文件原始顺序，显式重排
d <- d[, COLS]
d <- d %>% mutate(across(everything(), function(x) if (inherits(x, "haven_labelled")) as.numeric(x) else x))
cat("读入 n =", nrow(d), "\n")

cat("\n=== 2. 变量清洗 ===\n")
d$female  <- as.integer(d$ragender == 2)
d$education <- d$raeduc_c
d$married <- as.integer(d$r3mstat %in% c(1, 3))       # r3mstat: 1已婚 3同居
d$urban   <- as.integer(d$r3hukou %in% c(2, 3))       # 非农+统一户籍
d$smoking <- as.integer(d$r3smokev == 1)
d$drinking<- as.integer(d$r3drinkev == 1)
d$adl     <- d$r3adlfive
d$age     <- d$r3agey
d$bmi     <- d$r3mbmi
d$bmi[!is.na(d$bmi) & (d$bmi < 10 | d$bmi > 60)] <- NA
cat("BMI 清洗后缺失:", sum(is.na(d$bmi)), "/", nrow(d), "\n")

# 重命名 LCA 指示变量为逻辑名
for (ln in names(LCA_R3)) d[[ln]] <- d[[LCA_R3[ln]]]
LCA_INDICATORS <- names(LCA_R3)

# 基线共病计数（r3）
d$multimorbidity_count <- rowSums(d[, LCA_INDICATORS], na.rm = TRUE)

cat("\n=== 3. 纳入/排除 ===\n")
# 基线高血压 + 年龄>=45 + 基线CESD完整
d0 <- d %>% filter(!is.na(age), age >= 45, r3hibpe == 1, !is.na(r3cesd10))
cat("基线高血压且>=45岁且CESD完整 n =", nrow(d0), "\n")
# 暴露(LCA指示变量)完整者
d0 <- d0 %>% filter(if_all(all_of(LCA_INDICATORS), ~ !is.na(.)))
cat("且 LCA 指标完整 n =", nrow(d0), "\n")

# 基线无抑郁者 → 风险集
dbase <- d0 %>% filter(r3cesd10 < CESD_CUT)
cat("且 2015 无抑郁(基线风险集) n =", nrow(dbase), "\n")
# 保存完整风险集（含失访者），供 IPW 敏感性分析使用
d_risk <- dbase
d_risk$outcome_available <- as.integer(!is.na(d_risk$r4cesd10))
cat("其中 2018 结局缺失(失访) n =", sum(d_risk$outcome_available == 0), "\n")
# 有 2018 结局者
dbase <- dbase %>% filter(!is.na(r4cesd10))
cat("且 2018 结局完整(分析样本) n =", nrow(dbase), "\n")
d_excluded_baseline_dep <- sum(d0$r3cesd10 >= CESD_CUT, na.rm=TRUE)
cat("因 2015 已抑郁排除 n =", d_excluded_baseline_dep, "\n")

dbase$depression_baseline <- as.integer(dbase$r3cesd10 >= CESD_CUT)
dbase$incident_depression <- as.integer(dbase$r4cesd10 >= CESD_CUT)
dbase$cesd_followup <- dbase$r4cesd10
dbase$follow_years <- 3
cat("新发抑郁例数 =", sum(dbase$incident_depression),
    "(", round(100*mean(dbase$incident_depression),1), "% )\n")

COVARIATES <- c("age", "female", "education", "married", "urban",
                "smoking", "drinking", "adl", "bmi")

cat("\n=== 4. LCA（基线2015暴露）===\n")
lca_df <- dbase[, LCA_INDICATORS]
lca_df12 <- as.data.frame(lapply(lca_df, function(x) as.integer(x) + 1L))  # poLCA 1/2
f <- as.formula(paste("cbind(", paste(LCA_INDICATORS, collapse=", "), ") ~ 1"))

models <- list(); metrics <- list()
for (k in 2:MAX_K) {
  set.seed(SEED + k)
  cat("  fitting k =", k, "...\n")
  m <- poLCA(f, data=lca_df12, nclass=k, nrep=NREP, maxiter=5000,
             verbose=FALSE, graphs=FALSE, na.rm=TRUE)
  models[[as.character(k)]] <- m
  pp <- pmin(pmax(m$posterior, 1e-12), 1)
  ent <- 1 + sum(pp*log(pp)) / (nrow(pp)*log(k))
  metrics[[as.character(k)]] <- data.frame(
    k=k, logLik=m$llik, AIC=m$aic, BIC=m$bic, entropy=ent,
    avg_posterior=mean(apply(m$posterior,1,max)), n_params=m$npar)
}
met <- dplyr::bind_rows(metrics) %>% dplyr::arrange(k)
write.csv(met, file.path(OUT_DIR, "tab0_lca_fit_indices.csv"), row.names=FALSE)
print(met)
# 选 BIC 最小
best_k <- met$k[which.min(met$BIC)]
cat("选中 k =", best_k, "(BIC 最小)\n")
sel <- models[[as.character(best_k)]]

# 条件概率（P(患病=2)）
probs <- sapply(sel$probs, function(m) m[,2])
if (is.vector(probs)) probs <- matrix(probs, nrow=ncol(sel$probs))
colnames(probs) <- LCA_INDICATORS
burden <- rowSums(probs)
# 注意：此处 probs 的行名是 poLCA 原始类别号；必须等下方重排后，
# 用 order_vec 同步重排再写出，否则与 tab1/tab3/tab4/tab5 的类别标签错位。

# 命名 + 重排（低共病型=Class 1 参照）
nm <- rep("", nrow(probs))
low <- which.min(burden); high <- which.max(burden)
nm[low] <- "Low multimorbidity"; nm[high] <- "High multimorbidity"
for (i in setdiff(seq_len(nrow(probs)), c(low, high))) {
  p <- probs[i,]; top_names <- names(sort(p, decreasing=TRUE)[1:3])
  if (all(c("dyslipidemia","diabetes") %in% top_names) || (p["dyslipidemia"]>0.6 && p["diabetes"]>0.4))
    nm[i] <- "Cardiometabolic"
  else if (p["lung_disease"]>0.5 || p["asthma"]>0.4)
    nm[i] <- "Respiratory"
  else if (p["digestive_disease"]>0.5 && p["arthritis"]>0.5)
    nm[i] <- "Gastrointestinal-musculoskeletal"
  else nm[i] <- paste0("Mixed(", paste(top_names, collapse="/"), ")")
}
order_vec <- c(low, setdiff(order(burden), low))
map <- setNames(seq_along(order_vec), paste0("Class ", order_vec))
pred <- sel$predclass
dbase$lca_class <- factor(paste0("Class ", map[paste0("Class ", pred)]),
                          levels=paste0("Class ", 1:length(order_vec)))
cls_names <- setNames(nm[order_vec], paste0("Class ", 1:length(order_vec)))
write.csv(data.frame(class=names(cls_names), name=as.vector(cls_names)),
          file.path(OUT_DIR, "tab_class_names.csv"), row.names=FALSE)
# 用与回归分析完全相同的类别顺序写出条件概率（修复标签错位）
probs_reordered <- probs[order_vec, , drop=FALSE]
write.csv(data.frame(probs_reordered,
                     class=paste0("Class ", seq_along(order_vec)),
                     name=as.vector(cls_names)),
          file.path(OUT_DIR, "tab_lca_item_probabilities.csv"), row.names=FALSE)
cat("\n类别命名(重排后):\n"); print(cls_names)

# 用主模型（在2399分析样本上拟合）给全部风险集个体分配类别，供 IPW 使用
risk_df <- d_risk[, LCA_INDICATORS]
risk_df12 <- as.data.frame(lapply(risk_df, function(x) as.integer(x) + 1L))
risk_post <- poLCA.posterior(sel, risk_df12)
risk_pred <- apply(risk_post, 1, which.max)
d_risk$lca_class <- factor(paste0("Class ", map[paste0("Class ", risk_pred)]),
                           levels=paste0("Class ", 1:length(order_vec)))
d_risk$incident_depression <- as.integer(d_risk$r4cesd10 >= CESD_CUT)
d_risk$follow_years <- 3
write.csv(d_risk, file.path(OUT_DIR, "baseline_risk_set_with_class.csv"), row.names=FALSE)
cat("完整风险集已保存 n =", nrow(d_risk),
    "(失访", sum(d_risk$outcome_available==0), ")\n")

cat("\n=== 5. 基线特征 Table 1 ===\n")
tab1 <- dbase %>%
  group_by(lca_class) %>%
  summarise(n=n(), age=mean(age,na.rm=TRUE), female=mean(female),
            cesd_followup=mean(cesd_followup,na.rm=TRUE),
            depression=mean(incident_depression),
            comorbidity=mean(multimorbidity_count), .groups="drop")
write.csv(tab1, file.path(OUT_DIR, "tab1_baseline_by_class.csv"), row.names=FALSE)
print(tab1)

cat("\n=== 6. Cox: 基线类别 → 2018 新发抑郁 ===\n")
dat <- dbase %>% filter(!is.na(follow_years), !is.na(incident_depression))
# BMI 缺失者 complete-case；报告实际 n
f_cox <- as.formula(paste("Surv(follow_years, incident_depression) ~ lca_class +",
                          paste(COVARIATES, collapse=" + ")))
m_cox <- coxph(f_cox, data=dat)
coefs <- summary(m_cox)$coefficients
class_rows <- grepl("^lca_class", rownames(coefs))
beta <- coefs[class_rows,1]; se <- coefs[class_rows,3]  # coxph 第3列是SE
res_cox <- data.frame(term=gsub("lca_class","",rownames(coefs)[class_rows]),
                      HR=exp(beta), lo=exp(beta-1.96*se), hi=exp(beta+1.96*se),
                      p=coefs[class_rows,5])
write.csv(res_cox, file.path(OUT_DIR, "tab4_cox_incident_depression.csv"), row.names=FALSE)
cat("Cox 输入行数 =", nrow(dat), "| 模型实际 n =", m_cox$n, "| 事件数 =", m_cox$nevent, "\n"); print(res_cox)

cat("\n=== 7. Logistic: 基线类别 → 2018 新发抑郁（敏感性，直接RR近似）===\n")
f_log <- as.formula(paste("incident_depression ~ lca_class +", paste(COVARIATES, collapse=" + ")))
m_log <- glm(f_log, data=dat, family=binomial())
cf <- summary(m_log)$coefficients
cr <- grepl("^lca_class", rownames(cf))
res_log <- data.frame(term=gsub("lca_class","",rownames(cf)[cr]),
                      OR=exp(cf[cr,1]), lo=exp(cf[cr,1]-1.96*cf[cr,2]),
                      hi=exp(cf[cr,1]+1.96*cf[cr,2]), p=cf[cr,4])
write.csv(res_log, file.path(OUT_DIR, "tab3_logistic_depression.csv"), row.names=FALSE)
cat("Logistic 模型实际 n =", nobs(m_log), "\n")
print(res_log)
# 样本量文件：区分"分析样本"与"回归完整案例"
write.csv(data.frame(
  stage=c("analytic_sample", "regression_complete_case"),
  n=c(nrow(dat), nobs(m_log)),
  cases=c(sum(dat$incident_depression), sum(dat$incident_depression[stats::complete.cases(dat[, c("lca_class",COVARIATES,"incident_depression")])]))),
  file.path(OUT_DIR, "tab_model_sample_sizes.csv"), row.names=FALSE)

cat("\n=== 8. 敏感性分析 ===\n")
sens <- list()
# S1: 加基线共病计数
f_s1 <- as.formula(paste("incident_depression ~ lca_class + multimorbidity_count +",
                         paste(COVARIATES, collapse=" + ")))
m_s1 <- glm(f_s1, data=dat, family=binomial())
c1 <- summary(m_s1)$coefficients; r1 <- grepl("^lca_class", rownames(c1))
sens[["S1_adjust_count"]] <- data.frame(term=gsub("lca_class","",rownames(c1)[r1]),
  OR=exp(c1[r1,1]), p=c1[r1,4])
# S2: 重度抑郁 (CESD>=14)
dat$severe <- as.integer(dat$r4cesd10 >= 14)
f_s2 <- as.formula(paste("severe ~ lca_class +", paste(COVARIATES, collapse=" + ")))
m_s2 <- glm(f_s2, data=dat, family=binomial())
c2 <- summary(m_s2)$coefficients; r2 <- grepl("^lca_class", rownames(c2))
sens[["S2_severe"]] <- data.frame(term=gsub("lca_class","",rownames(c2)[r2]),
  OR=exp(c2[r2,1]), p=c2[r2,4])
# S3: 性别分层
for (sx in c(0,1)) {
  ds <- dat %>% filter(female==sx)
  ms <- glm(f_log, data=ds, family=binomial())
  cs <- summary(ms)$coefficients; rs <- grepl("^lca_class", rownames(cs))
  sens[[paste0("S3_female",sx)]] <- data.frame(term=gsub("lca_class","",rownames(cs)[rs]),
    OR=exp(cs[rs,1]), p=cs[rs,4])
}
sens_df <- dplyr::bind_rows(sens, .id="analysis")
write.csv(sens_df, file.path(OUT_DIR, "tab5_sensitivity.csv"), row.names=FALSE)
print(sens_df)

cat("\n=== 9. 保存分析数据 ===\n")
write.csv(dbase, file.path(OUT_DIR, "analysis_data_with_class.csv"), row.names=FALSE)
cat("\n完成。所有输出在:", OUT_DIR, "\n")
