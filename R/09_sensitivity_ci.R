# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# 09_sensitivity_ci.R — 重算表3敏感性分析的真实95%CI（C26）
# 原始 tab5_sensitivity.csv 只存 OR 与 P，表3 的 CI 由四舍五入值反推，属数据失真。
# 本脚本从完整案例重新拟合同样的4个logistic模型，直接输出 confint 的 Wald CI。
# 输出 output_revision/tab_rev_sensitivity_ci.csv，不覆盖原始结果。

suppressPackageStartupMessages({library(dplyr)})
ORIG_DIR <- DIR_PROSPECTIVE
OUT_DIR  <- DIR_REVISION
dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)

COVARIATES <- c("age", "female", "education", "married", "urban",
                "smoking", "drinking", "adl", "bmi")
d <- read.csv(file.path(ORIG_DIR, "analysis_data_with_class.csv"))
d$lca_class <- factor(d$lca_class,
                      levels=c("Class 1","Class 2","Class 3"),
                      labels=c("Class 1","Class 2","Class 3"))
# 与原始一致：回归完整案例（缺失BMI/ADL者剔除）
d$severe <- as.integer(d$r4cesd10 >= 14)
dat <- d[stats::complete.cases(d[, c("incident_depression","severe","lca_class",COVARIATES)]), ]
cat("complete cases n =", nrow(dat), "| events =", sum(dat$incident_depression), "\n")

extract <- function(model, label) {
  ci <- stats::confint.default(model)          # Wald CI on log scale
  co <- summary(model)$coefficients
  r <- grepl("^lca_class", rownames(co))
  data.frame(analysis=label,
             term=gsub("lca_class","",rownames(co)[r]),
             OR=exp(co[r,1]),
             lo=exp(ci[r,1]), hi=exp(ci[r,2]),
             p=co[r,4])
}

res <- list()
# S1: 调整共病计数
f1 <- as.formula(paste("incident_depression ~ lca_class + multimorbidity_count +",
                       paste(COVARIATES, collapse=" + ")))
res[["S1_adjust_count"]] <- extract(glm(f1, data=dat, family=binomial()), "S1_adjust_count")
# S2: 重度抑郁
f2 <- as.formula(paste("severe ~ lca_class +", paste(COVARIATES, collapse=" + ")))
res[["S2_severe"]] <- extract(glm(f2, data=dat, family=binomial()), "S2_severe")
# S3: 性别分层（female 0=男 1=女）
f3 <- as.formula(paste("incident_depression ~ lca_class +", paste(COVARIATES, collapse=" + ")))
for (sx in c(0,1)) {
  ds <- dat[dat$female==sx, ]
  res[[paste0("S3_female",sx)]] <- extract(glm(f3, data=ds, family=binomial()), paste0("S3_female",sx))
}
out <- dplyr::bind_rows(res)
write.csv(out, file.path(OUT_DIR,"tab_rev_sensitivity_ci.csv"), row.names=FALSE)
cat("\n=== 重算的真实CI ===\n")
print(out, row.names=FALSE)

# 与原反推值对照（最大差异）
old <- read.csv(file.path(ORIG_DIR,"tab5_sensitivity.csv"))
cat("\n原OR最大绝对差:", max(abs(old$OR - out$OR)), "\n")
