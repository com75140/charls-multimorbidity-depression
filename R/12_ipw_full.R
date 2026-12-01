# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# 12_ipw_full.R — 完整复算补充表7 的 8 个单元格（加权/未加权 × Poisson/logistic）
# 与 08_revision_mice_ipw_poisson.R 完全同一权重与样本，仅补出 logistic 分支与全精度值
suppressPackageStartupMessages({library(dplyr); library(sandwich); library(lmtest); library(pROC)})
OUT  <- DIR_REVISION
ORIG <- DIR_PROSPECTIVE
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")

r <- read.csv(file.path(ORIG, "baseline_risk_set_with_class.csv"))
r$lca_class <- factor(r$lca_class, levels = paste0("Class ", 1:3))
r$incident_depression <- as.integer(r$r4cesd10 >= 10)
ps_cov <- c(COV, "multimorbidity_count", "r3cesd10", "lca_class")
rp <- r[stats::complete.cases(r[, ps_cov]), ]
f_ps <- as.formula(paste("outcome_available ~", paste(ps_cov, collapse = " + ")))
ps <- glm(f_ps, data = rp, family = binomial())
rp$ps <- as.numeric(predict(ps, type = "response"))
p_keep <- mean(rp$outcome_available)
rp$sw <- ifelse(rp$outcome_available == 1, p_keep / rp$ps, 0)
q <- quantile(rp$sw[rp$outcome_available == 1], c(0.01, 0.99))
rp$sw_t <- pmin(pmax(rp$sw, q[1]), q[2])
ra <- rp[rp$outcome_available == 1, ]
cat("加权样本 n =", nrow(ra), "| 事件 =", sum(ra$incident_depression), "\n\n")

f <- as.formula(paste("incident_depression ~ lca_class +", paste(COV, collapse = " + ")))
pp <- c("lca_classClass 2", "lca_classClass 3")
pull <- function(fit, vcov = "HC0", w = FALSE) {
  ct <- if (w) coeftest(fit, vcov = sandwich::vcovHC(fit, type = vcov), save = TRUE)
        else   coeftest(fit, vcov = sandwich::vcovHC(fit, type = vcov))
  b <- ct[pp, 1]; se <- ct[pp, 2]
  data.frame(term = c("Class 2", "Class 3"),
             est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
             p = ct[pp, 4])
}
fit_wp <- glm(f, data = ra, weights = sw_t, family = poisson(link = "log"))
fit_up <- glm(f, data = ra, family = poisson(link = "log"))
fit_wl <- glm(f, data = ra, weights = sw_t, family = binomial())
fit_ul <- glm(f, data = ra, family = binomial())

out <- rbind(
  cbind(analysis = "Poisson RR (IPW)",        pull(fit_wp, "HC0", TRUE)),
  cbind(analysis = "Poisson RR (unweighted)", pull(fit_up, "HC0", FALSE)),
  cbind(analysis = "Logistic OR (IPW)",       pull(fit_wl, "HC0", TRUE)),
  cbind(analysis = "Logistic OR (unweighted)",pull(fit_ul, "HC0", FALSE)))
out$cell <- sprintf("%.2f (%.2f-%.2f), P=%.3f", out$est, out$lo, out$hi, out$p)
print(out, digits = 4, row.names = FALSE)
write.csv(out, file.path(OUT, "tab_rev_ipw_full.csv"), row.names = FALSE)

cat("\n=== 主模型（2,399 完整病例）Poisson，HC3 全精度，供表2 核对 ===\n")
d <- read.csv(file.path(ORIG, "analysis_data_with_class.csv"))
dat3 <- d[stats::complete.cases(d[, c("incident_depression", COV)]), ]
dat3$lca_class <- factor(dat3$lca_class, levels = paste0("Class ", 1:3))
m <- glm(f, data = dat3, family = poisson(link = "log"))
ct <- coeftest(m, vcov = sandwich::vcovHC(m, type = "HC3"))
b <- ct[pp, 1]; se <- ct[pp, 2]
main <- data.frame(term = c("Class 2", "Class 3"), n = nrow(dat3),
                   RR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
                   p_hc3 = 2 * pnorm(-abs(b / se)), p_modelbased = ct[pp, 4])
main$cell <- sprintf("%.2f (%.2f-%.2f), P=%.3f", main$RR, main$lo, main$hi, main$p_hc3)
print(main, digits = 4, row.names = FALSE)
write.csv(main, file.path(OUT, "tab_rev_main_poisson_verify.csv"), row.names = FALSE)

cat("\n=== 表3（logistic）8 格全精度，供核对 ===\n")
d$severe <- as.integer(d$r4cesd10 >= 14)
dat <- d[stats::complete.cases(d[, c("incident_depression","severe","lca_class",COV)]), ]
run <- function(fml, dd) {
  g <- glm(fml, data = dd, family = binomial())
  ci <- confint.default(g); co <- summary(g)$coefficients
  rr <- grepl("^lca_class", rownames(co))
  data.frame(term = gsub("lca_class","",rownames(co)[rr]), OR = exp(co[rr,1]),
             lo = exp(ci[rr,1]), hi = exp(ci[rr,2]), p = co[rr,4])
}
f1 <- as.formula(paste("incident_depression ~ lca_class + multimorbidity_count +", paste(COV, collapse=" + ")))
f2 <- as.formula(paste("severe ~ lca_class +", paste(COV, collapse=" + ")))
f3 <- as.formula(paste("incident_depression ~ lca_class +", paste(COV, collapse=" + ")))
t3 <- rbind(cbind(analysis="S1 adjust count", run(f1, dat)),
            cbind(analysis="S2 severe",       run(f2, dat)),
            cbind(analysis="S3 men",          run(f3, dat[dat$female==0,])),
            cbind(analysis="S3 women",        run(f3, dat[dat$female==1,])))
t3$cell <- sprintf("%.2f (%.2f-%.2f), P=%.3f", t3$OR, t3$lo, t3$hi, t3$p)
print(t3, digits = 4, row.names = FALSE)
write.csv(t3, file.path(OUT, "tab_rev_table3_verify.csv"), row.names = FALSE)
cat("\n=== DONE ===\n")
