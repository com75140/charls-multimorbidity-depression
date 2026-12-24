# =============================================================================
# 20_diagnostics.R — 严格复核补充诊断
#   (a) 边界估计精确值（k=3/k=4 全样本）
#   (b) 局部独立性：肺病-哮喘共现的观察 vs 条件独立期望，及全部 66 对排序
#   (c) 呼吸道指标合并（lung OR asthma，11 指标）3 类 LCA 敏感性 + RR
#   (d) 纳入/缺失协变量/失访三组基线特征
# 输出：output_strict/tab_diag_*.csv
# =============================================================================
suppressPackageStartupMessages({ library(poLCA); library(sandwich) })
OUT <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_prospective"
STR <- "C:/Users/Lenovo/WorkBuddy AI/2026-11-24-08-37-23/charls_lca/output_strict"
SEED <- 20261124
LCA_IND <- c("dyslipidemia","diabetes","cancer","lung_disease","liver_disease",
             "heart_disease","stroke","kidney_disease","digestive_disease",
             "arthritis","asthma","memory_disease")
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")
d <- read.csv(file.path(OUT, "analysis_data_with_class.csv"))
x01 <- as.matrix(d[, LCA_IND]); x12 <- as.data.frame(lapply(d[, LCA_IND], function(z) as.integer(z) + 1L))
f <- as.formula(paste("cbind(", paste(LCA_IND, collapse = ","), ") ~ 1"))
lca0 <- as.integer(factor(d$lca_class, levels = paste0("Class ", 1:3)))

fit_lca <- function(k, seed) {
  set.seed(seed)
  poLCA(f, data = x12, nclass = k, nrep = 20, maxiter = 5000,
        verbose = FALSE, graphs = FALSE, na.rm = TRUE)
}
get_probs <- function(m) {
  k <- length(m$probs[[1]][, 1]); if (is.null(k)) k <- nrow(m$probs[[1]])
  P <- sapply(m$probs, function(mm) mm[, 2]); if (is.vector(P)) P <- matrix(P, nrow = k)
  colnames(P) <- LCA_IND; P
}
order_by_burden <- function(P) c(which.min(rowSums(P)), setdiff(order(rowSums(P)), which.min(rowSums(P))))

m3 <- fit_lca(3, SEED + 3); P3 <- get_probs(m3); o3 <- order_by_burden(P3); P3 <- P3[o3, , drop = FALSE]; pr3 <- m3$P[o3]
m4 <- fit_lca(4, SEED + 4); P4 <- get_probs(m4); o4 <- order_by_burden(P4); P4 <- P4[o4, , drop = FALSE]; pr4 <- m4$P[o4]

cat("=== (a) boundary entries (exact) ===\n")
cat("k=3 probs < 0.005 or > 0.995:\n")
w <- which(P3 < 0.005 | P3 > 0.995, arr.ind = TRUE)
for (i in seq_len(nrow(w))) cat(sprintf("  Class %d %-20s %.8f\n", w[i, 1], colnames(P3)[w[i, 2]], P3[w[i, 1], w[i, 2]]))
cat("k=4 probs < 0.005 or > 0.995:\n")
w <- which(P4 < 0.005 | P4 > 0.995, arr.ind = TRUE)
for (i in seq_len(nrow(w))) cat(sprintf("  Class %d %-20s %.8f\n", w[i, 1], colnames(P4)[w[i, 2]], P4[w[i, 1], w[i, 2]]))
cat("k=4 prior:", paste(sprintf("%.5f", pr4), collapse = " "), "\n")
cat("k=3 prior:", paste(sprintf("%.5f", pr3), collapse = " "), "\n")
diagwrite <- rbind(
  data.frame(model = "k=3", class = rownames(P3)[w <- which(P3 < 0.005 | P3 > 0.995, arr.ind = TRUE)[, 1]],
             condition = colnames(P3)[w], prob = P3[w]),
  data.frame(model = "k=4", class = rownames(P4)[apply(which(P4 < 0.005 | P4 > 0.995, arr.ind = TRUE), 1, `[`, 1)],
             condition = colnames(P4)[apply(which(P4 < 0.005 | P4 > 0.995, arr.ind = TRUE), 1, `[`, 2)],
             prob = P4[which(P4 < 0.005 | P4 > 0.995, arr.ind = TRUE)]))
write.csv(diagwrite, file.path(STR, "tab_diag_boundary_probs.csv"), row.names = FALSE)

# ---- (b) local independence: observed vs expected co-occurrence ----
cat("\n=== (b) local independence (pairs) ===\n")
pairs <- t(combn(LCA_IND, 2))
rows <- lapply(seq_len(nrow(pairs)), function(i) {
  a <- pairs[i, 1]; b <- pairs[i, 2]
  O <- mean(x01[, a] * x01[, b]); E <- sum(pr3 * P3[, a] * P3[, b])
  sdv <- sqrt(E * (1 - E) / nrow(x01))
  data.frame(var1 = a, var2 = b, observed = O, expected = E, diff = O - E,
             z = (O - E) / sdv, ratio = O / E)
})
li <- do.call(rbind, rows); li <- li[order(-abs(li$z)), ]
write.csv(li, file.path(STR, "tab_diag_local_independence.csv"), row.names = FALSE)
print(head(li, 8), digits = 3, row.names = FALSE)
cat("lung-asthma row:/n"); print(li[li$var1 == "lung_disease" & li$var2 == "asthma", ], digits = 3, row.names = FALSE)

# ---- (c) merge respiratory indicators ----
cat("\n=== (c) 11-indicator LCA merging lung disease and asthma ===\n")
d11 <- d
d11$resp <- as.integer(d11$lung_disease == 1 | d11$asthma == 1)
IND11 <- c(setdiff(LCA_IND, c("lung_disease", "asthma")), "resp")
x11 <- as.data.frame(lapply(d11[, IND11], function(z) as.integer(z) + 1L))
f11 <- as.formula(paste("cbind(", paste(IND11, collapse = ","), ") ~ 1"))
set.seed(SEED + 33)
m11 <- poLCA(f11, data = x11, nclass = 3, nrep = 20, maxiter = 5000, verbose = FALSE, graphs = FALSE, na.rm = TRUE)
P11 <- sapply(m11$probs, function(mm) mm[, 2]); if (is.vector(P11)) P11 <- matrix(P11, nrow = 3)
colnames(P11) <- IND11
o11 <- c(which.min(rowSums(P11)), setdiff(order(rowSums(P11)), which.min(rowSums(P11))))
post11 <- m11$posterior[, o11, drop = FALSE]
cls11 <- max.col(post11, ties.method = "first")
pr11 <- m11$P[o11]
cat("class sizes:", paste(tabulate(cls11), collapse = "/"), "\n")
ent <- -sum(pr11 * log(pmax(pr11, 1e-300))) / log(3)
cat("entropy:", round(ent, 3), " prior:", paste(round(pr11, 3), collapse = "/"), "\n")
print(round(P11[o11, ], 2))
d11$class11 <- factor(cls11, levels = 1:3)
cc <- stats::complete.cases(d11[, c(COV, "incident_depression")])
dd11 <- d11[cc, ]
fpo <- as.formula(paste("incident_depression ~ class11 +", paste(COV, collapse = " + ")))
mp <- glm(fpo, data = dd11, family = poisson(link = "log"))
vp <- sandwich::vcovHC(mp, type = "HC3")
b <- coef(mp)[c("class112", "class113")]; se <- sqrt(diag(vp))[c("class112", "class113")]
rr11 <- data.frame(term = c("Class 2 vs 1", "Class 3 vs 1"), RR = exp(b),
                   lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
                   p = 2 * pnorm(-abs(b / se)))
print(rr11, digits = 4, row.names = FALSE)
cat("n complete:", nrow(dd11), " events:", sum(dd11$incident_depression), "\n")
saveRDS(list(m11 = m11, P11 = P11[o11, ], pr11 = pr11, rr = rr11, cls = cls11, n = tabulate(cls11), ent = ent),
        file.path(STR, "diag_merged_resp.rds"))
write.csv(cbind(data.frame(class = 1:3, n = tabulate(cls11)), data.frame(P11[o11, ])),
          file.path(STR, "tab_diag_merged_resp_lca.csv"), row.names = FALSE)
write.csv(rr11, file.path(STR, "tab_diag_merged_resp_rr.csv"), row.names = FALSE)

# ---- (d) included vs excluded characteristics ----
cat("\n=== (d) included vs excluded ===\n")
r <- read.csv(file.path(OUT, "baseline_risk_set_with_class.csv"))
r$lca_class <- factor(r$lca_class, levels = paste0("Class ", 1:3))
r$has_outcome <- as.integer(!is.na(r$r4cesd10))
cov_cc <- stats::complete.cases(r[, c(COV, "lca_class", "multimorbidity_count")])
r$group <- ifelse(r$has_outcome == 1 & cov_cc, "Included (n=2,015)",
                  ifelse(r$has_outcome == 1 & !cov_cc, "Excluded, missing covariates (n=384)",
                         "Lost to follow-up (n=543)"))
print(table(r$group))
vars <- c("age", "female", "education", "married", "urban", "smoking", "drinking", "adl", "bmi", "r3cesd10", "multimorbidity_count")
tab_rows <- lapply(vars, function(v) {
  out <- data.frame(variable = v)
  for (g in levels(factor(r$group))) {
    x <- r[[v]][r$group == g]
    out[[g]] <- if (v %in% c("female","married","urban","smoking","drinking"))
      sprintf("%d (%.1f)", sum(x == 1, na.rm = TRUE), 100 * mean(x == 1, na.rm = TRUE))
    else sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
    out[[paste0(g, "_n")]] <- sum(!is.na(x))
  }
  out
})
tabex <- do.call(rbind, tab_rows)
print(tabex, row.names = FALSE)
write.csv(tabex, file.path(STR, "tab_diag_included_excluded.csv"), row.names = FALSE)
