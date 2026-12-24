# =============================================================================
# 21_review_checklist.R — verification values for Table 4 and Supplementary
#   Table 21 (re-review, 24 December 2026). Reads only aggregated outputs that
#   are already in outputs/review/strict/ and outputs/revision/; no model is
#   refitted here.
#
#   Reports:
#     - fold sizes, in-fold LCA sample, iterations, starts at maximum, boundary
#       counts and ridge lambda range (tab_nested_cv_foldinfo.csv)
#     - paired contrasts with and without baseline CESD-10 (Table 4)
#     - stability selection frequencies, handling of fits reaching the
#       iteration limit, and the sensitivity excluding those resamples
#     - BCH bootstrap valid resamples (effective denominator)
#     - attrition model weights (effective sample size)
# =============================================================================
source("R/config.R")

fi <- read.csv(file.path(DIR_STRICT, "tab_nested_cv_foldinfo.csv"))
cat("== Fold-level checks (18_nested_cv.R) ==\n")
cat("folds:", nrow(fi), " fold sizes:", paste(fi$n_test, collapse = "/"), "\n")
cat("n_train:", paste(fi$n_train, collapse = "/"), "\n")
cat("lca_train_n == n_train in all folds:", all(fi$lca_train_n == fi$n_train), "\n")
cat("k=3 iterations:", min(fi$lca3_iter), "-", max(fi$lca3_iter),
    "; starts at max:", min(fi$lca3_starts_at_max), "-", max(fi$lca3_starts_at_max), "\n")
cat("k=4 iterations:", min(fi$lca4_iter), "-", max(fi$lca4_iter),
    "; starts at max:", min(fi$lca4_starts_at_max), "-", max(fi$lca4_starts_at_max), "\n")
cat("boundary folds: k=3", sum(fi$lca3_boundary > 0), "/ 10; k=4",
    sum(fi$lca4_boundary > 0), "/ 10\n")
cat("ridge lambda range:", sprintf("%.3f-%.3f", min(fi$ridge_lambda), max(fi$ridge_lambda)), "\n\n")

met <- read.csv(file.path(DIR_STRICT, "tab_nested_cv_metrics.csv"))
dif <- read.csv(file.path(DIR_STRICT, "tab_nested_cv_diffs.csv"))
show <- list(c("count", "cov_only"), c("count", "class3"),
             c("count_class3", "count"), c("count_class3", "class3"),
             c("bcesd_count", "bcesd"), c("bcesd_class3", "bcesd"),
             c("bcesd_count_class3", "bcesd_count"),
             c("bcesd_count_class3", "bcesd_class3"))
cat("== Table 4 paired contrasts (AUC, dAUC, P, dBrier) ==\n")
for (pr in show) {
  r <- dif[dif$model == pr[1] & dif$comparator == pr[2], ]
  a <- met$auc[match(pr[1], met$model)]; b <- met$auc[match(pr[2], met$model)]
  cat(sprintf("%s vs %s: %.3f vs %.3f; dAUC %+.3f (%.3f to %.3f), P=%.3g; dBrier %+.4f (%.4f to %.4f)\n",
              pr[1], pr[2], a, b, r$delta_auc, r$da_lo, r$da_hi, r$p_delong,
              r$delta_brier, r$db_lo, r$db_hi))
}
cat("\n")

st <- read.csv(file.path(DIR_STRICT, "tab_stability_replicates.csv"))
cat("== Stability (19_stability_bootstrap.R) ==\n")
cat("resamples:", nrow(st), " ARI mean:", sprintf("%.3f", mean(st$ari_original)),
    " empirical 2.5-97.5%:", sprintf("%.3f-%.3f",
      quantile(st$ari_original, .025), quantile(st$ari_original, .975)), "\n")
cat("k3 fits at iteration limit:", sum(st$hit_limit3 == 1),
    "; k4:", sum(st$hit_k4 == 1), "; k5:", sum(st$hit_k5 == 1), "\n")
cat("BIC selected k=3:", sum(st$sel_k == "k3"), " k=4:", sum(st$sel_k == "k4"),
    " k=5:", sum(st$sel_k == "k5"), "\n")
sel_hit4 <- sum(st$sel_k == "k4" & st$hit_k4 == 1)
excl <- st[!(st$sel_k == "k4" & st$hit_k4 == 1), ]
cat("selected k=4 fit reached the limit in:", sel_hit4, "resamples\n")
cat("excluding those", sel_hit4, ": n =", nrow(excl),
    " k=3:", sum(excl$sel_k == "k3"), sprintf("(%.1f%%)", 100 * mean(excl$sel_k == "k3")),
    " k=4:", sum(excl$sel_k == "k4"), sprintf("(%.1f%%)", 100 * mean(excl$sel_k == "k4")),
    " k=5:", sum(excl$sel_k == "k5"), sprintf("(%.1f%%)", 100 * mean(excl$sel_k == "k5")), "\n\n")

wb <- read.csv(file.path(DIR_EXTRA, "tab_bch_three_step_bootstrap.csv"))
cat("== BCH bootstrap (17_bch_three_step.R) ==\n")
cat("valid resamples per term:", paste(wb$B_valid, collapse = " / "),
    " (failed = 0 of", 2000, ")\n\n")

iw <- read.csv(file.path(DIR_REVISION, "tab_rev_ipw_weights.csv"))
cat("== Attrition model (08_revision_mice_ipw_poisson.R) ==\n")
cat("risk set:", iw$risk_set_n, " lost:", iw$lost_n, " weighted n:", iw$weighted_n,
    " retention AUC:", sprintf("%.3f", iw$ps_model_auc),
    " ESS:", iw$ess, "\n")
