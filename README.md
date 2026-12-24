# Multimorbidity patterns, disease count and depressive symptoms reaching a CESD-10 threshold over 3 years among hypertensive adults in China

Analysis code accompanying the manuscript of the same title.

This study applies latent class analysis (LCA) to 12 baseline chronic conditions in
middle-aged and older Chinese adults with hypertension, and compares the resulting
multimorbidity patterns with a simple disease count for describing depressive symptoms
**reaching a CESD-10 threshold of 10 or more three years later** (the 2018 wave 4 visit).
Exposure is measured at wave 3 of the China Health and Retirement Longitudinal Study
(CHARLS, 2015); participants already meeting the CESD-10 threshold in 2015 were excluded.
The outcome is not clinical depression and is described as reaching a symptom threshold
at follow-up.

Everything needed to reproduce the reported estimates, tables and figures is in this
repository, except the CHARLS data themselves (see *Data* below).

---

## Contents

```
.
├── R/
│   ├── config.R                        path configuration, sourced by scripts 05-12
│   ├── 05_prospective_wave3.R          LCA, class assignment, Table 1, sample flow
│   ├── 06_extensions.R                 discrimination, decision curve, bootstrap, MICE, IPW
│   ├── 07_revision_analysis.R          modified Poisson models, 3- and 4-class
│   ├── 08_revision_mice_ipw_poisson.R  MICE and IPW Poisson models
│   ├── 09_sensitivity_ci.R             Table 3, model-based Wald intervals
│   ├── 10_revision_sensitivity.R       CESD-12 threshold, education, smoking and drinking
│   ├── 10b_revision_boot_interact.R    500-replicate bootstrap, class x sex interaction
│   ├── 10c_revision_interaction.R      interaction tables recomputed from saved data
│   ├── 11_class_posterior_weights.R    posterior probabilities, weight quantiles
│   ├── 12_ipw_full.R                   verification of Tables 2 and 3 and Supplementary S7
│   ├── 13_calibration.R                calibration of predictions (calibration table)
│   ├── 14_lca_starts_posterior.R       LCA random-start diagnostics and posterior summaries
│   ├── 15_dca_bootstrap.R              decision curves with bootstrap CIs
│   ├── 16_classification_uncertainty.R posterior-probability weighting and pseudo-class draws
│   ├── 17_bch_three_step.R             BCH three-step correction (sensitivity analysis)
│   ├── 18_nested_cv.R                  nested 10-fold CV with the LCA refitted in each fold
│   ├── 18b_nested_cv_report.R          metrics, calibration, DCA and figures from 18
│   ├── 19_stability_bootstrap.R        bootstrap stability of the three-class solution
│   └── 20_diagnostics.R                boundary values, local independence, merged indicator
├── outputs/
│   ├── prospective/                    aggregate results from the main pipeline
│   ├── revision/                       aggregate results from the association analyses
│   └── review/                         aggregate results for the predictive-comparison round:
│       ├── strict/                     nested CV, calibration, DCA, stability, diagnostics
│       ├── extra/                      BCH, posterior weighting, start diagnostics
│       └── calibration/                in-sample calibration
├── figures/
│   └── make_fig1.py                    Figure 1 (item-response probabilities; Python/matplotlib)
├── data/README.md                      how to obtain CHARLS, and what is excluded
├── run_all.R                           runs scripts 05-12 in order
└── LICENSE
```

Participant-level files are written by `05_prospective_wave3.R` and `18_nested_cv.R` but are
**not** committed; `data/README.md` explains why and how to regenerate them.

---

## Requirements

R 4.6.1 was used for the reported results. Package versions in that run:

| package    | version | used for |
|------------|---------|----------|
| poLCA      | 1.6.0.2 | latent class models |
| sandwich   | 3.1.3   | HC3 heteroscedasticity-consistent variances |
| lmtest     | 0.9.40  | coefficient tests with robust variances |
| haven      | 2.5.5   | reading the CHARLS `.dta` file |
| dplyr      | 1.2.1   | data manipulation |
| pROC       | 1.19.1  | AUC and DeLong tests |
| mice       | 3.19.0  | multiple imputation of BMI and ADL |
| ggplot2    | 4.0.3   | figures |
| survival   | 3.8.6   | risk sets and censoring bookkeeping |
| nleqslv    | 3.1.5   | solving the BCH weighted estimating equations |
| splines    | base    | restricted cubic spline of the disease count |
| glmnet     | 4.1-8   | ridge model using the 12 binary indicators |

Figure 1 is drawn by `figures/make_fig1.py`, which needs Python 3 with
`pandas`, `numpy` and `matplotlib`. It reads
`outputs/prospective/tab_lca_item_probabilities.csv` and writes
`outputs/prospective/fig_lca_item_probabilities.png`.

Install any missing package with `install.packages("<name>")`. No package is loaded
from a non-CRAN source.

---

## Running the pipeline

```bash
cd /path/to/repository
Rscript run_all.R
```

`run_all.R` runs scripts `05` to `12` in order. Scripts `13` to `20` are the analyses
added during revision and are run individually in numeric order:

```bash
Rscript R/13_calibration.R
Rscript R/14_lca_starts_posterior.R
Rscript R/15_dca_bootstrap.R
Rscript R/16_classification_uncertainty.R
Rscript R/17_bch_three_step.R
Rscript R/18_nested_cv.R
Rscript R/18b_nested_cv_report.R
Rscript R/19_stability_bootstrap.R
Rscript R/20_diagnostics.R
```

All scripts `05`-`20` start from the repository root and resolve paths through
`R/config.R`. Set `CHARLS_DATA_DIR` if the CHARLS `.dta` file is not in
`<repo>/data/`. Scripts `05` and `18` write the participant-level working files
(`analysis_data_with_class.csv`, `baseline_risk_set_with_class.csv` and the
out-of-fold predictions) into `outputs/prospective/` and `outputs/review/strict/`;
these files are not committed. Scripts `13`-`20` then write their aggregated
outputs to `outputs/review/strict/`, `outputs/review/extra/` and
`outputs/review/calibration/`. `18` and `18b` must be run consecutively (`18b`
reads the out-of-fold predictions written by `18`). `19` uses `STAB_B` (the
reported run used 300) and `STAB_WORKERS` environment variables and can take
30-60 minutes. After `05`, Figure 1 can be redrawn with
`python figures/make_fig1.py`.

On Windows, R may print `Setting LC_COLLATE=C.UTF-8 failed` at startup. This is
harmless and does not affect any result.

---

## What each script produces

| Script | Key outputs | Manuscript item |
|---|---|---|
| `05_prospective_wave3.R` | `tab0_lca_fit_indices.csv`, `tab_lca_item_probabilities.csv`, `tab_class_names.csv`, `tab_model_sample_sizes.csv`, `tab1_baseline_by_class.csv` | Table 1; Supplementary S2, S3, S4, S8; Figure 1 (with `figures/make_fig1.py`) |
| `06_extensions.R` | `tab_ext_auc.csv`, `tab_ext_dca_net_benefit.csv`, `tab_ext_bootstrap_summary.csv`, `tab_ext_mice.csv`, `tab_ext_ipw.csv` | early AUC/DCA/cox analyses kept for provenance; the bootstrap summary supplies the reference rows of Supplementary S1; superseded for prediction by S7 and Supplementary Figure 1 |
| `07_revision_analysis.R` | `tab_rev_poisson_RR_3class.csv`, `tab_rev_logistic_3class.csv`, `tab_rev_poisson_RR_4class.csv`, `tab_rev_class4_item_probabilities.csv`, `tab_rev_class4_names.csv` | Table 2; Supplementary S5 and S6 |
| `08_revision_mice_ipw_poisson.R` | `tab_rev_mice_poisson_RR.csv`, `tab_rev_ipw_poisson_RR.csv`, `tab_rev_ipw_weights.csv` | Supplementary S9 and S10 |
| `09_sensitivity_ci.R` | `tab_rev_sensitivity_ci.csv` | Table 3 |
| `10_revision_sensitivity.R` | `tab_rev_c06_cesd12.csv`, `tab_rev_c07_education3.csv`, `tab_rev_c08_smoke_drink3.csv` | Supplementary S11-S13 |
| `10b_revision_boot_interact.R` | `tab_rev_c11_bootstrap500.csv`, `tab_rev_c14_c17_interaction.csv`, `tab_rev_c14_c17_joint.csv` | reference row of Supplementary S1; Supplementary S14 |
| `10c_revision_interaction.R` | interaction tables only | Supplementary S14 |
| `11_class_posterior_weights.R` | `tab_rev_class_posterior.csv`, `tab_rev_ipw_weight_dist.csv` | class posterior summaries reported in the Results; weight distribution supporting S10 |
| `12_ipw_full.R` | `tab_rev_main_poisson_verify.csv`, `tab_rev_table3_verify.csv`, `tab_rev_ipw_full.csv` | verification of Tables 2 and 3 and Supplementary S10 |

Scripts `10` and `10b` overlap: `10` fits the three sensitivity models and a
100-replicate bootstrap, and `10b` refits the bootstrap at 500 replicates and adds the
joint interaction test. The 500-replicate versions are the ones reported. `10c` is a
lightweight recomputation of the interaction tables from the saved analytic file; it is
kept because it is fast and was used to check the printed values.

### Revision analyses (scripts 13-20)

| Script | Outputs (in `outputs/review/`) | Purpose |
|---|---|---|
| `13_calibration.R` | `calibration/tab_calibration_summary.csv`, `tab_calibration_deciles.csv` | in-sample calibration of the four main models |
| `14_lca_starts_posterior.R` | `extra/tab_lca_starts_hits.csv`, `tab_lca4_posterior.csv` | random-start diagnostics for k=2-5; 4-class posteriors |
| `15_dca_bootstrap.R` | `extra/tab_ext_dca_net_benefit_ci.csv`, `tab_ext_dca_contrasts_ci.csv` | bootstrap CIs for net benefit (resampling predictions) |
| `16_classification_uncertainty.R` | `extra/tab_rev_class_uncertainty.csv`, `tab_rev_posterior_weight_summary.csv` | posterior-probability weighting (one row per participant, HC3) and 200 pseudo-class draws |
| `17_bch_three_step.R` | `extra/tab_bch_three_step.csv`, `tab_bch_three_step_bootstrap.csv`, `tab_bch_classification_matrix_D*.csv` | BCH three-step correction; D matrix; diagnostics |
| `18_nested_cv.R` | `strict/tab_nested_cv_foldinfo.csv`, `tab_nested_cv_oof_predictions.csv` (not committed) | nested 10-fold CV: LCA refitted on the 1,813 or 1,814 complete-case training participants in each fold; 20 starts, 5,000 iterations; k=3 and k=4; spline, ridge, and baseline-CESD-10 models |
| `18b_nested_cv_report.R` | `strict/tab_nested_cv_metrics.csv`, `tab_nested_cv_diffs.csv`, `tab_nested_calibration_diffs.csv`, `tab_nested_calibration_deciles.csv`, `tab_nested_dca_selected.csv`, `tab_nested_dca_contrasts.csv`, `fig_nested_dca.*`, `fig_nested_calibration.*` | AUC/Brier, paired DeLong and bootstrap comparisons, calibration, DCA and supplementary figures |
| `19_stability_bootstrap.R` | `strict/tab_stability_replicates.csv` | 300 bootstrap resamples of the 2,399 analytic participants; k=3 with 20 starts, k=2/4/5 with 5 starts, 5,000-iteration limit; iteration-limit hits, starts at maximum, boundary probabilities, aligned ARI, BIC selection |
| `20_diagnostics.R` | `strict/tab_diag_*.csv` | exact boundary probabilities, local-independence checks for all 66 pairs, 11-indicator LCA merging lung disease and asthma, included/excluded/lost-to-follow-up characteristics |

The run logs for the reported nested CV, the report script, stability and diagnostics
are kept alongside the outputs in `outputs/review/strict/`. Scripts `13`-`20` resolve
paths through `R/config.R` like scripts `05`-`12`: `OUT` is `outputs/prospective/`,
`STR` is `outputs/review/strict/`, `EXT` is `outputs/review/extra/` and `CAL` is
`outputs/review/calibration/`.

---

## Values a reviewer can check against the manuscript

| Quantity | Value | File |
|---|---|---|
| Analytic sample / cases at follow-up | 2,399 / 644 | `tab_model_sample_sizes.csv` |
| Regression complete cases / events | 2,015 / 553 | `tab_model_sample_sizes.csv` |
| Log-likelihood, 3-class model | -10,191.25 | `tab0_lca_fit_indices.csv` |
| BIC, 3-class / 4-class | 20,678.24 / 20,679.98 | `tab0_lca_fit_indices.csv` |
| Entropy, 3-class | 0.556 | `tab0_lca_fit_indices.csv` |
| Average posterior probability | 0.804 | `tab0_lca_fit_indices.csv` |
| Class sizes | 1,470 / 674 / 255 | `tab_rev_class_posterior.csv` |
| Posterior probability by class | 0.809 / 0.786 / 0.825 | `tab_rev_class_posterior.csv` |
| Propensity score AUC | 0.654 | `tab_rev_ipw_weights.csv` |
| Stabilised weights after truncation | 0.883-1.381, mean 0.998 | `tab_rev_ipw_weights.csv` |
| Effective sample size | 1,997 of 2,015 | `tab_rev_ipw_weights.csv` |
| Nested CV AUC: covariates only / count / class / count + class | 0.601 / 0.634 / 0.610 / 0.632 | `review/strict/tab_nested_cv_metrics.csv` |
| Nested CV AUC difference, count minus class | 0.024 (0.012 to 0.037), P<0.001 | `review/strict/tab_nested_cv_diffs.csv` |
| Nested CV AUC difference, count + class minus count | -0.003 (-0.010 to 0.004), P=0.40 | `review/strict/tab_nested_cv_diffs.csv` |
| Nested CV AUC, baseline CESD-10 / + count / + class / + both | 0.666 / 0.680 / 0.666 / 0.678 | `review/strict/tab_nested_cv_metrics.csv` |
| Calibration slope, count / class / count + class | 0.864 / 0.778 / 0.841 | `review/strict/tab_nested_cv_metrics.csv` |
| Net benefit at 0.20, count / class / count + class | 0.103 / 0.099 / 0.101 | `review/strict/tab_nested_dca_selected.csv` |
| Stability: k=3 iteration-limit hits | 4 of 300 (1.3%) | `review/strict/tab_stability_replicates.csv` |
| Stability: all 20 starts at best likelihood | 190 of 300 (63.3%) | `review/strict/tab_stability_replicates.csv` |
| Stability: mean adjusted Rand index (original sample) | 0.734 (0.517-0.930) | `review/strict/tab_stability_replicates.csv` |
| BCH RRs (vs Class 1) | 1.40 (1.06-1.85) and 1.58 (1.20-2.08) | `review/extra/tab_bch_three_step.csv` |
| Posterior-weighted RRs | 1.24 (1.05-1.46) and 1.43 (1.16-1.77) | `review/extra/tab_rev_posterior_weight_summary.csv` |

---

## Statistical notes

- **Effect measures.** Main associations are risk ratios from modified Poisson
  regression with a log link and HC3 robust variance. Logistic odds ratios are reported
  alongside but are not the primary measure. No proportional hazards assumption is
  involved anywhere in the pipeline; the survival package is used only to build risk
  sets.
- **Variance and P values.** Confidence intervals and P values for the association
  models come from the same HC3 covariance matrix. `09_sensitivity_ci.R` writes the
  intervals used in Table 3.
- **Latent class analysis.** Models with two to five classes are fitted with 20 random
  starts and a fixed seed (`20261124`) so that class assignment is reproducible.
  Classification uncertainty is reported as the mean posterior probability of the
  assigned class, overall and by class.
- **Nested cross-validation.** The prediction comparison refits the LCA within every
  training fold of a 10-fold split of the 2,015 complete cases (1,813 or 1,814
  participants per training fold), using only complete-case training participants and
  the same indicators as the primary analysis. Test-fold posterior probabilities are
  computed from the training-fold item-response and prior probabilities and converted
  to modal classes. The number of classes (3 primary, 4 parallel) and the covariates
  are fixed in advance; they are not reselected within folds. DeLong and bootstrap
  intervals from `18b` are conditional on the fitted folds and models. The script
  first subsets the indicator file to the complete cases and asserts that the
  training-fold rows passed to poLCA match the outcome-model training rows; the
  outputs in `outputs/review/strict/` and the run logs alongside them come from this
  corrected version.
- **Bootstrap.** `19_stability_bootstrap.R` resamples the 2,399 analytic participants
  300 times, refits the three-class model with 20 random starts (k=2, 4, 5 with five
  starts) and a 5,000-iteration limit, and reports iteration-limit hits, the number of
  starts attaining the best likelihood, boundary probabilities, the correlation of
  item-response probabilities with the original solution after alignment, adjusted
  Rand indices, and the BIC-selected number of classes. An earlier 500-replicate run on
  the 2,015 complete-covariate participants with one start and a 500-iteration limit is
  retained in `outputs/prospective/tab_ext_bootstrap_summary.csv` and is reported only
  as a reference, not used for inference.
- **Calibration and decision curves.** Calibration of out-of-fold predictions is
  summarized by calibration-in-the-large and the calibration slope; decile plots use
  exact binomial intervals. Net benefit is computed at thresholds 0.10-0.40 (table) and
  0.05-0.60 (figure); CIs and paired differences come from 2,000 bootstrap resamples of
  the out-of-fold predictions.
- **Misclassification sensitivity analyses.** Posterior-probability weighting gives each
  participant a single weight equal to the posterior probability of the assigned class
  (one row per participant, HC3 robust variance). Pseudo-class-draw imputation draws
  class membership from the posteriors in 200 imputations and pools by Rubin's rules.
  The BCH three-step analysis uses D[x,c] = P(W=c | X=x), weights A=(D^-1)^T applied to
  a three-row-per-participant expansion, a weighted modified Poisson score solved by
  Newton iteration (nleqslv) with participant-clustered sandwich variance and 2,000
  bootstrap resamples; because some weights are negative and the classification matrix
  depends on model assumptions, it is reported as a sensitivity analysis only.
- **Missing data.** BMI (378 values), ADL (3 values) and drinking status (3 values) are
  handled by multiple imputation with predictive mean matching (20 imputations, Rubin's
  rules) as a sensitivity analysis; the main models use complete cases. The three
  missing items are mutually exclusive across the 384 excluded participants.
- **Loss to follow-up.** Stabilised inverse probability weights are estimated from a
  retention model on baseline covariates, the disease count, baseline CESD-10 and the
  LCA class, then truncated at the 1st and 99th percentiles.
- **Sampling design.** CHARLS uses a multistage probability design, but the present
  analysis does not apply sampling weights, stratification or cluster variables; the
  estimates describe the analytic sample and are not presented as national population
  estimates.

---

## Data

CHARLS data are not redistributed here. See `data/README.md` for the download route,
the file the pipeline expects, and the note on which derived files are excluded from
version control.

---

## License

Code is released under the MIT License; see `LICENSE`. The license covers the code
only, not the CHARLS data.

## Contact

Correspondence about the code should be addressed to the corresponding author listed
in the manuscript.
