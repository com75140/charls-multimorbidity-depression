# Multimorbidity patterns, disease count and incident depressive symptoms among hypertensive adults in China

Analysis code accompanying the manuscript of the same title.

This study applies latent class analysis (LCA) to 12 baseline chronic conditions in
middle-aged and older Chinese adults with hypertension, and estimates the association
between the resulting multimorbidity patterns and **incident** depressive symptoms four
years later. Exposure is measured at wave 3 of the China Health and Retirement
Longitudinal Study (CHARLS, 2015); the outcome is a CESD-10 score of 10 or more at wave 4
(2018), after excluding participants who already met that threshold in 2015.

Everything needed to reproduce the reported estimates, tables and figures is in this
repository, except the CHARLS data themselves (see *Data* below).

---

## Contents

```
.
├── R/
│   ├── config.R                        path configuration, sourced by every script
│   ├── 05_prospective_wave3.R          LCA, class assignment, Table 1, sample flow
│   ├── 06_extensions.R                 discrimination, decision curve, bootstrap, MICE, IPW
│   ├── 07_revision_analysis.R          modified Poisson models, 3- and 4-class
│   ├── 08_revision_mice_ipw_poisson.R  MICE and IPW Poisson models
│   ├── 09_sensitivity_ci.R             Table 3, model-based Wald intervals
│   ├── 10_revision_sensitivity.R       CESD-12 threshold, education, smoking and drinking
│   ├── 10b_revision_boot_interact.R    500-replicate bootstrap, class x sex interaction
│   ├── 10c_revision_interaction.R      interaction tables recomputed from saved data
│   ├── 11_class_posterior_weights.R    posterior probabilities, weight quantiles
│   └── 12_ipw_full.R                   verification of Tables 2 and 3 and Supplementary S7
├── outputs/
│   ├── prospective/                    aggregate results from the main pipeline
│   └── revision/                       aggregate results from the revision analyses
├── data/README.md                      how to obtain CHARLS, and what is excluded
├── run_all.R                           runs the ten scripts in order
└── LICENSE
```

Participant-level files are written by `05_prospective_wave3.R` but are **not**
committed; `data/README.md` explains why and how to regenerate them.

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

Install any missing package with `install.packages("<name>")`. No package is loaded
from a non-CRAN source.

---

## Running the pipeline

```bash
cd /path/to/repository
Rscript run_all.R
```

Or run the scripts one at a time, in the order listed in `run_all.R`. Two rules matter:

1. **Start R from the repository root**, so that `source("R/config.R")` resolves.
   Alternatively set `CHARLS_REPO_ROOT` to the repository root.
2. **The raw data must be visible.** Put `H_CHARLS_D_Data.dta` in `data/`, or set
   `CHARLS_DATA_DIR` to the folder that holds it.

Expected runtime is 12-20 minutes on a four-core laptop. The 500-replicate bootstrap
in `10b` and the repeated LCA fits in `05` account for most of it.

On Windows, R may print `Setting LC_COLLATE=C.UTF-8 failed` at startup. This is
harmless and does not affect any result.

---

## What each script produces

| Script | Key outputs | Manuscript item |
|---|---|---|
| `05_prospective_wave3.R` | `tab0_lca_fit_indices.csv`, `tab_lca_item_probabilities.csv`, `tab_class_names.csv`, `tab_model_sample_sizes.csv`, `tab1_baseline_by_class.csv` | Supplementary S1, Table 1, sample flow |
| `06_extensions.R` | `tab_ext_auc.csv`, `tab_ext_dca_net_benefit.csv`, `tab_ext_bootstrap_summary.csv`, `tab_ext_mice.csv`, `tab_ext_ipw.csv` | Supplementary S5-S8, Figure 2 |
| `07_revision_analysis.R` | `tab_rev_poisson_RR_3class.csv`, `tab_rev_logistic_3class.csv`, `tab_rev_poisson_RR_4class.csv`, `tab_rev_class4_item_probabilities.csv`, `tab_rev_auc_comparison.csv` | Table 2, Supplementary S9 and S14 |
| `08_revision_mice_ipw_poisson.R` | `tab_rev_mice_poisson_RR.csv`, `tab_rev_ipw_poisson_RR.csv`, `tab_rev_ipw_weights.csv` | Supplementary S6 and S7 |
| `09_sensitivity_ci.R` | `tab_rev_sensitivity_ci.csv` | Table 3 |
| `10_revision_sensitivity.R` | `tab_rev_c06_cesd12.csv`, `tab_rev_c07_education3.csv`, `tab_rev_c08_smoke_drink3.csv` | Supplementary S10-S12 |
| `10b_revision_boot_interact.R` | `tab_rev_c11_bootstrap500.csv`, `tab_rev_c14_c17_interaction.csv`, `tab_rev_c14_c17_joint.csv` | Supplementary S8 and S13 |
| `10c_revision_interaction.R` | interaction tables only | Supplementary S13 |
| `11_class_posterior_weights.R` | `tab_rev_class_posterior.csv`, `tab_rev_ipw_weight_dist.csv` | Supplementary S1 note, weight distribution |
| `12_ipw_full.R` | `tab_rev_main_poisson_verify.csv`, `tab_rev_table3_verify.csv`, `tab_rev_ipw_full.csv` | verification of Tables 2, 3 and S7 |

Scripts `10` and `10b` overlap: `10` fits the three sensitivity models and a
100-replicate bootstrap, and `10b` refits the bootstrap at 500 replicates and adds the
joint interaction test. The 500-replicate versions are the ones reported. `10c` is a
lightweight recomputation of the interaction tables from the saved analytic file; it is
kept because it is fast and was used to check the printed values.

---

## Values a reviewer can check against the manuscript

| Quantity | Value | File |
|---|---|---|
| Analytic sample / incident cases | 2,399 / 644 | `tab_model_sample_sizes.csv` |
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
| DeLong test, count vs 3-class model | P = 0.014 | `tab_rev_auc_comparison.csv` |
| DeLong test, count vs 4-class model | P = 0.103 | `tab_rev_auc_comparison.csv` |

---

## Statistical notes

- **Effect measures.** Main associations are risk ratios from modified Poisson
  regression with a log link and HC3 robust variance. Logistic odds ratios are reported
  alongside but are not the primary measure. No proportional hazards assumption is
  involved anywhere in the pipeline; the survival package is used only to build risk
  sets.
- **Variance and P values.** Confidence intervals and P values come from the same HC3
  covariance matrix. `09_sensitivity_ci.R` writes the intervals used in Table 3.
- **Latent class analysis.** Models with two to five classes are fitted with 20 random
  starts and a fixed seed (`20261124`) so that class assignment is reproducible.
  Classification uncertainty is reported as the mean posterior probability of the
  assigned class, overall and by class.
- **Bootstrap.** The stability analysis resamples participants, refits the LCA within
  each replicate, and reselects the number of classes by BIC. It reports the
  distribution of the selected class count, the correlation of item-response
  probabilities, and adjusted Rand indices. The reported run uses 500 replicates on the
  2,015 complete cases; the earlier 100-replicate run on all 2,399 participants is
  retained in `tab_ext_bootstrap_summary.csv` and is not directly comparable.
- **Missing data.** BMI (378 values) and ADL (3 values) are handled by multiple
  imputation with predictive mean matching (20 imputations, Rubin's rules) as a
  sensitivity analysis; the main models use complete cases.
- **Loss to follow-up.** Stabilised inverse probability weights are estimated from a
  retention model on baseline covariates, the disease count, baseline CESD-10 and the
  LCA class, then truncated at the 1st and 99th percentiles.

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

Correspondence about the code: *[corresponding author e-mail]*.
