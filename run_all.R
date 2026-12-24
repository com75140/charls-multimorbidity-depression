# ---------------------------------------------------------------------------
# Run the full analysis pipeline in order.
#
#   cd <repository root>
#   Rscript run_all.R
#
# Each script is run in a fresh R session so that objects cannot leak between
# steps. Paths come from R/config.R; the raw CHARLS file must be available at
# $CHARLS_DATA_DIR/H_CHARLS_D_Data.dta.
#
# Approximate wall-clock time on a laptop (4 cores): 12-20 minutes, dominated
# by the 500-replicate bootstrap in 10b and the LCA refits in 05.
#
# Scripts R/13_calibration.R through R/20_diagnostics.R are the stand-alone
# revision analyses (calibration, LCA starts, DCA bootstrap, classification
# uncertainty, BCH, nested cross-validation, stability, diagnostics). They are
# NOT run by this driver: each one sets its own local output paths at the top
# of the file (OUT/STR/EXT/CAL) and is run individually, e.g.
#   Rscript R/18_nested_cv.R && Rscript R/18b_nested_cv_report.R
# See README.md, section "Revision analyses (scripts 13-20)".
# ---------------------------------------------------------------------------

scripts <- c(
  "R/05_prospective_wave3.R",        # LCA + baseline table + sample flow
  "R/06_extensions.R",               # AUC / DCA / bootstrap 100 / MICE / IPW
  "R/07_revision_analysis.R",        # modified Poisson RR (3- and 4-class)
  "R/08_revision_mice_ipw_poisson.R",# MICE and IPW Poisson models
  "R/09_sensitivity_ci.R",           # Table 3 with model-based Wald CIs
  "R/10_revision_sensitivity.R",     # CESD-12, education, smoking/drinking
  "R/10b_revision_boot_interact.R",  # 500-replicate bootstrap, interaction
  "R/10c_revision_interaction.R",    # interaction tables from saved data
  "R/11_class_posterior_weights.R",  # posterior probabilities, weight quantiles
  "R/12_ipw_full.R"                  # verification of Table 2 / Table 3 / S7
)

rscript <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") rscript <- paste0(rscript, ".exe")

t0 <- Sys.time()
for (s in scripts) {
  if (!file.exists(s)) stop("Missing script: ", s)
  cat("\n=============================================================\n")
  cat(" running ", s, "  (", format(Sys.time(), "%H:%M:%S"), ")\n", sep = "")
  cat("=============================================================\n")
  status <- system2(rscript, s)
  if (status != 0) stop("Script failed: ", s, " (exit status ", status, ")")
}
cat("\nAll scripts completed in ",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " minutes.\n",
    sep = "")
