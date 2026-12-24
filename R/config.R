# --- paths ------------------------------------------------------------------
# Central path configuration for the CHARLS multimorbidity / LCA / depression
# analysis. Sourced at the top of every analysis script.
#
# The repository can live anywhere. By default the raw CHARLS data are expected
# in <repo>/data/. Point CHARLS_DATA_DIR at another folder if you keep the
# download elsewhere, e.g.
#
#   Sys.setenv(CHARLS_DATA_DIR = "D:/charls")
#   source("run_all.R")
#
# Scripts must be started from the repository root (the folder containing this
# R/ directory), or CHARLS_REPO_ROOT must be set to that folder.
# ---------------------------------------------------------------------------

repo_root <- function() {
  r <- Sys.getenv("CHARLS_REPO_ROOT", unset = "")
  if (nzchar(r)) return(normalizePath(r, mustWork = FALSE))
  if (file.exists("R/config.R")) return(normalizePath(getwd(), mustWork = FALSE))
  stop("Start R from the repository root, or set CHARLS_REPO_ROOT to it.")
}

ROOT <- repo_root()

# ---- input -----------------------------------------------------------------
DATA_DIR        <- Sys.getenv("CHARLS_DATA_DIR", unset = file.path(ROOT, "data"))
CHARLS_DTA      <- file.path(DATA_DIR, "H_CHARLS_D_Data.dta")   # Harmonized Version D, 2011-2018
CHARLS_2020_DIR <- file.path(DATA_DIR, "CHARLS2020r")           # only used by the archived scripts

# ---- output ----------------------------------------------------------------
# prospective : exposure at wave 3 (2015), outcome at wave 4 (2018)
# revision    : models re-fitted for the revision (modified Poisson, 4-class,
#               IPW, bootstrap, interaction, posterior probabilities)
# exploratory : early cross-sectional runs kept for provenance; not used by the
#               manuscript
DIR_PROSPECTIVE <- file.path(ROOT, "outputs", "prospective")
DIR_REVISION    <- file.path(ROOT, "outputs", "revision")
DIR_OUTPUT      <- file.path(ROOT, "outputs", "exploratory")

# review : predictive-comparison analyses (scripts 13-20): calibration,
#           cross-validation with training-fold LCA refitting, stability, diagnostics, BCH and
#           classification-uncertainty outputs
DIR_REVIEW      <- file.path(ROOT, "outputs", "review")
DIR_STRICT      <- file.path(DIR_REVIEW, "strict")
DIR_EXTRA       <- file.path(DIR_REVIEW, "extra")
DIR_CALIBRATION <- file.path(DIR_REVIEW, "calibration")

for (d in c(DIR_PROSPECTIVE, DIR_REVISION, DIR_OUTPUT,
            DIR_STRICT, DIR_EXTRA, DIR_CALIBRATION)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

.paths_loaded <- TRUE
