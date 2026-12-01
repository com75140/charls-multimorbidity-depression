# Data are not included in this repository

This analysis uses the **China Health and Retirement Longitudinal Study
(CHARLS)**, Harmonized Version D (waves 1-4, 2011-2018), together with the
wave 4 (2018) release files. CHARLS data are distributed under a data use
agreement that does not permit redistribution, in raw or derived individual-level
form. For that reason no `.dta` file and no participant-level `.csv` file is
committed here.

## Obtaining the data

1. Register at the CHARLS website: <http://charls.pku.edu.cn/en>
2. Download the Harmonized CHARLS (Version D) and the 2018 wave 4 release.
3. Place the harmonized file at:

   ```
   data/H_CHARLS_D_Data.dta
   ```

   or set `CHARLS_DATA_DIR` to the folder that contains it:

   ```r
   Sys.setenv(CHARLS_DATA_DIR = "D:/charls")
   ```

## What the pipeline regenerates

`R/05_prospective_wave3.R` rebuilds the two participant-level working files from
the raw data:

- `outputs/prospective/analysis_data_with_class.csv` — 2,399 participants with
  complete exposure and outcome (644 incident cases), plus the modal LCA class.
- `outputs/prospective/baseline_risk_set_with_class.csv` — 2,942 participants
  including the 543 lost to follow-up, used for the inverse probability weights.

Both stay outside version control (see `.gitignore`). All other files in
`outputs/` are aggregate tables and figures and are committed, so the reported
estimates can be inspected without access to the data.

## Checksum of the input file used

Record the size and MD5 of your local `H_CHARLS_D_Data.dta` here after the first
successful run, so that later reproductions can confirm they used the same
release:

```
size:
md5:
```
