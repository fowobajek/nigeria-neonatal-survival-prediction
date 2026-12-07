# Neonatal survival prediction in Nigeria

This repository implements the comparison of shared and task-specific neural discrete-time hazards for predicting death in the first 28 days of life. Six Nigerian Demographic and Health Survey rounds contribute birth histories. The program trains on surveys through 2018 and evaluates the resulting five-seed ensembles in the 2023–24 survey, labelled 2024 in the exports. It includes the separately executed recalibration and maternal-height sensitivity analyses, the 2024 pregnancy-outcome classification and source crosswalks, and the adult sibling-history mortality analyses. The latter two populations have their own denominators.

## Data and software

Obtain authorization for the Nigerian DHS survey recodes through [The DHS Program](https://dhsprogram.com/data/available-datasets.cfm). Extract the SPSS recodes under a local directory such as `data/`. The reader matches the 16 basenames in `input_files.csv` recursively and reads their listed variables. It uses the BR and IR recodes for 1990, 2003, 2008, 2013, 2018 and 2024 plus the GR, NR, KR and SR recodes for 2024. Keep a single copy of each listed basename in the input directory. Neither the repository nor the submission includes restricted survey files, predictions for individual participants or fitted models.

The archived runs used R 4.6.1 on macOS. The `environment/` directory contains the original package versions for each run. Install the dependencies in R:

```r
install.packages(c("data.table", "haven", "tidyselect", "ggplot2", "survey",
                   "jsonlite", "knitr", "gbm", "glmnet", "Rcpp", "RcppArmadillo"))
```

The optional RcppArmadillo implementation uses an R-compatible C++ toolchain. For the R implementation set `ML_COMPILED_HAZARD=no`. Keep the same implementation when restarting an analysis. For platforms without forked processes use `ML_CORES=1`.

## Running the analyses

From the repository directory, set `DHS_DATA_DIR` to the directory containing the extracted licensed recodes. The preparation command constructs the birth cohort and prints round-specific counts and the survey frame. It exits before model training.

```sh
export DHS_DATA_DIR="/path/to/licensed/nigeria/recodes"
Rscript run.R prepare
```

The following command runs the full sequence. Omitting the stage arguments runs the same sequence. The full profile uses five random seeds, 1,000 fixed-prediction evaluation draws and 500 ensemble refits. The extension that also repeats the fitting of secondary models is computationally intensive.

```sh
ML_PROFILE=full ML_CORES=3 Rscript run.R primary reproductive_audit sibling_survival pregnancy_models survival_sensitivities
```

For a short software exercise use `ML_PROFILE=integration`. Its outputs serve as execution checks. To run selected stages, pass their names explicitly. The survival sensitivity stage needs the primary stage's saved snapshot in the same work directory and with the same profile, software and code. Each output directory is keyed by source, data and configuration fingerprints under `work/`. Set `NEONATAL_WORK_DIR` to choose a different local location. Restart a failed stage with the same command and settings to reuse compatible bootstrap checkpoints. Use one writer at a time for a given stage and working directory.

## Outputs and interpretation

Look under `work/<fingerprint>/output/full/neonatal/`. The primary contrast in `Table_primary_contrast.csv` is the shared-minus-separate difference in inverse-censoring-weighted Brier score at 28 days. Lower scores indicate better prediction. This paired evaluation interval holds the trained models and the administrative censoring distribution fixed. `Table_ensemble_refit_interval.csv` reports training-and-evaluation uncertainty, conditional on the chosen hyperparameters. Files containing `complete28` describe records with at least 28 days from birth to interview. `Table_survival_sensitivity_refits.csv` reports no-height and recalibration contrasts with training repeated. Files containing `pregnancy` or `sibling` refer to their respective secondary analyses.


## Reproducing the corrected manuscript results

For 2008 the runner constructs strata from state and residence and checks the birth-to-survey-frame mapping. The complete 2008 frame has 886 primary sampling units in 74 strata. The manuscript rerun used the full profile and the primary, survival_sensitivities and sibling_survival stages. The pregnancy analysis and descriptive reproductive crosswalks are retained from the original release.

From the repository root, use the same local DHS input directory for each stage. The following command runs the three stages that use the corrected 2008 frame.

```sh
ML_PROFILE=full ML_CORES=3 Rscript run.R primary survival_sensitivities sibling_survival
```

The [original analysis release](https://github.com/fowobajek/nigeria-neonatal-survival-prediction/tree/a23f48a5785d5a839d7dc3b16722b8dc8785400f) records the programme used for the earlier 12-stratum analysis and the retained pregnancy results.
