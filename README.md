# Geographic Prediction of *Salmonella enterica* from Poultry Manure in the United States
Random Forest Model for Geographic Prediction of *Salmonella enterica* in Poultry Manure from the United States Trained Based on Gene Presence/Absence, with Lineage-Aware Validation

This repository contains the R code for predicting the state of origin (California, Arizona, Georgia, or Ohio) of poultry manure-associated *Salmonella enterica* isolates with a random forest trained on pan-genome gene presence/absence data, for benchmarking it against simpler models, and for testing whether the prediction generalizes beyond clonal population structure.

## 📂 Scripts
Run the scripts in this order. `Main_Workflow.R` runs on its own, but it also plots the `Random_Forest.R` test-set results when those are available, so run `Random_Forest.R` first if you want them.

| Script | Purpose |
|---|---|
| `Random_Forest.R` | Trains the random forest on a random 0.56:0.44 split (stratified by state) and writes the predictions and feature importance used by the benchmark and plotting scripts. |
| `Benchmark_Models.R` | Compares the random forest with a majority-class baseline, a label-permuted forest, LASSO, linear SVM, and k-nearest neighbors. |
| `Main_Workflow.R` | **Main script** for the lineage-aware analysis: random hold-out, cluster-blocked cross-validation, leave-one-SNP-cluster-out (LOSCO), leave-one-sequence-type-out (LOSTO), lineage-only baselines, feature-importance stability, the lineage-validation figure, and plots of the `Random_Forest.R` test-set results (confusion matrix, per-state prediction probabilities, top predictive genes). All settings are in the `cfg` list at the top. |

## 🧠 What each script does

### `Random_Forest.R`
1. **Loads the data**: `State.xlsx` (columns `Isolate` and `State`) and the pan-genome gene presence/absence matrix (`Gene Presence Absence Matrix.xlsx`).
2. **Keeps states with at least 10 isolates** (California 223, Arizona 118, Georgia 95, Ohio 23; n = 459). Colorado (n = 7) and Arkansas (n = 2) are too small to split and are dropped.
3. **Filters features** with `caret::nearZeroVar` (`freqCut = 95/5`, `uniqueCut = 10`), applied once to all isolates before splitting, which keeps 3,061 of 16,866 genes.
4. **Splits** the isolates at random, stratified by state, 0.56 for training and 0.44 for testing (255 training and 204 test isolates). The training proportion is set in the script (`slice_sample(prop = 0.56)`) and can be changed there.
5. **Trains** a random forest (`caret` with `ranger`, 750 trees) with five-fold cross-validation on the training set, optimizing accuracy over the default `caret` grid, with permutation importance.
6. **Evaluates** the model on the test set: accuracy, Cohen's κ, macro-averaged one-versus-rest AUC, confusion matrix, prediction probabilities, and feature importance.

### `Benchmark_Models.R`
Scores five comparators on the **same features and the same training and test isolates**, with the same five-fold cross-validation folds for tuning:
1. a **majority-class baseline** (training-set class proportions as the predicted probabilities, so every isolate is assigned to the most frequent training-set state, California);
2. a **null model**: the random forest trained on randomly permuted state labels (mean of 10 permutations);
3. **LASSO multinomial logistic regression** (`glmnet`);
4. a **linear SVM** (`kernlab`);
5. **k-nearest neighbors**.

The random forest row is **not refitted**: it is scored from the test-set probabilities in `predictions.csv` written by `Random_Forest.R`, so the benchmark table and the random forest results report the same model.

### `Main_Workflow.R`
1. **Loads the data**: the isolate table (`Isolates.xlsx`, sheets `Isolates` and `Sequence types`), the SNP clusters (`Clusters.xlsx`, sheet `Clusters`), and the pan-genome gene presence/absence matrix. Place the three files in `cfg$data_dir`.
2. **Filters features**: near-zero-variance genes are removed with the default `caret::nearZeroVar` criteria (`freqCut = 95/5`, `uniqueCut = 10`), implemented as a vectorised function and **recomputed on every training set**. For binary data this removes genes present in fewer than 5% or more than 95% of the training isolates. On the full data the script keeps **3,061 of 16,866** genes (reported in `run_log.txt`).
3. **Fits random forests** with `ranger` (probability forests, 750 trees). **No hyperparameters are tuned**: `mtry = floor(sqrt(p))`, minimum node size 10 (the `ranger` default for probability forests) and the Gini splitting rule are the software defaults. The main model is a plain (unweighted) forest. A balanced forest, in which every tree is grown on equal numbers of isolates from each state, is also fitted as a check.
4. **Validates under four designs**: stratified random hold-out (0.56:0.44; 255 training and 204 test isolates; 10 repeats), grouped 10-fold cross-validation holding out whole SNP clusters (5 repeats), leave-one-SNP-cluster-out (LOSCO), and leave-one-sequence-type-out (LOSTO), in which each ST-untypable isolate is its own group. Lineage-only baselines predict the state mix of an isolate's ST or SNP cluster in the training data.
5. **Reports results for all isolates and without the Georgia clone.** About 99% of Georgia isolates belong to one lineage (ST1974, SNP cluster 8, 99 isolates). Holding it out removes Georgia from the training data, so Georgia cannot be validated lineage-independently, and results are also reported with that clone excluded (`excl_clone`).
6. **Feature importance**: mean decrease in impurity within folds, compared between cluster-blocked folds and random splits (stability across folds, rank correlation, and top-20 overlap).
7. **Produces a figure** (SVG and PDF): confusion matrix, per-state recall by validation design, balanced accuracy of the random forest against the lineage-only baselines, and the top 20 genes in the blocked folds.
8. **Plots the test-set results of `Random_Forest.R`** (optional). If `predictions.csv` and `feature_importance.csv` are found in `cfg$data_dir` or `cfg$pred_dir` (default `State_Results/`), it draws the confusion matrix; for each state, a violin plot, a density plot, and a sample-wise plot of the predicted probabilities; and the top 20 predictive genes with their importance scores, plus a short text summary (accuracy, κ, confusion matrix, top 20 genes). Otherwise this step is skipped.

## 🗂️ Input files
| File | Used by | Content |
|---|---|---|
| `State.xlsx` | `Random_Forest.R`, `Benchmark_Models.R` | Two columns, `Isolate` and `State`, for the 468 isolates. |
| `Gene Presence Absence Matrix.xlsx` | all modelling scripts | Genes (rows) × isolates (columns), 0/1; 16,866 genes × 468 isolates. The first column is `Gene`. |
| `Isolates.xlsx` | `Main_Workflow.R` | Sheet `Isolates` (columns `Isolate` and `Geographic location`) and sheet `Sequence types` (columns `Isolate` and `Sequence type`). A title row above the header row is expected. |
| `Clusters.xlsx` | `Main_Workflow.R` | Sheet `Clusters` (columns `Isolate` and `Cluster`) assigning every isolate to one of the 33 SNP clusters. A title row above the header row is expected. |

## 📊 Outputs
- `Random_Forest.R` → `State_Results/`: `predictions.csv`, `feature_importance.csv`, `state_model.rds`, `performance_summary.txt`, `confusion_matrix.png`, `feature_importance.png`.
- `Benchmark_Models.R` → `Benchmark_Results/`: `benchmark_results.csv`, `permutation_runs.csv`, `tuned_parameters.rds`, `sessionInfo.txt`.
- `Main_Workflow.R` → `lineage_validation_results/`: `run_log.txt`, `sessionInfo.txt`, `ml_summary.csv`, `ml_metrics_per_repeat.csv`, `ml_predictions_first_repeat.csv`, `ml_importance_stability_random_split.csv`, `ml_importance_stability_cluster_blocked_cv.csv`, `ml_importance_random_vs_blocked.csv`, `lineage_ST_by_state.csv`, `lineage_cluster_by_state.csv`, `lineage_concentration_by_state.csv`, `loco_cluster_per_held_out_lineage.csv`, `losto_per_held_out_lineage.csv`, `Figure_consolidated.svg/pdf`, a cached `pangenome_matrix.rds`, and, in the sub-folder `test_set_plots/`, `confusion_matrix`, `feature_importance`, `violin_plot_<state>`, `density_plot_<state>` and `samplewise_prediction_<state>` (SVG and PDF) and `plot_summary.txt`.

## ▶️ Running it
```r
# 1. Main model: set the working directory to the folder with the input files
source("Random_Forest.R")

# 2. Copy predictions.csv from State_Results/ to the working directory,
#    because the benchmark script reads it from there
source("Benchmark_Models.R")

# 3. Lineage-aware validation and test-set plots
source("Main_Workflow.R")   # set cfg$fast <- TRUE first for a quick smoke test; finds predictions.csv and feature_importance.csv in State_Results/
```
Expected values in `run_log.txt` for `Main_Workflow.R`: 459 isolates in four states (California 223, Arizona 118, Georgia 95, Ohio 23); `nearZeroVar` keeps 3,061 of 16,866 genes on the full data; about 99% of Georgia isolates are in SNP cluster 8 (99 isolates). Leave-one-cluster-out and leave-one-ST-out are slow (`cfg$do_loco`, `cfg$do_losto`).

## 🧩 Dependencies
R packages: `tidyverse`, `readxl`, `readr`, `dplyr`, `tidyr`, `purrr`, `tibble`, `magrittr`, `caret`, `ranger`, `glmnet`, `kernlab`, `pROC`, `here`, `janitor`, `ggplot2`, `ggthemes`, `RColorBrewer`, `scales`, `extrafont`, `svglite`, `pacman`, and (optional) `patchwork`. A fixed random seed of 123 is used throughout (`cfg$seed`).

---

**Citation:**
This workflow was developed for multiclass geographic prediction of *Salmonella enterica* from poultry manure based on pan-genomic features.
If used in a publication, please cite the corresponding methods description.
