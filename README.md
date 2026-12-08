# Geographic Prediction of *Salmonella enterica* from Poultry Manure in the United States
Random Forest Model for Geographic Prediction of *Salmonella enterica* in Poultry Manure from the United States Trained Based on Gene Presence/Absence, with Lineage-Aware Validation

This repository contains the R code for predicting the state of origin (California, Arizona, Georgia, or Ohio) of poultry manure-associated *Salmonella enterica* isolates with a random forest trained on pan-genome gene presence/absence data, and for testing whether the prediction generalizes beyond clonal population structure.

## 📂 Scripts
- `Main_Workflow.R` — **Main script** (feature filtering, random forest, random hold-out and lineage-aware validation, feature-importance stability, figures). All settings are in the `cfg` list at the top.

## 🧠 What `Main_Workflow.R` does
1. **Loads the data**: the isolate table (`Isolates.xlsx`, sheets `Isolates` and `Sequence types`), the SNP clusters (`Clusters.xlsx`, sheet `Clusters`), and the pan-genome gene presence/absence matrix (`Gene Presence Absence Matrix.xlsx`). Place the three files in `cfg$data_dir`. States with fewer than 10 isolates are dropped (Colorado, n = 7, and Arkansas, n = 2), which leaves California (223), Arizona (118), Georgia (95), and Ohio (23); n = 459.
2. **Filters features**: near-zero-variance genes are removed with the default `caret::nearZeroVar` criteria (`freqCut = 95/5`, `uniqueCut = 10`), implemented as a vectorised function and **recomputed on every training set**. For binary data this removes genes present in fewer than 5% or more than 95% of the training isolates. On the full data the script keeps **3,061 of 16,866** genes (reported in `run_log.txt`).
3. **Fits random forests** with `ranger` (probability forests, 750 trees). **No hyperparameters are tuned**: `mtry = floor(sqrt(p))`, minimum node size 10 (the `ranger` default for probability forests) and the Gini splitting rule are the software defaults. The main model is a plain (unweighted) forest. A balanced forest, in which every tree is grown on equal numbers of isolates from each state, is also fitted as a check.
4. **Validates under four designs**: stratified random hold-out (0.56 training : 0.44 test; 255 training and 204 test isolates; 10 repeats), grouped 10-fold cross-validation holding out whole SNP clusters (5 repeats), leave-one-SNP-cluster-out (LOSCO), and leave-one-sequence-type-out (LOSTO), in which each ST-untypable isolate is its own group. Lineage-only baselines predict the state mix of an isolate's ST or SNP cluster in the training data.
5. **Reports results for all isolates and without the Georgia clone.** About 99% of Georgia isolates belong to one lineage (ST1974, SNP cluster 8, 99 isolates). Holding it out removes Georgia from the training data, so Georgia cannot be validated lineage-independently, and results are also reported with that clone excluded (`excl_clone`).
6. **Feature importance**: mean decrease in impurity within folds, compared between cluster-blocked folds and random splits (stability across folds, rank correlation, and top-20 overlap).
7. **Produces a figure** (SVG and PDF): confusion matrix, per-state recall by validation design, balanced accuracy of the random forest against the lineage-only baselines, and the top 20 genes in the blocked folds.
8. **Plots the random hold-out test-set predictions** (first repeat): confusion matrix; for each state, a violin plot, a density plot, and a sample-wise plot of the predicted probabilities; the top 20 genes by mean impurity importance across the random-split fits; and a short text summary (accuracy, κ, confusion matrix, top 20 genes).

## 🗂️ Input files
| File | Content |
|---|---|
| `Isolates.xlsx` | Sheet `Isolates` (columns `Isolate` and `Geographic location`) and sheet `Sequence types` (columns `Isolate` and `Sequence type`). A title row above the header row is expected. |
| `Clusters.xlsx` | Sheet `Clusters` (columns `Isolate` and `Cluster`) assigning every isolate to one of the 33 SNP clusters. A title row above the header row is expected. |
| `Gene Presence Absence Matrix.xlsx` | Genes (rows) × isolates (columns), 0/1; 16,866 genes × 468 isolates. The first column is `Gene`. |

## 📊 Outputs (`lineage_validation_results/`)
`run_log.txt`, `sessionInfo.txt`, `ml_summary.csv`, `ml_metrics_per_repeat.csv`, `ml_predictions_first_repeat.csv`, `ml_importance_stability_random_split.csv`, `ml_importance_stability_cluster_blocked_cv.csv`, `ml_importance_random_vs_blocked.csv`, `lineage_ST_by_state.csv`, `lineage_cluster_by_state.csv`, `lineage_concentration_by_state.csv`, `loco_cluster_per_held_out_lineage.csv`, `losto_per_held_out_lineage.csv`, `Figure_consolidated.svg/pdf`, a cached `pangenome_matrix.rds`, and, in the sub-folder `test_set_plots/`, `confusion_matrix`, `feature_importance`, `violin_plot_<state>`, `density_plot_<state>` and `samplewise_prediction_<state>` (SVG and PDF) and `plot_summary.txt`.

## ▶️ Running it
```r
source("Main_Workflow.R")   # set cfg$fast <- TRUE first for a quick smoke test
```
Expected values in `run_log.txt`: 459 isolates in four states (California 223, Arizona 118, Georgia 95, Ohio 23); `nearZeroVar` keeps 3,061 of 16,866 genes on the full data; about 99% of Georgia isolates are in SNP cluster 8 (99 isolates). Leave-one-cluster-out and leave-one-ST-out are slow (`cfg$do_loco`, `cfg$do_losto`).

## 🧩 Dependencies
R packages: `readxl`, `dplyr`, `tidyr`, `readr`, `ranger`, `pROC`, `ggplot2`, `RColorBrewer`, and (optional) `svglite` and `patchwork`. A fixed random seed of 123 is used throughout (`cfg$seed`).

---

**Citation:**
This workflow was developed for multiclass geographic prediction of *Salmonella enterica* from poultry manure based on pan-genomic features.
If used in a publication, please cite the corresponding methods description.
