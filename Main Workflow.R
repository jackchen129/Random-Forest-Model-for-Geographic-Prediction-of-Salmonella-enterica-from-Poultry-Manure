# =====================================================================
# Main workflow: lineage-aware validation of a random forest geographic classifier
# Salmonella enterica in poultry manure from the United States (four states:
# California, Arizona, Georgia, Ohio; n = 459)
#
# Question answered: does the classifier still predict state of origin when whole
# lineages are held out of training, or does it mainly recognise the lineage?
#
# What it does
#   1. Loads the isolate table (Isolates.xlsx: isolates and sequence types), the SNP clusters
#      (Clusters.xlsx) and the pan-genome gene presence/absence matrix; keeps states with >= 10 isolates (Colorado, n = 7, and
#      Arkansas, n = 2, are dropped)
#   2. Random forest (probability forest, 750 trees) under four validation designs:
#        random_stratified   random hold-out, stratified by state (0.56:0.44, 255 training /
#                            204 test; 10 repeats)
#        cluster_blocked_cv  grouped 10-fold CV; whole SNP clusters (Clusters.xlsx) are held out together (5 repeats)
#        loco_cluster        leave-one-SNP-cluster-out (LOSCO)
#        losto               leave-one-sequence-type-out (LOSTO); each ST-untypable isolate is its own group
#      plus lineage-only baselines (the state mix of the isolate's ST / SNP cluster in the training data)
#   3. Feature-importance stability across lineage-blocked folds vs random splits
#   4. Consolidated figure (SVG + PDF)
#   5. Optional: plots of the test-set predictions of Random_Forest.R (confusion matrix, per-state
#      probability plots, top 20 genes), when predictions.csv and feature_importance.csv are available
#
# Settings (no hyperparameter tuning is performed in any design)
#   ranger probability forests, 750 trees, default mtry = floor(sqrt(p)), default minimum node size
#   (10 for probability forests), Gini splitting rule. Main model = plain (unweighted) forest;
#   a balanced forest (equal numbers per state in every tree) is run as a check.
#   Feature importance: mean decrease in impurity within folds.
#   Feature filtering: caret::nearZeroVar defaults (freqCut = 95/5, uniqueCut = 10), vectorised and
#   recomputed on every training set. On the full data it should keep 3,061 of 16,866 genes.
#
# Feasibility note (see lineage_*_by_state.csv): ~99% of Georgia isolates belong to ONE
# lineage (ST1974 = SNP cluster 8, 99 isolates). Holding that lineage out removes Georgia from the
# training data, so Georgia cannot be validated lineage-independently. Results are therefore
# reported for all isolates AND without that clone ("excl_clone"), and per state.
#
# Input files (cfg$data_dir; a title row above the header row is expected in each sheet):
#   Isolates.xlsx                      sheets "Isolates" (Isolate, Geographic location) and
#                                      "Sequence types" (Isolate, Sequence type)
#   Clusters.xlsx                      sheet "Clusters" (Isolate, Cluster)
#   Gene_Presence_Absence_Matrix*.xlsx (or .csv)   genes x isolates, 0/1 (16,866 genes x 468 isolates)
# Usage: source("Main_Workflow.R") or `Rscript Main_Workflow.R`.
#        cfg$fast <- TRUE gives a quick smoke test (no LOSCO/LOSTO, fewer trees).
#        Run Random_Forest.R first if the test-set plots (section 4) are wanted; Benchmark_Models.R is run separately (see README.md).
# =====================================================================


## 0. CONFIG ----------------------------------------------------------
cfg <- list(
  data_dir = ".",
  f_iso = NA,    # leave NA to auto-detect, or give the exact file names
  f_clu = NA,
  f_gpa = NA,
  out_dir  = "lineage_validation_results",
  seed     = 123,
  threads  = max(1, parallel::detectCores() - 1),
  fast     = FALSE,
  num_trees       = 750,
  nzv_freq_ratio  = 95/5,      # caret::nearZeroVar defaults, applied inside every training set
  nzv_unique_cut  = 10,
  min_state_n     = 10,        # states with fewer isolates are dropped (Colorado n = 7, Arkansas n = 2)
  holdout_frac    = 0.56,      # training proportion (0.56 training : 0.44 test)
  holdout_repeats = 10,
  k_folds         = 10,
  cv_repeats      = 5,
  do_loco         = TRUE,
  do_losto        = TRUE,
  primary_blocked = "cluster_blocked_cv",
  pred_dir        = "State_Results"   # folder with predictions.csv / feature_importance.csv from Random_Forest.R (section 4)
)
if (cfg$fast) { cfg$k_folds <- 5; cfg$cv_repeats <- 1; cfg$holdout_repeats <- 2
cfg$do_loco <- FALSE; cfg$do_losto <- FALSE; cfg$num_trees <- 150 }

need <- c("readxl", "dplyr", "tidyr", "readr", "ranger", "pROC", "ggplot2")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
has_patchwork <- requireNamespace("patchwork", quietly = TRUE); if (has_patchwork) library(patchwork)

dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(cfg$seed)
log_file <- file.path(cfg$out_dir, "run_log.txt"); if (file.exists(log_file)) file.remove(log_file)
logmsg <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S "), ...); message(m); cat(m, "\n", file = log_file, append = TRUE, sep = "") }
save_csv <- function(df, name) { readr::write_csv(as.data.frame(df), file.path(cfg$out_dir, name)); invisible(df) }
save_plot <- function(p, name, w = 7, h = 5) {
  base <- sub("\\.(png|pdf|svg)$", "", name)
  ggplot2::ggsave(file.path(cfg$out_dir, paste0(base, ".pdf")), p, width = w, height = h, device = "pdf")
  if (requireNamespace("svglite", quietly = TRUE))
    ggplot2::ggsave(file.path(cfg$out_dir, paste0(base, ".svg")), p, width = w, height = h, device = svglite::svglite)
}
find_file <- function(given, rx, what) {
  f <- list.files(cfg$data_dir, full.names = TRUE); f <- f[!grepl("^~\\$", basename(f))]
  hit <- if (!is.na(given)) f[tolower(basename(f)) == tolower(given)] else f[grepl(rx, basename(f), ignore.case = TRUE)]
  if (!length(hit)) stop("Input file for ", what, " not found in ", normalizePath(cfg$data_dir))
  if (length(hit) > 1) message("Several files match ", what, "; using ", basename(hit[1]))
  hit[1]
}

## 1. DATA ------------------------------------------------------------
logmsg("1. Loading data")
f_iso <- find_file(cfg$f_iso, "^([0-9A-Za-z]+[-_])?Isolates\\.xlsx$",  "the isolate table (Isolates.xlsx)")
f_clu <- find_file(cfg$f_clu, "^([0-9A-Za-z]+[-_])?Clusters\\.xlsx$",  "the SNP clusters (Clusters.xlsx)")
f_gpa <- find_file(cfg$f_gpa, "^Gene[ _]Presence[ _]Absence[ _]Matrix.*\\.(xlsx|csv)$", "the gene matrix")

iso <- readxl::read_excel(f_iso, sheet = "Isolates", skip = 1) |> filter(!is.na(`Geographic location`)) |>
  transmute(Isolate, State = trimws(`Geographic location`))
sts <- readxl::read_excel(f_iso, sheet = "Sequence types", skip = 1) |> filter(Isolate %in% iso$Isolate) |>
  transmute(Isolate, ST = as.character(`Sequence type`))
cls <- readxl::read_excel(f_clu, sheet = "Clusters", skip = 1) |> filter(Isolate %in% iso$Isolate) |>
  transmute(Isolate, tree_cluster = paste0("C", Cluster))
iso <- iso |> left_join(sts, by = "Isolate") |> left_join(cls, by = "Isolate")
stopifnot(!anyNA(iso$ST), !anyNA(iso$tree_cluster))
keep_states <- names(which(table(iso$State) >= cfg$min_state_n))
iso <- iso |> filter(State %in% keep_states)
iso$State <- factor(iso$State, levels = names(sort(table(iso$State), decreasing = TRUE)))
iso$ST_label <- ifelse(grepl("^NT", iso$ST), "NT", iso$ST)                       # for tables
iso$ST_block <- ifelse(grepl("^NT", iso$ST), paste0("NT_", iso$Isolate), iso$ST)  # untypable isolates are not one lineage
ids <- iso$Isolate; y <- iso$State; classes <- levels(y)
logmsg("   ", nrow(iso), " isolates in ", length(classes), " states: ",
       paste0(classes, " (", as.integer(table(y)), ")", collapse = ", "))

cache <- file.path(cfg$out_dir, "pangenome_matrix.rds")        # the xlsx is slow: cached after the first read
if (file.exists(cache)) { X <- readRDS(cache) } else {
  if (grepl("\\.csv$", f_gpa, ignore.case = TRUE)) {
    g <- readr::read_csv(f_gpa, show_col_types = FALSE)
  } else {
    hdr <- readxl::read_excel(f_gpa, n_max = 1)
    g   <- readxl::read_excel(f_gpa, col_types = c("text", rep("numeric", ncol(hdr) - 1)))
  }
  X <- t(as.matrix(g[, -1])); colnames(X) <- g[[1]]
  X[is.na(X)] <- 0; X[X > 0] <- 1; storage.mode(X) <- "integer"; saveRDS(X, cache)
}
stopifnot(all(ids %in% rownames(X))); X <- X[ids, , drop = FALSE]

# lineage structure: how much of each state sits in one lineage? (supports the choice of blocking)
save_csv(iso |> count(ST_label, State) |> pivot_wider(names_from = State, values_from = n, values_fill = 0) |>
           mutate(n = rowSums(across(all_of(classes)))) |> arrange(desc(n)), "lineage_ST_by_state.csv")
save_csv(iso |> count(tree_cluster, State) |> pivot_wider(names_from = State, values_from = n, values_fill = 0) |>
           mutate(n = rowSums(across(all_of(classes)))) |> arrange(desc(n)), "lineage_cluster_by_state.csv")
share <- iso |> group_by(State) |> summarise(n = n(), clusters = n_distinct(tree_cluster), STs = n_distinct(ST_label),
                                             top_cluster_share = max(table(tree_cluster)) / n(), .groups = "drop")
save_csv(share, "lineage_concentration_by_state.csv"); print(as.data.frame(share))
clone_state   <- as.character(share$State[which.max(share$top_cluster_share)])
clone_cluster <- names(which.max(table(iso$tree_cluster[iso$State == clone_state])))
is_clone      <- iso$tree_cluster == clone_cluster
logmsg("   ", round(100 * max(share$top_cluster_share), 1), "% of ", clone_state, " isolates are in cluster ", clone_cluster,
       " (", sum(is_clone), " isolates): holding it out removes ", clone_state, " from training; results are also reported excluding it.")

## 2. RANDOM FOREST AND VALIDATION DESIGNS ----------------------------
logmsg("2. Random forest: lineage-blocked validation")
keep_cols <- function(M) {                    # vectorised caret::nearZeroVar
  n <- nrow(M); n1 <- colSums(M == 1L); n0 <- n - n1
  second <- pmin(n1, n0); fr <- pmax(n1, n0) / second; pu <- 100 * ((n1 > 0) + (n0 > 0)) / n
  second > 0 & !(fr > cfg$nzv_freq_ratio & pu < cfg$nzv_unique_cut)
}
logmsg("   nearZeroVar keeps ", sum(keep_cols(X)), " of ", ncol(X), " genes on the full data (expected: 3,061)")

bal_fallbacks <- 0L
# mode "unweighted" = plain forest (MAIN); "balanced" = equal numbers per state in every tree (check)
fit_rf <- function(tr, mode = "unweighted", importance = "none", seed = 1) {
  keep <- keep_cols(X[tr, , drop = FALSE]); ytr <- droplevels(y[tr])
  a <- list(x = X[tr, keep, drop = FALSE], y = ytr, num.trees = cfg$num_trees, probability = TRUE,
            importance = importance, seed = seed, num.threads = cfg$threads)
  if (mode == "balanced" && min(table(ytr)) >= 5) {          # too few isolates in a state (e.g. Georgia after its clone is held out): plain forest
    a$sample.fraction <- rep(min(table(ytr)) - 0.5, nlevels(ytr)) / length(ytr); a$replace <- FALSE
  } else if (mode == "balanced") bal_fallbacks <<- bal_fallbacks + 1L
  list(rf = do.call(ranger::ranger, a), keep = keep)
}
pred_rf <- function(fit, te) {
  P <- predict(fit$rf, X[te, fit$keep, drop = FALSE], num.threads = cfg$threads)$predictions
  out <- matrix(0, nrow(P), length(classes), dimnames = list(NULL, classes)); out[, colnames(P)] <- P; out
}
lookup_p <- function(grp, tr, te) {            # lineage-only baseline: state mix of the group in training
  prior <- as.numeric(table(y[tr])[classes]) / length(tr)
  tabs <- table(grp[tr], y[tr])[, classes, drop = FALSE]
  P <- t(sapply(as.character(grp[te]), function(g) {
    if (g %in% rownames(tabs)) (tabs[g, ] + prior) / (sum(tabs[g, ]) + 1) else prior }))
  colnames(P) <- classes; P
}
metrics <- function(truth, P) {
  truth <- factor(truth, levels = classes); n <- length(truth)
  pred  <- factor(classes[max.col(P, ties.method = "first")], levels = classes)
  cm <- table(truth, pred); rec <- diag(cm) / rowSums(cm); acc <- sum(diag(cm)) / n
  pe <- sum(rowSums(cm) * colSums(cm)) / n^2
  s <- n; mcc <- (sum(diag(cm)) * s - sum(rowSums(cm) * colSums(cm))) /
    sqrt((s^2 - sum(colSums(cm)^2)) * (s^2 - sum(rowSums(cm)^2)))
  auc <- mean(sapply(classes[table(truth) > 0 & table(truth) < n], function(k)
    as.numeric(pROC::auc(pROC::roc(truth == k, P[, k], levels = c(FALSE, TRUE), direction = "<", quiet = TRUE)))))
  out <- data.frame(n = n, accuracy = acc, balanced_accuracy = mean(rec, na.rm = TRUE), kappa = (acc - pe) / (1 - pe),
                    MCC = mcc, AUC_macro = auc, majority_baseline = max(table(truth)) / n)
  out[paste0("recall_", classes)] <- as.list(unname(rec)); out
}
make_splits <- function(sc, rep_i) {
  set.seed(cfg$seed + 1000 * rep_i); idx <- seq_len(nrow(iso))
  if (sc$type == "holdout") {
    tr <- unlist(lapply(split(idx, y), function(v) sample(v, floor(sc$frac * length(v)))))   # floor, as dplyr::slice_sample(prop =): 255 training / 204 test
    return(list(list(tr = tr, te = setdiff(idx, tr))))
  }
  g <- as.character(iso[[sc$block]])
  if (sc$type == "loo") return(lapply(unique(g), function(u) list(tr = idx[g != u], te = idx[g == u])))
  gs <- data.frame(g = unique(g)); gc <- table(factor(g, levels = gs$g), y)               # groups x classes
  gs <- gs[order(-as.vector(rowSums(gc))[match(gs$g, rownames(gc))] * runif(nrow(gs), 0.7, 1.3)), , drop = FALSE]
  tot <- colSums(gc); fc <- matrix(0, sc$k, length(classes)); asg <- integer(nrow(gs))
  for (i in seq_len(nrow(gs))) {                                                            # greedy: balance size and every state across folds
    cnt <- as.numeric(gc[gs$g[i], ]); cost <- apply(fc + matrix(cnt, sc$k, length(classes), byrow = TRUE), 1,
                                                    function(v) sum(v / tot)^1 + 4 * sum((v / tot)^2))
    f <- which.min(cost); asg[i] <- f; fc[f, ] <- fc[f, ] + cnt
  }
  fold <- setNames(asg, gs$g)[g]
  Filter(function(z) length(z$te) > 0, lapply(seq_len(sc$k), function(f) list(tr = idx[fold != f], te = idx[fold == f])))
}
schemes <- list(
  random_stratified  = list(type = "holdout", frac = cfg$holdout_frac, reps = cfg$holdout_repeats, balanced = TRUE),
  cluster_blocked_cv = list(type = "kfold", block = "tree_cluster", k = cfg$k_folds, reps = cfg$cv_repeats, balanced = TRUE))
if (cfg$do_loco)  schemes$loco_cluster <- list(type = "loo", block = "tree_cluster", reps = 1, balanced = FALSE)
if (cfg$do_losto) schemes$losto         <- list(type = "loo", block = "ST_block",     reps = 1, balanced = FALSE)

imp_store <- list()
run_scheme <- function(nm, sc) {
  mets <- list(); preds <- list()
  for (r in seq_len(sc$reps)) {
    te <- integer(0); pool <- list()
    for (s in make_splits(sc, r)) {
      f <- fit_rf(s$tr, "unweighted", importance = "impurity", seed = r)
      imp_store[[nm]][[length(imp_store[[nm]]) + 1]] <<- f$rf$variable.importance
      add <- function(m, P) pool[[m]] <<- rbind(pool[[m]], P)
      add("RF_unweighted", pred_rf(f, s$te))
      if (sc$balanced) add("RF_balanced", pred_rf(fit_rf(s$tr, "balanced", seed = r), s$te))
      add("lookup_ST", lookup_p(iso$ST_block, s$tr, s$te))
      add("lookup_tree_cluster", lookup_p(iso$tree_cluster, s$tr, s$te))
      te <- c(te, s$te)
    }
    for (m in names(pool)) for (scope in c("all", "excl_clone")) {
      sel <- if (scope == "all") rep(TRUE, length(te)) else !is_clone[te]
      mets[[length(mets) + 1]] <- cbind(scheme = nm, model = m, scope = scope, rep = r, metrics(y[te][sel], pool[[m]][sel, , drop = FALSE]))
    }
    if (r == 1) for (m in names(pool))
      preds[[length(preds) + 1]] <- data.frame(scheme = nm, model = m, Isolate = ids[te], truth = y[te],
                                               ST = iso$ST_label[te], tree_cluster = iso$tree_cluster[te], pool[[m]])
  }
  list(metrics = bind_rows(mets), preds = bind_rows(preds))
}
res <- list()
for (nm in names(schemes)) { logmsg("   scheme: ", nm); res[[nm]] <- run_scheme(nm, schemes[[nm]]) }

if (bal_fallbacks > 0) logmsg("   note: the balanced forest fell back to a plain forest in ", bal_fallbacks, " fold(s) where a state had < 5 training isolates")
ml_metrics <- bind_rows(lapply(res, `[[`, "metrics")); ml_preds <- bind_rows(lapply(res, `[[`, "preds"))
ml_summary <- ml_metrics |> group_by(scheme, model, scope) |>
  summarise(across(c(accuracy, balanced_accuracy, kappa, MCC, AUC_macro, majority_baseline, starts_with("recall_")),
                   list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE)), .names = "{.col}_{.fn}"),
            n_isolates = first(n), n_repeats = n(), .groups = "drop")
save_csv(ml_metrics, "ml_metrics_per_repeat.csv"); save_csv(ml_summary, "ml_summary.csv"); save_csv(ml_preds, "ml_predictions_first_repeat.csv")
print(ml_summary |> filter(model %in% c("RF_unweighted", "lookup_tree_cluster")) |>
        transmute(scheme, model, scope, n_isolates, acc = round(accuracy_mean, 3), bal_acc = round(balanced_accuracy_mean, 3),
                  AUC = round(AUC_macro_mean, 3), baseline = round(majority_baseline_mean, 3)), n = 60)

# per held-out lineage (LOCO / LOSTO): which lineages are predicted correctly?
for (nm in intersect(c("loco_cluster", "losto"), names(res))) {
  grp <- if (nm == "loco_cluster") "tree_cluster" else "ST"
  pp <- res[[nm]]$preds |> filter(model == "RF_unweighted")
  pp$pred <- classes[max.col(as.matrix(pp[, classes]), ties.method = "first")]
  save_csv(pp |> group_by(group = .data[[grp]]) |>
             summarise(n = n(), true_states = paste(names(table(truth)[table(truth) > 0]), table(truth)[table(truth) > 0], collapse = "; "),
                       accuracy = mean(pred == as.character(truth)), .groups = "drop") |> arrange(desc(n)),
           paste0(nm, "_per_held_out_lineage.csv"))
}

# feature-importance stability across lineage-blocked folds vs the random split
imp_mat <- function(lst) { f <- unique(unlist(lapply(lst, names)))
sapply(lst, function(v) { o <- setNames(rep(NA_real_, length(f)), f); o[names(v)] <- v; o }) }
summarise_imp <- function(lst, top = 20) {
  M <- imp_mat(lst); rk <- apply(M, 2, function(v) rank(-v, na.last = "keep", ties.method = "min"))
  data.frame(feature = rownames(M), mean_importance = rowMeans(M, na.rm = TRUE), folds_in_top = rowSums(rk <= top, na.rm = TRUE),
             folds_present = rowSums(!is.na(M)), stringsAsFactors = FALSE) |> arrange(desc(folds_in_top), desc(mean_importance))
}
imp_random <- summarise_imp(imp_store$random_stratified); imp_random$annotated <- !grepl("^group_", imp_random$feature)
save_csv(imp_random, "ml_importance_stability_random_split.csv")
imp_blocked <- summarise_imp(imp_store[[cfg$primary_blocked]]); imp_blocked$annotated <- !grepl("^group_", imp_blocked$feature)
save_csv(imp_blocked, paste0("ml_importance_stability_", cfg$primary_blocked, ".csv"))
common <- intersect(imp_blocked$feature, imp_random$feature)
ic <- data.frame(design = cfg$primary_blocked,
                 spearman_mean_importance = cor(imp_blocked$mean_importance[match(common, imp_blocked$feature)],
                                                imp_random$mean_importance[match(common, imp_random$feature)], method = "spearman"),
                 top20_overlap = length(intersect(head(arrange(imp_blocked, desc(mean_importance))$feature, 20),
                                                  head(arrange(imp_random,  desc(mean_importance))$feature, 20))))
save_csv(ic, "ml_importance_random_vs_blocked.csv"); print(ic)

## 3. FIGURE ----------------------------------------------------------
scheme_lab <- c(random_stratified = "Random hold-out", cluster_blocked_cv = "Cluster-blocked CV",
                loco_cluster = "LOSCO", losto = "LOSTO")
model_lab  <- c(RF_unweighted = "Random forest", lookup_ST = "Sequence type only", lookup_tree_cluster = "SNP cluster only")
scheme_lev <- unname(scheme_lab[names(scheme_lab) %in% unique(ml_summary$scheme)])
rename_gene <- function(x) sub("^group_", "group ", x)

pb <- ml_preds |> filter(scheme == cfg$primary_blocked, model == "RF_unweighted")
cm <- pb |> mutate(pred = factor(classes[max.col(as.matrix(pb[, classes]), ties.method = "first")], levels = classes)) |>
  count(truth, pred) |> group_by(truth) |> mutate(pct = round(100 * n / sum(n), 1)) |> ungroup()
pA <- ggplot(cm, aes(pred, truth, fill = n)) + geom_tile(colour = "white") +
  geom_text(aes(label = paste0(n, "\n(", pct, "%)")), size = 3.8) +
  scale_fill_gradient(low = "white", high = "#2171B5", guide = "none") +
  labs(title = paste0("A  Confusion matrix (", scheme_lab[[cfg$primary_blocked]], ")"), x = "Predicted state", y = "Actual state") + theme_minimal()

rec_long <- ml_summary |> filter(model == "RF_unweighted", scope == "all") |>
  select(scheme, matches("^recall_.*_mean$")) |>
  pivot_longer(-scheme, names_to = "state", values_to = "recall") |>
  mutate(state = sub("_mean$", "", sub("^recall_", "", state)),
         state = factor(state, levels = classes),
         design = factor(scheme_lab[scheme], levels = scheme_lev))
pB <- ggplot(rec_long, aes(state, recall, fill = design)) + geom_col(position = "dodge") +
  labs(title = "B  Per-state recall by validation design", x = NULL, y = "Recall", fill = "Validation design") +
  theme_minimal() + theme(legend.position = "bottom")

acc_df <- ml_summary |> filter(scope == "all", model %in% names(model_lab)) |>
  mutate(design = factor(scheme_lab[scheme], levels = scheme_lev),
         model_f = factor(model_lab[model], levels = unname(model_lab)))
pC <- ggplot(acc_df, aes(design, balanced_accuracy_mean, fill = model_f)) + geom_col(position = "dodge") +
  geom_hline(yintercept = 1 / length(classes), lty = 2, colour = "grey50") +
  labs(title = "C  Balanced accuracy: random forest vs lineage-only baselines", x = NULL, y = "Balanced accuracy", fill = "Model") +
  theme_minimal() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 20, hjust = 1))

imp_top <- imp_blocked |> arrange(desc(folds_in_top), desc(mean_importance)) |> head(20) |> mutate(gene = rename_gene(feature))
pD <- ggplot(imp_top, aes(reorder(gene, mean_importance), mean_importance, fill = annotated)) + geom_col() + coord_flip() +
  scale_fill_manual(values = c(`TRUE` = "#984EA3", `FALSE` = "grey60"), labels = c(`FALSE` = "Unannotated group", `TRUE` = "Annotated gene")) +
  labs(title = "D  Top 20 genes (cluster-blocked folds)", x = NULL, y = "Mean impurity importance", fill = NULL) +
  theme_minimal() + theme(axis.text.y = element_text(face = "italic"))
panels <- list(A_confusion_matrix = pA, B_recall_by_design = pB, C_balanced_accuracy = pC, D_top20_importance = pD)
for (nm in names(panels)) save_plot(panels[[nm]], paste0("Figure_panel", nm), 6, 5)
if (has_patchwork) save_plot((pA | pB) / (pC | pD), "Figure_consolidated", 12, 9)

## 4. TEST-SET PLOTS OF THE RANDOM HOLD-OUT MODEL (optional) -----------
# Plots the test-set predictions of Random_Forest.R: confusion matrix; per-state violin, density and
# sample-wise plots of the predicted probabilities; top 20 predictive genes; and a short text summary.
# Needs predictions.csv and feature_importance.csv from Random_Forest.R, looked for in cfg$data_dir and
# cfg$pred_dir; this section is skipped when they are not found.
find_pred <- function(name) { f <- file.path(c(cfg$data_dir, cfg$pred_dir), name); f[file.exists(f)][1] }
f_pred <- find_pred("predictions.csv"); f_imp <- find_pred("feature_importance.csv")
if (is.na(f_pred) || is.na(f_imp)) {
  logmsg("4. Test-set plots skipped: predictions.csv / feature_importance.csv not found (run Random_Forest.R first)")
} else {
  logmsg("4. Test-set plots (random hold-out model from Random_Forest.R)")
  dir.create(file.path(cfg$out_dir, "test_set_plots"), showWarnings = FALSE)
  tp <- function(x) file.path("test_set_plots", x)           # sub-folder of cfg$out_dir
  theme_ts <- function() theme_gray(base_size = 11) +
    theme(panel.grid.major = element_line(colour = "grey80"), axis.line = element_line(colour = "black"),
          plot.title = element_text(face = "bold", hjust = 0.5))
  
  imp_rf <- readr::read_csv(f_imp, show_col_types = FALSE)
  names(imp_rf) <- tolower(gsub("[^A-Za-z0-9]+", "_", names(imp_rf)))
  imp_rf <- imp_rf |> rename(Gene = feature, Overall = overall) |> arrange(desc(Overall))
  pr_raw <- readr::read_csv(f_pred, show_col_types = FALSE)
  c2o <- distinct(pr_raw, actual, actual_orig); c2o <- setNames(as.character(c2o$actual_orig), c2o$actual)  # clean -> original names
  pr <- pr_raw |> mutate(Actual_orig = c2o[as.character(actual)], Predicted_orig = c2o[as.character(predicted)])
  prob_cols <- intersect(names(c2o), names(pr))
  stopifnot(length(prob_cols) > 0)
  
  # confusion matrix and summary metrics
  tab <- table(Reference = pr$Actual_orig, Prediction = pr$Predicted_orig)
  acc <- sum(diag(tab)) / sum(tab); pe <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
  kap <- (acc - pe) / (1 - pe)
  p_cm <- ggplot(as.data.frame(tab), aes(Prediction, Reference, fill = Freq)) + geom_tile(colour = "white") +
    geom_text(aes(label = Freq), colour = "black", size = 4) +
    scale_fill_gradient(low = "white", high = "#E69F00") +
    labs(title = "Confusion matrix (state classification)") + theme_ts() + coord_fixed()
  save_plot(p_cm, tp("confusion_matrix"), 6, 5)
  
  # top 20 predictive genes
  p_imp <- imp_rf |> head(20) |> mutate(Gene = gsub("\\.", " ", Gene)) |>
    ggplot(aes(reorder(Gene, Overall), Overall, fill = Overall)) + geom_col(width = 0.7) +
    geom_text(aes(label = round(Overall, 2)), hjust = -0.1, size = 3.5) + coord_flip() +
    scale_fill_gradient(low = "#56B4E9", high = "#3d5a80") +
    labs(title = "Top 20 predictive genes (state classification)", x = NULL, y = "Importance score") +
    theme_minimal() + theme(panel.background = element_rect(fill = "grey90"),
                            plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none") +
    ylim(0, max(imp_rf$Overall[1:20]) * 1.15)
  save_plot(p_imp, tp("feature_importance"), 8, 6)
  
  # per-state probability plots
  for (cls in prob_cols) {
    lab <- c2o[[cls]]
    p_v <- ggplot(pr, aes(Actual_orig, .data[[cls]], fill = Actual_orig)) + geom_violin(trim = FALSE, alpha = 0.7) +
      geom_jitter(width = 0.2, size = 1.2, alpha = 0.5) + scale_fill_brewer(palette = "Set2") +
      labs(title = paste("Prediction probabilities:", lab), y = paste0("Probability (", lab, ")"),
           x = "Actual state", fill = "Actual state") + theme_ts()
    p_d <- ggplot(pr, aes(.data[[cls]], fill = Actual_orig)) + geom_density(alpha = 0.6) +
      scale_fill_brewer(palette = "Dark2") +
      labs(title = paste("Density of probabilities:", lab), x = paste0("Predicted probability (", lab, ")"),
           y = "Density", fill = "Actual state") + theme_ts()
    p_s <- pr |> arrange(.data[[cls]]) |> mutate(SampleIndex = row_number()) |>
      ggplot(aes(SampleIndex, .data[[cls]], colour = Actual_orig, shape = Predicted_orig)) +
      geom_point(size = 2) + geom_line(aes(group = 1), colour = "grey70", linetype = "dotted") +
      scale_colour_brewer(palette = "Set1") +
      labs(title = paste("Sample-wise prediction probabilities:", lab), x = "Sample index",
           y = paste0("Predicted probability (", lab, ")"), colour = "Actual state", shape = "Predicted state") + theme_ts()
    save_plot(p_v, tp(paste0("violin_plot_", lab)), 6, 5)
    save_plot(p_d, tp(paste0("density_plot_", lab)), 6, 5)
    save_plot(p_s, tp(paste0("samplewise_prediction_", lab)), 8, 6)
  }
  
  writeLines(c("Gene-based state prediction summary (random hold-out test set)", "",
               paste("States:", paste(unname(c2o), collapse = ", ")), "",
               paste("Accuracy:", round(acc, 3)), paste("Kappa:", round(kap, 3)), "", "Confusion matrix:",
               capture.output(print(tab)), "", "Top 20 predictive genes:",
               capture.output(print(as.data.frame(imp_rf[1:20, ])))),
             file.path(cfg$out_dir, "test_set_plots", "plot_summary.txt"))
}

writeLines(capture.output(sessionInfo()), file.path(cfg$out_dir, "sessionInfo.txt"))
logmsg("Done. Results in ", normalizePath(cfg$out_dir))