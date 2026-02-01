# ============================================================
# MATRIX demographic model training (Random Forest; ranger)
#
# Author: Desmond S. Mensah
# Affiliation: Department of Forestry and Natural Resources, Purdue University
# Date: 2026-01-31
#
# Description:
# This script trains Random Forest demographic models (growth,
# recruitment, mortality) within the MATRIX framework using the
# ranger package. The workflow includes preprocessing, median
# imputation of missing numeric values, repeated hyperparameter
# tuning with an 80/20 split, and final model fitting on the full
# dataset.
#
# Outputs:
# - tuning_results.csv
# - oob_metrics.csv
# - ranger_final.rds
# - sessionInfo.txt
#
# Notes:
# - Input data are subject to contributor-governed access.
# - Imputed inputs are generated internally and not stored.
# ============================================================



suppressPackageStartupMessages({
  library(tidyverse)
  library(ranger)
  library(foreach); library(doParallel); library(doRNG)
})

# ---------- Utilities ----------
median_impute <- function(df) {
  num <- names(df)[sapply(df, is.numeric)]
  for (nm in num) if (anyNA(df[[nm]])) {
    m <- median(df[[nm]], na.rm = TRUE)
    df[[nm]][is.na(df[[nm]])] <- m
  }
  df
}
drop_constant_cols <- function(df, exclude = character()) {
  keep <- vapply(df, function(x) length(unique(x[!is.na(x)])) > 1, logical(1))
  keep[exclude] <- TRUE
  df[, keep, drop = FALSE]
}
make_model_frame <- function(df, y,
                             drop_ids = c("PlotID","Longitude","Latitude","LAT","LON","X","Y")) {
  stopifnot(y %in% names(df))
  df <- df %>% select(-any_of(drop_ids))
  num_cols <- names(df)[sapply(df, is.numeric)]
  keep <- unique(c(y, num_cols))
  df2 <- df[, keep, drop = FALSE]
  df2 <- drop_constant_cols(df2, exclude = y)
  median_impute(df2)
}
rmse <- function(obs, pred) sqrt(mean((obs - pred)^2))
r2   <- function(obs, pred) 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)

# ---------- Grid builder (mirrors MATRIX: ntree 10..200 (~20 steps), nodesize 1..5; mtry scales with p) ----------
build_grid <- function(p, max_ntree = 200, n_steps = 20) {
  ntree_vals <- unique(round(seq(10, max_ntree, length.out = n_steps)))
  nodesize_vals <- 1:5
  mtry_vals <- if (p <= 10) 1:min(5, max(2, p))
  else unique(round(seq(max(1, floor(0.05*p)), floor(0.8*p), length.out = 5)))
  expand.grid(ntree = ntree_vals, nodesize = nodesize_vals, mtry = mtry_vals, KEEP.OUT.ATTRS = FALSE)
}

# ---------- Tuning (tiny subsample + fixed 80/20 split, repeated; matches your logic) ----------
tune_ranger_grid_repeated <- function(train_df, y,
                                      n_repeats = 10, prop_tune = 0.005, min_tune_n = 1000,
                                      max_ntree = 200, n_ntree_steps = 20,
                                      seed = 42, num_threads = max(1, parallel::detectCores()-1)) {
  set.seed(seed)
  df <- make_model_frame(train_df, y)
  n  <- nrow(df)

  tune_n  <- max(min_tune_n, floor(prop_tune * n))
  idx_tune <- sample.int(n, size = tune_n, replace = TRUE)   # with replacement (legacy behavior)
  df_tune  <- df[idx_tune, , drop = FALSE]

  idx_test <- sample.int(n = nrow(df_tune), size = floor(0.2 * nrow(df_tune)), replace = FALSE)
  df_test  <- df_tune[idx_test, , drop = FALSE]
  df_train <- df_tune[-idx_test, , drop = FALSE]

  p <- ncol(df_train) - 1
  grid <- build_grid(p, max_ntree, n_ntree_steps)
  rmse_mat <- matrix(NA_real_, nrow = nrow(grid), ncol = n_repeats)

  for (r in seq_len(n_repeats)) {
    for (g in seq_len(nrow(grid))) {
      pars <- grid[g, ]
      fit <- ranger(
        dependent.variable.name = y,
        data               = df_train,
        num.trees          = pars$ntree,
        mtry               = pars$mtry,
        min.node.size      = pars$nodesize,
        sample.fraction    = 1.0,
        splitrule          = "variance",
        importance         = "none",
        seed               = seed + r*1000 + g,
        oob.error          = FALSE,
        num.threads        = num_threads
      )
      pred <- predict(fit, data = df_test)$predictions
      rmse_mat[g, r] <- rmse(df_test[[y]], pred)
    }
    cat("Repeat", r, "of", n_repeats, "done\n")
  }

  grid$rmse_mean <- rowMeans(rmse_mat)
  grid$rmse_sd   <- apply(rmse_mat, 1, sd)
  grid[order(grid$rmse_mean), ]
}

# ---------- Final fit on full data ----------
fit_final_ranger <- function(train_df, y, best_row, seed = 4242, num_threads = max(1, parallel::detectCores()-1)) {
  df <- make_model_frame(train_df, y)
  rf <- ranger(
    dependent.variable.name = y,
    data               = df,
    num.trees          = best_row$ntree,
    mtry               = best_row$mtry,
    min.node.size      = best_row$nodesize,
    sample.fraction    = 1.0,
    splitrule          = "variance",
    importance         = "permutation",
    seed               = seed,
    oob.error          = TRUE,
    keep.inbag         = TRUE,
    num.threads        = num_threads
  )
  metrics <- tibble(
    RMSE_OOB = rmse(df[[y]], rf$predictions),
    R2_OOB   = r2(df[[y]], rf$predictions)
  )
  list(model = rf, metrics = metrics, features = setdiff(names(df), y))
}


# ---------- Convenience wrapper: train on any CSV, save artifacts ----------
train_and_save <- function(csv_path, target, save_dir,
                           n_repeats = 10, prop_tune = 0.005, min_tune_n = 1000,
                           max_ntree = 200, n_ntree_steps = 20,
                           seed = 42, threads = max(1, parallel::detectCores()-1)) {
  dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
  df <- read.csv(csv_path, check.names = TRUE)

  tune_tbl <- tune_ranger_grid_repeated(
    train_df = df, y = target,
    n_repeats = n_repeats,
    prop_tune = prop_tune, min_tune_n = min_tune_n,
    max_ntree = max_ntree, n_ntree_steps = n_ntree_steps,
    seed = seed, num_threads = threads
  )
  readr::write_csv(tune_tbl, file.path(save_dir, "tuning_results.csv"))
  best <- tune_tbl %>% slice_min(rmse_mean, n = 1)

  final <- fit_final_ranger(df, y = target, best_row = best, seed = seed + 1000, num_threads = threads)
  readr::write_csv(final$metrics, file.path(save_dir, "oob_metrics.csv"))
  saveRDS(list(model = final$model, features = final$features, target = target, best = best),
          file = file.path(save_dir, "ranger_final.rds"))
  
  writeLines(capture.output(sessionInfo()), file.path(save_dir, "sessionInfo.txt"))

  list(best = best, metrics = final$metrics, features = final$features, pack_path = file.path(save_dir, "ranger_final.rds"))
}

# ============================================================
# Example runs (edit paths for your environment)
# ============================================================

# Example: Recruitment model (target = R)
# res_R <- train_and_save(
#   csv_path = "data/processed/recruitment_cov.csv",
#   target   = "R",
#   save_dir = "outputs/models",
#   n_repeats = 10, prop_tune = 0.7, min_tune_n = 3000,
#   max_ntree = 1000, n_ntree_steps = 20,
#   seed = 42, threads = 16
# )

# Example: Mortality model (target = M)
# res_M <- train_and_save(
#   csv_path = "data/processed/mortality_cov.csv",
#   target   = "M",
#   save_dir = "outputs/models",
#   n_repeats = 10, prop_tune = 0.7, min_tune_n = 3000,
#   max_ntree = 1000, n_ntree_steps = 20,
#   seed = 42, threads = 16
# )

# Example: Upgrowth model (target = dD)
# res_U <- train_and_save(
#   csv_path = "data/processed/upgrowth_cov.csv",
#   target   = "dD",
#   save_dir = "outputs/models",
#   n_repeats = 10, prop_tune = 0.7, min_tune_n = 3000,
#   max_ntree = 1000, n_ntree_steps = 20,
#   seed = 42, threads = 16
# )
