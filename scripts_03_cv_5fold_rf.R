# ============================================================
# MATRIX demographic model evaluation (5-fold CV; Random Forest)
#
# Author: Desmond S. Mensah
# Affiliation: Department of Forestry and Natural Resources, Purdue University
# Date: 2026-01-31
#
# Purpose:
#   Reusable 5-fold CV evaluation script for:
#     1) Upgrowth regression     : target = dD
#     2) Recruitment regression  : target = R
#     3) Mortality hurdle model  : target = M
#          Stage A: classify   I(M > 0)
#          Stage B: regress    M | (M > 0)
#          Combined prediction: E[M] = P(M>0) * E[M | M>0]
#
# Design notes:
#   - No hyperparameter tuning here.
#   - Hyperparameters are extracted from saved training models (WrappedModel -> ranger).
#   - Out-of-fold predictions are exported for plotting and metrics.
# ============================================================


suppressPackageStartupMessages({
  library(tidyverse)
  library(mlr)       # for CV wrapper in regression tasks (upgrowth/recruitment)
  library(ranger)
})

# ------------------------------------------------------------
# Utilities
# ------------------------------------------------------------
detect_cores_slurm <- function() {
  s <- Sys.getenv("SLURM_CPUS_PER_TASK", unset = "")
  if (nchar(s) && !is.na(suppressWarnings(as.numeric(s)))) {
    as.numeric(s)
  } else {
    parallel::detectCores()
  }
}

read_ranger_hyperparams <- function(trained_model_path) {
  stopifnot(file.exists(trained_model_path))
  pack <- readRDS(trained_model_path)
  
  stopifnot(inherits(pack, "WrappedModel"))
  stopifnot(!is.null(pack$learner.model))
  stopifnot(inherits(pack$learner.model, "ranger"))
  
  mdl <- pack$learner.model
  
  list(
    num.trees     = as.integer(mdl$num.trees),
    mtry          = as.integer(mdl$mtry),
    min.node.size = as.integer(mdl$min.node.size)
  )
}

prep_df_common <- function(df, target_var, drop_cols = c("PlotID", "Latitude", "Longitude")) {
  stopifnot(target_var %in% names(df))
  
  # factor safety (consistent with your pipeline)
  if ("SPCD"    %in% names(df)) df$SPCD    <- as.factor(df$SPCD)
  if ("PrevDGP" %in% names(df)) df$PrevDGP <- as.factor(df$PrevDGP)
  
  df %>%
    dplyr::select(-any_of(drop_cols)) %>%
    tidyr::drop_na(dplyr::all_of(target_var)) %>%
    as.data.frame()
}

write_preds <- function(out_df, out_path) {
  dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
  write.csv(out_df, out_path, row.names = FALSE)
}

# ------------------------------------------------------------
# Global settings
# ------------------------------------------------------------
SEED    <- 123
FOLDS   <- 5
THREADS <- min(10, detect_cores_slurm())


# setwd("Set working directory")


# ============================================================
#  Upgrowth and Recruitment (Regression)
# ============================================================
run_cv_regression <- function(
    data_path,
    target_var,
    trained_model_path,
    out_csv,
    scheme = "CV5",            # "CV5", "HOLD90", "SUB90"
    folds_or_iters = 5,
    seed = SEED,
    threads = THREADS
) {
  message("\n--- Regression CV: ", target_var, " ---")
  
  # Hyperparameters from trained model
  hp <- read_ranger_hyperparams(trained_model_path)
  message("Using tuned hyperparameters from: ", trained_model_path)
  message("  num.trees     = ", hp$num.trees)
  message("  mtry          = ", hp$mtry)
  message("  min.node.size = ", hp$min.node.size)
  
  # Load + prep
  df_raw <- read.csv(data_path)
  df_mod <- prep_df_common(df_raw, target_var = target_var)
  
  set.seed(seed)
  task <- makeRegrTask(data = df_mod, target = target_var)
  
  lrn <- makeLearner(
    "regr.ranger",
    num.trees     = hp$num.trees,
    mtry          = hp$mtry,
    min.node.size = hp$min.node.size,
    num.threads   = threads
  )
  
  desc <- switch(
    scheme,
    "CV5"    = makeResampleDesc("CV", iters = folds_or_iters),
    "HOLD90" = makeResampleDesc("Holdout", split = 0.90),
    "SUB90"  = makeResampleDesc("Subsample", iters = folds_or_iters, split = 0.90),
    stop("Unknown scheme. Use 'CV5', 'HOLD90', or 'SUB90'.")
  )
  
  rin <- makeResampleInstance(desc, task = task)
  
  cvres <- resample(
    lrn, task, rin,
    measures  = list(rmse, rsq),
    show.info = FALSE,
    models    = FALSE
  )
  
  print(cvres$aggr)
  
  # Out-of-fold predictions
  pred_cv <- getRRPredictions(cvres)
  out_df <- data.frame(
    observed  = pred_cv$data$truth,
    predicted = pred_cv$data$response
  )
  out_df$resid <- out_df$observed - out_df$predicted
  
  write_preds(out_df, out_csv)
  message("Saved OOF predictions: ", out_csv)
  
  invisible(out_df)
}

# ============================================================
# 1) Upgrowth user inputs (Regression): target = dD
# ============================================================
UP_DATA  <- "data/processed/upgrowth_cov.csv"
UP_TGT   <- "dD"
UP_MODEL <- "models/model_dD_ranger.rds"
UP_OUT   <- paste0("cv_preds_", UP_TGT, "_CV5.csv")

up_oof <- run_cv_regression(
  data_path           = UP_DATA,
  target_var          = UP_TGT,
  trained_model_path  = UP_MODEL,
  out_csv             = UP_OUT,
  scheme              = "CV5",
  folds_or_iters      = FOLDS
)


# ============================================================
# 2) Recruitment (Regression): target = R
# ============================================================

REC_DATA  <- "data/processed/recruitment_cov.csv"
REC_TGT   <- "R"
REC_MODEL <- "models/model_R_ranger.rds"
REC_OUT   <- paste0("cv_preds_", REC_TGT, "_CV5.csv")

rec_oof <- run_cv_regression(
  data_path           = REC_DATA,
  target_var          = REC_TGT,
  trained_model_path  = REC_MODEL,
  out_csv             = REC_OUT,
  scheme              = "CV5",
  folds_or_iters      = FOLDS
)



# ============================================================
# 3) Mortality (Hurdle): target = M
#    Matched-fold 5-fold CV with two-stage RF
# ============================================================
run_cv_mortality_hurdle <- function(
    data_path,
    trained_model_path,
    out_csv,
    folds = FOLDS,
    seed = SEED,
    threads = THREADS,
    drop_cols = c("PlotID", "Latitude", "Longitude")
) {
  message("\n--- Mortality hurdle CV: M ---")
  
  hp <- read_ranger_hyperparams(trained_model_path)
  message("Using tuned hyperparameters from: ", trained_model_path)
  message("  num.trees     = ", hp$num.trees)
  message("  mtry          = ", hp$mtry)
  message("  min.node.size = ", hp$min.node.size)
  
  # Load + prep
  df_raw <- read.csv(data_path)
  
  if ("SPCD"    %in% names(df_raw)) df_raw$SPCD    <- as.factor(df_raw$SPCD)
  if ("PrevDGP" %in% names(df_raw)) df_raw$PrevDGP <- as.factor(df_raw$PrevDGP)
  
  df_mod <- df_raw %>%
    dplyr::select(-any_of(drop_cols)) %>%
    tidyr::drop_na(M) %>%
    as.data.frame()
  
  # Classification target (stable factor levels)
  df_mod$M_pos <- factor(ifelse(df_mod$M > 0, "pos", "zero"), levels = c("zero", "pos"))
  
  # Make folds once on full data
  set.seed(seed)
  fold_id <- sample(rep(1:folds, length.out = nrow(df_mod)))
  
  # Storage for out-of-fold predictions
  m_hat_all  <- rep(NA_real_, nrow(df_mod))  # E[M] = p_pos * m_cond
  p_pos_all  <- rep(NA_real_, nrow(df_mod))  # P(M>0)
  m_cond_all <- rep(0, nrow(df_mod))         # E[M|M>0], 0 by default
  
  for (k in 1:folds) {
    idx_te <- which(fold_id == k)
    idx_tr <- which(fold_id != k)
    
    tr <- df_mod[idx_tr, , drop = FALSE]
    te <- df_mod[idx_te, , drop = FALSE]
    
    # -------------------------
    # Stage A: Classify M>0
    # -------------------------
    rf_pos <- ranger(
      dependent.variable.name = "M_pos",
      data        = tr %>% dplyr::select(-M),  # keep M_pos + predictors
      probability = TRUE,
      num.trees     = hp$num.trees,
      mtry          = hp$mtry,
      min.node.size = hp$min.node.size,
      num.threads   = threads
    )
    
    predA <- predict(rf_pos, data = te %>% dplyr::select(-M))$predictions
    
    # Robust extraction of prob("pos")
    if (is.matrix(predA) || is.data.frame(predA)) {
      if (!is.null(colnames(predA)) && "pos" %in% colnames(predA)) {
        p_te <- predA[, "pos"]
      } else {
        p_te <- predA[, 2]
      }
    } else {
      p_te <- as.numeric(predA)
    }
    
    p_pos_all[idx_te] <- p_te
    
    # -------------------------
    # Stage B: Regress M | M>0
    # -------------------------
    tr_pos <- tr[tr$M > 0, , drop = FALSE]
    te_pos <- te[te$M > 0, , drop = FALSE]
    
    if (nrow(te_pos) > 0) {
      if (nrow(tr_pos) < 20) {
        m_te_pos_hat <- rep(mean(tr$M[tr$M > 0]), nrow(te_pos))
      } else {
        rf_reg <- ranger(
          dependent.variable.name = "M",
          data         = tr_pos %>% dplyr::select(-M_pos),
          num.trees     = hp$num.trees,
          mtry          = hp$mtry,
          min.node.size = hp$min.node.size,
          num.threads   = threads
        )
        
        m_te_pos_hat <- predict(rf_reg, data = te_pos %>% dplyr::select(-M_pos))$predictions
      }
      
      idx_te_pos_global <- idx_te[te$M > 0]
      m_cond_all[idx_te_pos_global] <- m_te_pos_hat
    }
    
    # Combined hurdle prediction for test fold
    m_hat_all[idx_te] <- p_te * m_cond_all[idx_te]
  }
  
  # Metrics (OOF)
  obs <- df_mod$M
  rmse_all <- sqrt(mean((obs - m_hat_all)^2))
  r2_all   <- 1 - sum((obs - m_hat_all)^2) / sum((obs - mean(obs))^2)
  
  cat(sprintf("Matched-fold hurdle CV: RMSE = %.5f | R² = %.5f\n", rmse_all, r2_all))
  
  out_df <- data.frame(
    observed  = obs,
    predicted = m_hat_all,
    p_pos     = p_pos_all,
    m_cond    = m_cond_all
  )
  
  write_preds(out_df, out_csv)
  message("Saved hurdle OOF predictions: ", out_csv)
  
  invisible(out_df)
}

# ============================================================
# 3) Mortality: target = M
# ============================================================
MORT_DATA  <- "data/processed/mortality_cov.csv"
MORT_TGT <- "M"
MORT_MODEL <- "models/model_M_ranger.rds"
MORT_OUT <- paste0("cv_preds_", MORT_TGT, "_CV5.csv")


mort_oof <- run_cv_mortality_hurdle(
  data_path          = MORT_DATA,
  trained_model_path = MORT_MODEL,
  out_csv            = MORT_OUT
)


