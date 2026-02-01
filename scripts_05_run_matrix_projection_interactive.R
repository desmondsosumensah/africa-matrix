###############################################################################
# Africa MATRIX: Long-Term Forest Dynamics Simulation (Interactive Driver)
#
# Author: Desmond Sosu Mensah
# Affiliation: Department of Forestry and Natural Resources, Purdue University
# Contact: desmondsosumensah@gmail.com
#
# Year: 2025
# Version: 1.0
#
# Description:
# This script executes long-term (2010–2100) forest dynamics simulations using
# the Africa MATRIX framework. Simulations may be conducted under a constant
# climate baseline or user-selected climate change scenarios, including
# SSP1–2.6 (ssp126) and SSP5–8.5 (ssp585).
#
# The script is designed for interactive execution within R and does not
# require command-line arguments or batch submission scripts. Users specify
# the desired climate scenario and input data paths in the configuration
# section prior to execution.
#
# Intended use:
# Reproducible forest projection analyses to evaluate changes in stand
# structure and demographic processes under alternative climate trajectories.
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ranger)
  library(dplyr)
  library(doParallel)
  library(foreach)
  library(mlr)   
})


# =============================================================================
# USER SETTINGS (edit these only)
# =============================================================================

# Choose scenario: "constant", "ssp126", or "ssp585"
SCENARIO <- "ssp585"

# Choose how to run:
# - "sequential_append" is safest (low memory; slower)
# - "parallel_in_memory" is faster but can OOM for big chunks
RUN_MODE <- "sequential_append"

# Number of cores (used only if RUN_MODE == "parallel_in_memory")
CORES <- 10

# Which chunk(s) to run
# Option A: single chunk file or full data
CHUNK_FILES <- c("plotsT1_biome_ohe.csv") 


# Paths
MODEL_DIR     <- "data/processed/model directory"
CLIM_DATA_DIR <- "data/processed/climate directory"
DATA_DIR      <- "data/processed/plot data directory"

SUMMARY_ROOT  <- "outputs/proj_summaries"
WIDE_ROOT     <- "outputs/proj_wide"

DFFINAL_PATH  <- "data/processed/dffinal_Africa.csv"
STATIC_COV_CSV <- file.path(CLIM_DATA_DIR, "Climate_data_constant.csv")

# Climate RDS paths (only used if SCENARIO != "constant")
CLIMATE_RDS <- list(
  ssp126 = file.path(CLIM_DATA_DIR, "Climate_data_ssp126.rds"),
  ssp585 = file.path(CLIM_DATA_DIR, "Climate_data_ssp585.rds")
)

# =============================================================================
# VALIDATION
# =============================================================================
SCENARIO <- tolower(SCENARIO)
RUN_MODE <- tolower(RUN_MODE)

stopifnot(SCENARIO %in% c("constant", "ssp126", "ssp585"))
stopifnot(RUN_MODE %in% c("sequential_append", "parallel_in_memory"))

summary_dir <- file.path(SUMMARY_ROOT, SCENARIO)
output_dir  <- file.path(WIDE_ROOT,  SCENARIO)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir,  recursive = TRUE, showWarnings = FALSE)

if (SCENARIO != "constant" && !file.exists(CLIMATE_RDS[[SCENARIO]])) {
  stop("Climate RDS not found for scenario: ", SCENARIO, "\nExpected: ", CLIMATE_RDS[[SCENARIO]])
}

# =============================================================================
# Helper: summarize per plot-year
# =============================================================================
summarize_predictions <- function(df) {
  df %>%
    group_by(PlotID, Year) %>%
    summarise(
      mean_B = mean(B, na.rm = TRUE),
      mean_N = mean(N, na.rm = TRUE),
      mean_Hd = mean(Hd, na.rm = TRUE),
      mean_Hs = mean(Hs, na.rm = TRUE),
      mean_Shannon_DGP  = mean(Shannon_DGP,  na.rm = TRUE),
      mean_Simpson_DGP  = mean(Simpson_DGP,  na.rm = TRUE),
      mean_Shannon_SPCD = mean(Shannon_SPCD, na.rm = TRUE),
      mean_Simpson_SPCD = mean(Simpson_SPCD, na.rm = TRUE),
      net_gain_BA  = first(net_gain_BA),
      net_rec_BA   = first(net_rec_BA),
      net_loss_BA  = first(net_loss_BA),
      total_net_BA = first(total_net_BA),
      .groups = "drop"
    )
}

# =============================================================================
# Load RF models (OHE versions with $features slot)
# =============================================================================
m <- readRDS(file.path(MODEL_DIR, "model_M_ranger.rds"))
u <- readRDS(file.path(MODEL_DIR, "model_dD_ranger.rds"))
r <- readRDS(file.path(MODEL_DIR, "model_R_ranger.rds"))


required_m_vars <- m$features
required_u_vars <- u$features
required_r_vars <- r$features

predict_response <- function(model, newdata) {
  # Always use base predict() (works with S3 methods registered by packages)
  p <- predict(model, newdata = newdata)
  
  # Case 1: mlr WrappedModel usually returns a Prediction object with $data$response
  if (!is.null(p$data) && "response" %in% names(p$data)) {
    return(p$data$response)
  }
  
  # Case 2: some mlr prediction objects store it differently
  if (!is.null(p$pred) && !is.null(p$pred$response)) {
    return(p$pred$response)
  }
  
  # Case 3: ranger::predict returns a list with $predictions
  if (!is.null(p$predictions)) {
    return(p$predictions)
  }
  
  # Case 4: sometimes predict returns the numeric vector directly
  if (is.numeric(p)) {
    return(p)
  }
  
  stop(
    "Could not extract predictions. Model class: ", paste(class(model), collapse = ", "),
    "\nPrediction object class: ", paste(class(p), collapse = ", "),
    "\nNames(prediction): ", paste(names(p), collapse = ", ")
  )
}


# =============================================================================
# Load static covariates (one row per PlotID)
# =============================================================================
clim_static <- read.csv(STATIC_COV_CSV)
clim_static[is.na(clim_static)] <- 0

clim_static <- clim_static %>%
  group_by(PlotID) %>%
  summarise(across(everything(), ~ .x[1]), .groups = "drop")

# =============================================================================
# Load DBH lookup from dffinal (global + DRC fallback)
# =============================================================================
dffinal <- read.csv(DFFINAL_PATH)

dbh_mean_all <- dffinal %>%
  group_by(DGP) %>%
  summarise(DBH = mean(DBH, na.rm = TRUE), .groups = "drop")

dbh_mean_drc <- dffinal %>%
  filter(grepl("DRC", PlotID)) %>%
  group_by(DGP) %>%
  summarise(DBH = mean(DBH, na.rm = TRUE), .groups = "drop")

ref <- tibble(DGP = 1:20) %>%
  left_join(dbh_mean_drc %>% rename(DBH_drc = DBH), by = "DGP") %>%
  left_join(dbh_mean_all %>% rename(DBH_all = DBH), by = "DGP") %>%
  mutate(DBH = coalesce(DBH_drc, DBH_all))

all_dbh_vec <- ref$DBH_all
drc_dbh_vec <- ref$DBH

# =============================================================================
# Load climate time series if scenario is SSP
# =============================================================================
Climate_data <- NULL
if (SCENARIO != "constant") {
  Climate_data <- readRDS(CLIMATE_RDS[[SCENARIO]])
  Climate_data[is.na(Climate_data)] <- 0
}

# =============================================================================
# Inner function: simulate one plot
# =============================================================================
project_plot <- function(plt_vec, scenario, Climate_data, required_m_vars, required_u_vars, required_r_vars,
                         m, u, r, all_dbh_vec, drc_dbh_vec) {
  
  s_cols <- grep("^S\\d{2}_D\\d{2}$", names(plt_vec), value = TRUE)
  if (length(s_cols) == 0) {
    warning(sprintf("Skipping PlotID=%s: no Sxx_Dyy columns found.", as.character(plt_vec$PlotID[1])))
    return(list(long = tibble(), wide = tibble()))
  }
  
  DBH <- all_dbh_vec
  if (grepl("DRC", plt_vec$PlotID[1])) DBH <- drc_dbh_vec
  
  pred_vec <- plt_vec %>%
    pivot_longer(cols = all_of(s_cols), names_to = "S_D", values_to = "TPH") %>%
    mutate(
      SPCD    = as.factor(as.numeric(substr(S_D, 2, 3))),
      DGP     = as.numeric(substr(S_D, 6, 7)),
      PrevDGP = DGP,
      PrevDBH = DBH[DGP]
    ) %>%
    group_by(PlotID) %>%
    mutate(
      PrevB = sum((TPH * (DBH[DGP]^2 / 40000) * pi), na.rm = TRUE),
      PrevN = sum(TPH, na.rm = TRUE),
      Hs    = n_distinct(SPCD[TPH > 0]),
      Hd    = n_distinct(DGP[TPH > 0])
    ) %>%
    ungroup()
  
  present_tbl <- pred_vec %>% group_by(SPCD) %>% summarise(present = any(TPH > 0), .groups = "drop")
  pred_vec <- pred_vec %>% left_join(present_tbl, by = "SPCD")
  
  # initial diversity
  diversity_dgp <- pred_vec %>%
    group_by(PlotID, DGP) %>%
    summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
    group_by(PlotID) %>%
    mutate(p = TPH_sum / sum(TPH_sum),
           Shannon_DGP = -sum(p * log(p), na.rm = TRUE),
           Simpson_DGP = sum(p^2, na.rm = TRUE)) %>%
    select(PlotID, Shannon_DGP, Simpson_DGP) %>%
    distinct()
  
  diversity_spcd <- pred_vec %>%
    group_by(PlotID, SPCD) %>%
    summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
    group_by(PlotID) %>%
    mutate(p = TPH_sum / sum(TPH_sum),
           Shannon_SPCD = -sum(p * log(p), na.rm = TRUE),
           Simpson_SPCD = sum(p^2, na.rm = TRUE)) %>%
    select(PlotID, Shannon_SPCD, Simpson_SPCD) %>%
    distinct()
  
  pred_vec <- pred_vec %>%
    left_join(diversity_dgp, by = "PlotID") %>%
    left_join(diversity_spcd, by = "PlotID")
  
  # required vars check
  miss_m <- setdiff(required_m_vars, names(pred_vec))
  miss_u <- setdiff(required_u_vars, names(pred_vec))
  miss_r <- setdiff(required_r_vars, names(pred_vec))
  if (length(miss_m) > 0) stop("Missing vars for mortality model: ", paste(miss_m, collapse = ", "))
  if (length(miss_u) > 0) stop("Missing vars for upgrowth model: ", paste(miss_u, collapse = ", "))
  if (length(miss_r) > 0) stop("Missing vars for recruitment model: ", paste(miss_r, collapse = ", "))
  
  pred_vec <- pred_vec %>% select(-matches("^C([1-9]|1[0-9])$"), -any_of(c("C20", "C21")))
  
  results_long <- list()
  results_wide <- list()
  
  for (year in 2010:2100) {
    
    if (scenario != "constant") {
      current_climate <- Climate_data %>%
        filter(PlotID == pred_vec$PlotID[1], Year == year) %>%
        select(-Year)
      pred_vec <- pred_vec %>% left_join(current_climate, by = "PlotID")
    }
    
    pred_vec <- pred_vec %>%
      mutate(
        mort    = predict_response(m, pred_vec[, required_m_vars, drop = FALSE]),
        up      = predict_response(u, pred_vec[, required_u_vars, drop = FALSE]) / 5,
        rec_raw = predict_response(r, pred_vec[, required_r_vars, drop = FALSE]),
        rec     = ifelse(DGP == 1 & present, pmax(rec_raw, 0), 0),
        up      = ifelse(DGP >= 20 | up < 0, 0, up),
        TPH_1   = TPH,
        stasis  = TPH * (1 - mort - up)
      ) %>%
      group_by(SPCD) %>%
      mutate(added = ifelse(DGP == 1, rec, lag(up * TPH, order_by = DGP))) %>%
      ungroup() %>%
      replace(is.na(.), 0) %>%
      group_by(SPCD) %>%
      mutate(up_vec = ifelse(DGP == 1, 0, lag(TPH_1 * up, order_by = DGP))) %>%
      ungroup() %>%
      replace(is.na(.), 0)
    
    pred_vec <- pred_vec %>% select(-matches("^C([1-9]|1[0-9])$"), -any_of(c("C20", "C21")))
    
    ba_per_tree <- (pi * (DBH[pred_vec$DGP]^2)) / 40000
    
    B_prev <- sum(pred_vec$TPH_1 * ba_per_tree, na.rm = TRUE)
    M_BA   <- sum(pred_vec$TPH_1 * pred_vec$mort * ba_per_tree, na.rm = TRUE)
    R_BA   <- sum(ifelse(pred_vec$DGP == 1, pred_vec$rec * ba_per_tree, 0), na.rm = TRUE)
    
    pred_vec <- pred_vec %>%
      mutate(
        TPH = stasis + added,
        Hs  = n_distinct(SPCD[TPH > 0]),
        Hd  = n_distinct(DGP[TPH > 0]),
        PrevB = sum((TPH * (DBH[DGP]^2 / 40000) * pi), na.rm = TRUE),
        PrevN = sum(TPH)
      ) %>%
      mutate(
        rec_BA  = ifelse(DGP == 1, rec * (pi * (DBH[DGP]^2) / 40000), 0),
        up_BA   = ifelse(DGP > 1, (up_vec - TPH_1 * up) * (pi * (DBH[DGP]^2) / 40000), 0),
        mort_BA = TPH_1 * mort * (pi * (DBH[DGP]^2) / 40000)
      )
    
    # diversity update
    diversity_dgp <- pred_vec %>%
      group_by(PlotID, DGP) %>%
      summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
      group_by(PlotID) %>%
      mutate(p = TPH_sum / sum(TPH_sum),
             Shannon_DGP = -sum(p * log(p), na.rm = TRUE),
             Simpson_DGP = sum(p^2, na.rm = TRUE)) %>%
      select(PlotID, Shannon_DGP, Simpson_DGP) %>%
      distinct()
    
    diversity_spcd <- pred_vec %>%
      group_by(PlotID, SPCD) %>%
      summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
      group_by(PlotID) %>%
      mutate(p = TPH_sum / sum(TPH_sum),
             Shannon_SPCD = -sum(p * log(p), na.rm = TRUE),
             Simpson_SPCD = sum(p^2, na.rm = TRUE)) %>%
      select(PlotID, Shannon_SPCD, Simpson_SPCD) %>%
      distinct()
    
    pred_vec <- pred_vec %>%
      select(-any_of(c("Shannon_DGP","Simpson_DGP","Shannon_SPCD","Simpson_SPCD"))) %>%
      left_join(diversity_dgp, by = "PlotID") %>%
      left_join(diversity_spcd, by = "PlotID")
    
    B_end <- sum(pred_vec$TPH * ba_per_tree, na.rm = TRUE)
    Delta_B <- B_end - B_prev
    G_BA    <- Delta_B - R_BA + M_BA
    
    pred_vec <- pred_vec %>%
      mutate(net_gain_BA = G_BA, net_rec_BA = R_BA, net_loss_BA = M_BA, total_net_BA = Delta_B)
    
    results_long[[as.character(year)]] <- pred_vec %>%
      select(
        PlotID, PrevB, PrevN, DGP, SPCD, TPH,
        rec_BA, up_BA, mort_BA,
        Hd, Hs, Shannon_DGP, Simpson_DGP, Shannon_SPCD, Simpson_SPCD,
        net_gain_BA, net_rec_BA, net_loss_BA, total_net_BA
      ) %>%
      rename(B = PrevB, N = PrevN) %>%
      mutate(Year = year)
    
    results_wide[[as.character(year)]] <- pred_vec %>%
      mutate(Year = year) %>%
      select(
        PlotID, Year, PrevB, PrevN,
        Shannon_DGP, Simpson_DGP, Shannon_SPCD, Simpson_SPCD,
        S_D, TPH
      )
  }
  
  df_long <- bind_rows(results_long)
  
  df_wide <- bind_rows(results_wide) %>%
    rename(B = PrevB, N = PrevN) %>%
    tidyr::pivot_wider(
      id_cols = c(PlotID, Year, B, N, Shannon_DGP, Simpson_DGP, Shannon_SPCD, Simpson_SPCD),
      names_from = S_D,
      values_from = TPH
    )
  
  list(long = df_long, wide = df_wide)
}

# =============================================================================
# Run one chunk
# =============================================================================
run_one_chunk <- function(chunk_name) {
  
  message("\n==============================")
  message("Running chunk: ", chunk_name)
  message("==============================")
  
  data_file <- file.path(DATA_DIR, chunk_name)
  t1_all <- read.csv(data_file)
  t1_all[is.na(t1_all)] <- 0
  
  t1_all_with_static <- t1_all %>% left_join(clim_static, by = "PlotID")
  
  chunk_id <- tools::file_path_sans_ext(chunk_name)
  summary_file <- file.path(summary_dir, paste0("summary_", chunk_id, "_", SCENARIO, ".csv"))
  wide_file    <- file.path(output_dir,  paste0(chunk_id, "_wide_",   SCENARIO, ".csv"))
  
  if (file.exists(summary_file)) file.remove(summary_file)
  if (file.exists(wide_file))    file.remove(wide_file)
  
  if (RUN_MODE == "parallel_in_memory") {
    
    cl <- makeCluster(CORES, type = "FORK")
    registerDoParallel(cl)
    
    all_results <- foreach(
      i = seq_len(nrow(t1_all_with_static)),
      .packages = c("dplyr","tidyverse","ranger","mlr"),
      .export   = c("project_plot","predict_response","summarize_predictions")
    ) %dopar% {
      project_plot(t1_all_with_static[i, , drop = FALSE],
                   scenario = SCENARIO,
                   Climate_data = Climate_data,
                   required_m_vars = required_m_vars,
                   required_u_vars = required_u_vars,
                   required_r_vars = required_r_vars,
                   m = m, u = u, r = r,
                   all_dbh_vec = all_dbh_vec,
                   drc_dbh_vec = drc_dbh_vec)
    }
    
    stopCluster(cl)
    
    all_long <- bind_rows(lapply(all_results, `[[`, "long"))
    all_wide <- bind_rows(lapply(all_results, `[[`, "wide"))
    all_summaries <- summarize_predictions(all_long)
    
    write.csv(all_summaries, summary_file, row.names = FALSE)
    write.csv(all_wide,      wide_file,    row.names = FALSE)
    
  } else {
    
    first_sum  <- TRUE
    first_wide <- TRUE
    
    for (i in seq_len(nrow(t1_all_with_static))) {
      
      if (i %% 10 == 0) message("...plot ", i, " / ", nrow(t1_all_with_static))
      
      res_i <- project_plot(t1_all_with_static[i, , drop = FALSE],
                            scenario = SCENARIO,
                            Climate_data = Climate_data,
                            required_m_vars = required_m_vars,
                            required_u_vars = required_u_vars,
                            required_r_vars = required_r_vars,
                            m = m, u = u, r = r,
                            all_dbh_vec = all_dbh_vec,
                            drc_dbh_vec = drc_dbh_vec)
      
      if (!is.null(res_i$long) && nrow(res_i$long) > 0) {
        summ_i <- summarize_predictions(res_i$long)
        utils::write.table(summ_i, file = summary_file, sep = ",",
                           row.names = FALSE, col.names = first_sum,
                           append = !first_sum)
        first_sum <- FALSE
      }
      
      if (!is.null(res_i$wide) && nrow(res_i$wide) > 0) {
        utils::write.table(res_i$wide, file = wide_file, sep = ",",
                           row.names = FALSE, col.names = first_wide,
                           append = !first_wide)
        first_wide <- FALSE
      }
      
      rm(res_i)
      gc()
    }
  }
  
  message("✅ Saved summary: ", summary_file)
  message("✅ Saved wide:    ", wide_file)
  
  invisible(list(summary = summary_file, wide = wide_file))
}

# =============================================================================
# Run all requested chunks
# =============================================================================
results <- lapply(CHUNK_FILES, run_one_chunk)

message("\nAll done ✅")
