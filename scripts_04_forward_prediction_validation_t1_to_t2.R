# ============================================================
# MATRIX cross-sample validation show-case script (Inventory 1 -> Inventory 2)
#
# Author: Desmond Sosu Mensah
# Affiliation: Department of Forestry and Natural Resources, Purdue University
# Contact: desmondsosumensah@gmail.com
#
# Year: 2025
# Version: 1.0
#
#
# Purpose:
#   Project each plot forward for dYR years using three trained models:
#     - Mortality model (M)
#     - Upgrowth model (dD)
#     - Recruitment model (R)
#
# Inputs:
#   - model_M_ranger.rds
#   - model_dD_ranger.rds
#   - model_R_ranger.rds
#   - plotT1_cov.csv          (Inventory 1 + covariates + Sxx_Dxx + dYR)
#   - plotsT2_biome_ohe.csv   (Inventory 2 truth for B, N comparisons)
#   - dffinal_Africa.csv      (for mean DBH by DGP; global + DRC fallback)
#
# Outputs:
#   - all_predictions.csv         (plot-level final predicted state + truth B/N)
#   - component_predictions.csv   (yearly component tracker: mort/up/rec by S_D)
#
# ============================================================

# -----------------------------
# Packages 
# -----------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(ranger)
  library(stats)
  library(doParallel)
  library(foreach)
  library(mlr)
})

# -----------------------------
# Load models 
# -----------------------------
m <- readRDS("models/model_M_ranger.rds")
u <- readRDS("models/model_dD_ranger.rds")
r <- readRDS("models/model_R_ranger.rds")


# -----------------------------
# Load data 
# -----------------------------
t1_all <- read.csv("data/processed/plotT1_cov.csv", stringsAsFactors = FALSE) %>%
  mutate(PlotID = as.character(PlotID)) 

# my_id <- "AF_DRC_1_P17"
# t1_all <- t1_all %>% filter(PlotID == my_id)

t2_all <- read.csv("data/processed/plotsT2_biome_ohe.csv", stringsAsFactors = FALSE)


# -----------------------------
# Global mean DBH by class 
# -----------------------------
dffinal <- read.csv("data/processed/dffinal_Africa.csv")

# Global mean DBH by class
dbh_mean_all <- dffinal %>%
  group_by(DGP) %>%
  summarise(DBH = mean(DBH, na.rm = TRUE), .groups = "drop")

# Congo mean DBH by class
dbh_mean_drc <- dffinal %>%
  filter(grepl("DRC", PlotID)) %>%
  group_by(DGP) %>%
  summarise(DBH = mean(DBH, na.rm = TRUE), .groups = "drop")

# Make clean 1..20 vectors
ref <- tibble(DGP = 1:20) %>%
  left_join(dbh_mean_drc %>% rename(DBH_drc = DBH), by = "DGP") %>%
  left_join(dbh_mean_all %>% rename(DBH_all = DBH), by = "DGP") %>%
  mutate(DBH = coalesce(DBH_drc, DBH_all))

all_dbh_vec <- ref$DBH_all
drc_dbh_vec <- ref$DBH


# ============================================================
# Core function 
# ============================================================
project_plot <- function(plt_vec) {
  DBH <- all_dbh_vec
  if (grepl("DRC", plt_vec$PlotID[1])) {
    DBH <- drc_dbh_vec
  }
  
  pred_vec <- plt_vec %>%
    pivot_longer(cols = matches("^S\\d{2}_D\\d{2}$"), names_to = "S_D", values_to = "TPH") %>%
    mutate(
      SPCD = as.factor(as.numeric(substr(S_D, 2, 3))),
      DGP = as.numeric(substr(S_D, 6, 7)),
      PrevDGP = factor(DGP),
      PrevDBH = DBH[DGP]
    ) %>%
    group_by(PlotID) %>%
    mutate(
      PrevB = sum((TPH * (DBH[DGP]^2 / 40000) * pi), na.rm = TRUE),
      PrevN = sum(TPH, na.rm = TRUE),
      Hs = (n_distinct(SPCD[TPH > 0])),
      Hd = (n_distinct(DGP[TPH > 0]))
    ) %>%
    ungroup()
  
  # presence table
  present_tbl <- pred_vec %>%
    group_by(SPCD) %>%
    summarise(present = any(TPH > 0), .groups = "drop")
  
  pred_vec <- pred_vec %>% left_join(present_tbl, by = "SPCD")
  
  # === Initial diversity calculation ===
  diversity_dgp <- pred_vec %>%
    group_by(PlotID, DGP) %>%
    summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
    group_by(PlotID) %>%
    mutate(
      p = TPH_sum / sum(TPH_sum),
      Shannon_DGP = -sum(p * log(p), na.rm = TRUE),
      Simpson_DGP = sum(p^2, na.rm = TRUE)
    ) %>%
    select(PlotID, Shannon_DGP, Simpson_DGP) %>%
    distinct(PlotID, .keep_all = TRUE)
  
  diversity_spcd <- pred_vec %>%
    group_by(PlotID, SPCD) %>%
    summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
    group_by(PlotID) %>%
    mutate(
      p = TPH_sum / sum(TPH_sum),
      Shannon_SPCD = -sum(p * log(p), na.rm = TRUE),
      Simpson_SPCD = sum(p^2, na.rm = TRUE)
    ) %>%
    select(PlotID, Shannon_SPCD, Simpson_SPCD) %>%
    distinct(PlotID, .keep_all = TRUE)
  
  pred_vec <- pred_vec %>%
    left_join(diversity_dgp, by = "PlotID", suffix = c("", "_diversity")) %>%
    left_join(diversity_spcd, by = "PlotID", suffix = c("", "_diversity"))
  
  pred_vec <- pred_vec[, !duplicated(colnames(pred_vec))]
  
  # local tracker (parallel-safe)
  component_tracker <- tibble()
  
  for (i in 1:trunc(plt_vec[['dYR']])) {
    # validate model vars
    required_m_vars <- m$features
    required_u_vars <- u$features
    required_r_vars <- r$features
    
    
    if (!"DGP" %in% colnames(pred_vec)) {
      stop("DGP column is missing from pred_vec. Available columns: ", paste(colnames(pred_vec), collapse = ", "))
    }
    
    missing_m_vars <- setdiff(required_m_vars, names(pred_vec))
    missing_u_vars <- setdiff(required_u_vars, names(pred_vec))
    missing_r_vars <- setdiff(required_r_vars, names(pred_vec))
    
    if (length(missing_m_vars) > 0) stop("❌ Missing variables for mortality model: ", paste(missing_m_vars, collapse = ", "))
    if (length(missing_u_vars) > 0) stop("❌ Missing variables for upgrowth model: ", paste(missing_u_vars, collapse = ", "))
    if (length(missing_r_vars) > 0) stop("❌ Missing variables for recruitment model: ", paste(missing_r_vars, collapse = ", "))
    
    pred_vec <- pred_vec %>%
      mutate(
        mort    = predict(m, newdata = pred_vec[, required_m_vars, drop = FALSE])$data$response,
        up      = predict(u, newdata = pred_vec[, required_u_vars, drop = FALSE])$data$response / 5,
        rec_raw = predict(r, newdata = pred_vec[, required_r_vars, drop = FALSE])$data$response,
        rec     = ifelse(DGP == 1 & present, pmax(rec_raw, 0), 0),
        up      = ifelse(DGP >= 20 | up < 0, 0, up),
        mort    = pmin(mort, 1),
        up      = pmax(pmin(up, 1 - mort), 0),
        TPH_1   = TPH,
        stasis  = TPH * (1 - mort - up)
      ) %>%
      
      group_by(SPCD) %>%
      mutate(added = ifelse(DGP == 1, rec, lag(up * TPH_1, order_by = DGP))) %>%
      ungroup() %>%
      replace(is.na(.), 0) %>%
      mutate(
        TPH = stasis + added,
        Hs = (n_distinct(SPCD[TPH > 0])),
        Hd = (n_distinct(DGP[TPH > 0])),
        PrevB = sum((TPH * (DBH[DGP]^2 / 40000) * pi), na.rm = TRUE),
        PrevN = sum(TPH)
      )
    
    # append snapshot locally
    component_tracker <- bind_rows(
      component_tracker,
      pred_vec %>%
        select(PlotID, S_D, TPH, mort, up, rec) %>%
        mutate(Year = i)
    )
    
    # recompute diversity
    diversity_dgp <- pred_vec %>%
      group_by(PlotID, DGP) %>%
      summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
      group_by(PlotID) %>%
      mutate(
        p = TPH_sum / sum(TPH_sum),
        Shannon_DGP = -sum(p * log(p), na.rm = TRUE),
        Simpson_DGP = sum(p^2, na.rm = TRUE)
      ) %>%
      select(PlotID, Shannon_DGP, Simpson_DGP) %>%
      distinct(PlotID, .keep_all = TRUE)
    
    diversity_spcd <- pred_vec %>%
      group_by(PlotID, SPCD) %>%
      summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
      group_by(PlotID) %>%
      mutate(
        p = TPH_sum / sum(TPH_sum),
        Shannon_SPCD = -sum(p * log(p), na.rm = TRUE),
        Simpson_SPCD = sum(p^2, na.rm = TRUE)
      ) %>%
      select(PlotID, Shannon_SPCD, Simpson_SPCD) %>%
      distinct(PlotID, .keep_all = TRUE)
    
    pred_vec <- pred_vec %>%
      select(-any_of(c("Shannon_DGP", "Simpson_DGP", "Shannon_SPCD", "Simpson_SPCD"))) %>%
      left_join(diversity_dgp, by = "PlotID") %>%
      left_join(diversity_spcd, by = "PlotID")
  }
  
  # Final reshape (wide)
  pred_wide <- pred_vec %>%
    select(PlotID, dYR, PrevB, PrevN,
           Shannon_DGP, Simpson_DGP, Shannon_SPCD, Simpson_SPCD,
           S_D, TPH) %>%
    rename(B = PrevB, N = PrevN) %>%
    pivot_wider(names_from = S_D, values_from = TPH)
  
  # Return both outputs for parallel-safe collection
  list(pred = pred_wide, comp = component_tracker)
}

# =========================
# Main execution block
# =========================
{
  start_time <- Sys.time()
  
  # Prepare data
  t1 <- t1_all
  t2 <- t2_all %>% filter(PlotID %in% t1_all$PlotID)
  
  # # Clean old files
  # if (file.exists('all_predictions.csv')) file.remove('all_predictions.csv')
  # if (file.exists('component_predictions.csv')) file.remove('component_predictions.csv')
  
  # ---- Parallel setup ----
  cores <- 30
  cl <- makeCluster(cores)
  on.exit(stopCluster(cl), add = TRUE)
  
  # Ensure workers have packages + objects
  clusterEvalQ(cl, {
    library(tidyverse)
    library(ranger)
    library(mlr)         
  })
  
  clusterExport(
    cl,
    varlist = c("project_plot", "all_dbh_vec", "drc_dbh_vec", "m", "u", "r"),
    envir = environment()
  )
  
  registerDoParallel(cl)
  
  # ---- Parallel loop over plots ----
  predictions_list <- foreach(i = seq_len(nrow(t1)),
                              .packages = c("tidyverse","ranger","mlr"),  # <-- add "mlr"
                              .export = c("project_plot")) %dopar% {
                                project_plot(t1[i, ])
                              }
  
  stopCluster(cl)
  registerDoSEQ()
  # Bind results
  predictions <- bind_rows(lapply(predictions_list, `[[`, "pred"))
  component_tracker <- bind_rows(lapply(predictions_list, `[[`, "comp"))
  
  # Combine with truth
  truth <- t2_all %>%
    filter(PlotID %in% t1_all$PlotID) %>%
    distinct(PlotID, .keep_all = TRUE) %>%
    select(PlotID, B, N) %>%
    rename(trueB = B, trueN = N)
  
  final_df <- predictions %>%
    left_join(truth, by = "PlotID") %>%
    rename(predB = B, predN = N) %>%
    select(PlotID, dYR, predB, predN, trueB, trueN, everything())
  
  # Save outputs
  write.csv(final_df, 'all_predictions.csv', row.names = FALSE)
  write.csv(component_tracker, "component_predictions.csv", row.names = FALSE)
  
  print(Sys.time() - start_time)
}

