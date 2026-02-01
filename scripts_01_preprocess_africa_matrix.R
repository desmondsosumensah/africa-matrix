###############################################################################
# Africa MATRIX: Forest Demographic Data Preprocessing Pipeline
#
# Author: Desmond Sosu Mensah
# Affiliation: Department of Forestry and Natural Resources, Purdue University
# Contact: desmondsosumensah@gmail.com
#
# Year: 2025
# Version: 1.0
#
# Description:
# Preprocesses harmonized African forest inventory data for the Africa MATRIX
# demographic modeling framework (species-group × DBH-class state space).
# The workflow includes: (i) species clustering using observed demographic rates,
# (ii) DBH class assignment for current and previous inventories, (iii) plot-level
# structural metrics and diversity indices, (iv) construction of training datasets
# for growth, mortality, and recruitment submodels, and (v) generation of plot-level
# abundance matrices for paired inventories. Biome membership is optionally encoded
# using one-hot indicators to enable biome-aware model fitting.
#
# The script also generates plot-level abundance matrices for paired inventories
# and encodes biome membership using one-hot encoding to support biome-specific
# model responses.
#
# Inputs:
# - All_Biomes_full.csv (tree-level harmonized inventory dataset)
# - all_sd_names.csv    (complete list of species-group × DBH-class state names)
#
# Outputs:
# - Growth (upgrowth), mortality, and recruitment training datasets
# - Plot-level abundance matrices for Inventory 1 and Inventory 2
# - Annotated plot-level dataset with structural and diversity metrics
#
# Intended use:
# This script is designed for reproducible demographic model training and
# forest projection analyses across African biomes.
#
#
###############################################################################


# Load required libraries
library(tidyverse)
library(sf)
library(scales)
library(dendextend)
library(ggplot2)
library(RColorBrewer)


# =============================================================================
# 1. Load and Prepare Raw Forest Inventory Data
# =============================================================================
df <- read.csv("data/Raw_GFB3_data.csv")

df2 <- df %>% 
  mutate(dD = DBH - PrevDBH) %>%
  select(PlotID, Status, Species, dD, DBH, PrevDBH, dYR, TPH, BIOME)

# =============================================================================
# 2. Species Filtering and Demographic Rate Calculation
## Filter Most Frequent Species
## Cluster Most Frequent Species by Mortality and Upgrowth Rates
# =============================================================================

df3 <- df2 %>% filter(Status != 2) %>% group_by(Species) %>% summarise(count = n()) %>% arrange(count)

dfbig <- df3 %>% filter(count > mean(df3$count))

dfcluster <- df2 %>% filter(Species %in% dfbig$Species) %>%
  filter(Status != 2) %>% 
  group_by(Species) %>%
  summarise(avgdD = mean(dD / dYR, na.rm = T),
            avgMpct = sum(Status / dYR) / n())

dfcluster$Species <- as.factor(dfcluster$Species)
dfcluster <- dfcluster[!is.na(dfcluster$Species),]
dfcluster <- na.omit(dfcluster)

distance_matrix <- dist(dfcluster[,c(2,3)], method = "euclidean")
hier_cl <- hclust(distance_matrix, method = "ward.D2")

dfcluster$cluster <- cutree(hier_cl, k = 19)

# =============================================================================
# 4. Assign Clusters to Full Dataset
# =============================================================================
dfsp <- df2 %>%
  left_join(dfcluster[, c("Species", "cluster")], by = 'Species') %>%
  mutate(SPCD = as.factor(ifelse(is.na(cluster), 0, cluster) + 1))

# =============================================================================
# 5. Diameter Class Assignment
# =============================================================================

DBHseq <- seq(10, 105, 5)

# Assign DBH and PrevDBH groups
dfsp <- dfsp %>%
  mutate(
    PDBHGP = cut(PrevDBH, breaks = DBHseq, right = FALSE),
    DBHGP = cut(DBH, breaks = DBHseq, right = FALSE),
    DGP = as.factor(ifelse(is.na(DBHGP) & DBH >= 105, 20, as.numeric(DBHGP))),
    PrevDGP = as.factor(ifelse(is.na(PDBHGP) & PrevDBH >= 105, 20, as.numeric(PDBHGP)))
  )

# =============================================================================
# 6. Plot-Level Structural and Diversity Metrics
# =============================================================================

dffinal <- dfsp %>%
  mutate(
    newN = ifelse(Status == 1, 0, TPH), 
    oldN = ifelse(Status == 2, 0, TPH)   
  ) %>%
  group_by(PlotID) %>%
  mutate(
    PrevB = sum(ifelse(Status != 2, (PrevDBH^2 / 40000) * 3.14159 * oldN, 0), na.rm = TRUE),  
    PrevN = sum(oldN),
    B     = sum(ifelse(Status != 1, (DBH^2 / 40000) * 3.14159 * newN, 0), na.rm = TRUE),    
    N = sum(newN),
    Hs = (n_distinct(SPCD)),
    Hd = (n_distinct(DGP))) %>%
  ungroup()

# Calculate Shannon and Simpson based on DBH group diversity
plot_diversity_dgp <- dfsp %>%
  group_by(PlotID, PrevDGP) %>%
  summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
  group_by(PlotID) %>%
  mutate(
    p = TPH_sum / sum(TPH_sum),
    Shannon_DGP = -sum(p * log(p), na.rm = TRUE),
    Simpson_DGP = sum(p^2, na.rm = TRUE)
  ) %>%
  select(PlotID, Shannon_DGP, Simpson_DGP) %>%
  distinct()

# Calculate Shannon and Simpson based on species diversity
plot_diversity_sp <- dfsp %>%
  group_by(PlotID, SPCD) %>%
  summarise(TPH_sum = sum(TPH), .groups = "drop") %>%
  group_by(PlotID) %>%
  mutate(
    p = TPH_sum / sum(TPH_sum),
    Shannon_SPCD = -sum(p * log(p), na.rm = TRUE),
    Simpson_SPCD = sum(p^2, na.rm = TRUE)
  ) %>%
  select(PlotID, Shannon_SPCD, Simpson_SPCD) %>%
  distinct()

dffinal <- dffinal %>%
  left_join(plot_diversity_dgp, by = "PlotID") %>%
  left_join(plot_diversity_sp, by = "PlotID")

# =============================================================================
# 7. Create Training Datasets for Modeling
# =============================================================================
# Upgrowth model (annualized growth)
dfup <- dffinal %>%
  filter(Status == 0) %>%     # Alive trees only
  mutate(dD = dD / dYR) %>%   # Annualize DBH growth
  select(PlotID, dD, PrevDBH, PrevDGP, SPCD, PrevB, PrevN,
         Shannon_DGP, Simpson_DGP, Shannon_SPCD, Simpson_SPCD, Hs, Hd) %>%
  na.omit()
dfup <- dfup %>% select(PlotID, PrevDBH, PrevDGP, SPCD, dD, PrevB, PrevN, Hs, Hd, Shannon_DGP,  Shannon_SPCD, Simpson_DGP,Simpson_SPCD)

# Mortality model 
dfmort <- dffinal %>%
  filter(Status != 2) %>%  # Exclude recruits
  group_by(PlotID, PrevDGP, SPCD) %>%
  summarise(
    Mort = sum(ifelse(Status == 1, TPH, 0), na.rm = TRUE),
    X = sum(TPH),  
    PrevB = mean(PrevB, na.rm = TRUE),
    PrevN = mean(PrevN, na.rm = TRUE),
    Hs = first(Hs),
    Hd = first(Hd),
    Shannon_DGP = mean(Shannon_DGP, na.rm = TRUE),
    Simpson_DGP = mean(Simpson_DGP, na.rm = TRUE),
    Shannon_SPCD = mean(Shannon_SPCD, na.rm = TRUE),
    Simpson_SPCD = mean(Simpson_SPCD, na.rm = TRUE),
    dY = first(dYR)
  ) %>%
  ungroup() %>%
  mutate(
    M = Mort / X / dY  # Annualized mortality rate
  ) %>%
  filter(is.finite(M), M >= 0, M <= 1)

dfmort <- dfmort %>% select(PlotID, PrevDGP, SPCD, M, PrevB, PrevN, Hs, Hd, Shannon_DGP,  Shannon_SPCD, Simpson_DGP,Simpson_SPCD)

# Recruitment model (predicting TPH/year for recruits)
dfrec <- dffinal %>%
  filter(Status != 1) %>%
  group_by(PlotID, SPCD) %>%
  summarise(
    R = if (any(Status == 2)) {
      sum(TPH[Status == 2]) / first(dYR)
    } else {
      0  # no valid recruits
    },
    PrevB = mean(PrevB, na.rm = TRUE),
    PrevN = mean(PrevN, na.rm = TRUE),
    Hs = first(Hs),
    Hd = first(Hd),
    Shannon_DGP = mean(Shannon_DGP, na.rm = TRUE),
    Simpson_DGP = mean(Simpson_DGP, na.rm = TRUE),
    Shannon_SPCD = mean(Shannon_SPCD, na.rm = TRUE),
    Simpson_SPCD = mean(Simpson_SPCD, na.rm = TRUE),
    .groups = "drop"
  )

dfrec <- dfrec %>%
  filter(is.finite(R), R >= 0)

# =============================================================================
# 8. Create Plot Abundance Matrices for T1 and T2
# =============================================================================

plotsT1 <- dffinal %>%
  filter(!is.na(PrevDGP)) %>%
  select(PlotID, SPCD, PrevDGP, TPH, dYR, PrevB, PrevN) %>%
  mutate(SPCD = as.character(SPCD),
         PrevDGP = as.character(PrevDGP)) %>%
  mutate(SPCD = ifelse(nchar(SPCD)!=2,paste0("0",SPCD),SPCD),
         PrevDGP = ifelse(nchar(PrevDGP)!=2,paste0("0",PrevDGP),PrevDGP)) %>%
  mutate(S_D = paste0('S',SPCD, '_', 'D', PrevDGP)) %>%
  arrange(PlotID, S_D) %>%
  group_by(PlotID, S_D) %>%
  summarise(TPH = sum(TPH, na.rm = T),
            dYR = mean(dYR),
            PrevB = mean(PrevB),
            PrevN = mean(PrevN)) %>%
  spread(S_D, TPH)

for(col in read.csv('data/processed/all_sd_names.csv')$Names) {
  
  if(!col %in% colnames(plotsT1)) {
    plotsT1[col] <- NA
  }
  
}

plotsT1 <- plotsT1[,order(names(plotsT1))] %>% relocate(PlotID) %>% replace(is.na(.), 0)

plotsT2 <- dffinal %>%
  filter(!is.na(DGP)) %>%
  select(PlotID, SPCD, DGP, TPH, dYR, B, N) %>%
  mutate(SPCD = as.character(SPCD),
         DGP = as.character(DGP)) %>%
  mutate(SPCD = ifelse(nchar(SPCD)!=2,paste0("0",SPCD),SPCD),
         DGP = ifelse(nchar(DGP)!=2,paste0("0",DGP),DGP)) %>%
  mutate(S_D = paste0('S',SPCD, '_', 'D', DGP)) %>%
  arrange(PlotID, S_D) %>%
  group_by(PlotID, S_D) %>%
  summarise(TPH = sum(TPH, na.rm = T),
            dYR = mean(dYR),
            B = mean(B),
            N = mean(N)) %>%
  spread(S_D, TPH)

for(col in read.csv('data/processed/all_sd_names.csv')$Names) {
  
  if(!col %in% colnames(plotsT2)) {
    plotsT2[col] <- NA
  }
  
}

plotsT2 <- plotsT2[, c("PlotID", setdiff(sort(names(plotsT2)), "PlotID"))]

common_plots <- intersect(plotsT1$PlotID, plotsT2$PlotID)
plotsT1 <- plotsT1 %>% filter(PlotID %in% common_plots)
plotsT2 <- plotsT2 %>% filter(PlotID %in% common_plots)

plotsT1 <- plotsT1 %>% group_by(PlotID) %>% filter(dYR == max(dYR)) %>% ungroup()
plotsT2 <- plotsT2 %>% group_by(PlotID) %>% filter(dYR == max(dYR)) %>% ungroup()

duped_plots <- union(plotsT1$PlotID[duplicated(plotsT1$PlotID)], plotsT2$PlotID[duplicated(plotsT2$PlotID)])
plotsT1 <- plotsT1 %>% filter(!PlotID %in% duped_plots)
plotsT2 <- plotsT2 %>% filter(!PlotID %in% duped_plots)


# =============================================================================
# 9. Biome Encoding (One-Hot Representation)
# =============================================================================
# --- 1) Make a PlotID → BIOME lookup (one biome per plot) ---
plot_biome <- df2 %>%
  distinct(PlotID, BIOME)

# Sanity check
stopifnot(n_distinct(plot_biome$PlotID) == nrow(plot_biome))

# --- 2) Helper to add one-hot BIOME columns to any dataframe with PlotID ---
add_biome_ohe <- function(df, plot_biome, biome_levels = c(1, 2, 7, 9, 13), add_other = TRUE) {
  # Join BIOME on PlotID
  out <- df %>% left_join(plot_biome, by = "PlotID")
  
  # Force BIOME to a factor with the full set of levels so columns are consistent
  out$BIOME <- factor(out$BIOME, levels = biome_levels)
  
  # Build one-hot with model.matrix (no intercept)
  mm <- model.matrix(~ BIOME - 1, data = out)
  # Rename columns to BIOME_01, BIOME_02, etc. (2-digit for neatness)
  colnames(mm) <- sprintf("BIOME_%02d", biome_levels)  # enforce fixed names
  
  # Ensure all expected columns exist (fill dropped ones with 0)
  need <- sprintf("BIOME_%02d", biome_levels)
  miss <- setdiff(need, colnames(mm))
  if (length(miss)) {
    mm <- cbind(mm, setNames(replicate(length(miss), rep(0L, nrow(mm)), simplify = FALSE), miss))
  }
  mm <- mm[, need, drop = FALSE]
  
  if (add_other) {
    # “Other” = none of the known biomes
    BIOME_OTH <- as.integer(rowSums(mm) == 0L)
    mm <- cbind(mm, BIOME_OTH = BIOME_OTH)
  }
  
  # Bind back and drop the original BIOME if you don’t want it
  bind_cols(out, as.data.frame(mm)) %>% select(-BIOME)
}

# --- 3) Apply to each table that uses PlotID ---
# dfup / dfmort / dfrec were created without BIOME; add via PlotID
dfup_bio   <- add_biome_ohe(dfup,   plot_biome)
dfmort_bio <- add_biome_ohe(dfmort, plot_biome)
dfrec_bio  <- add_biome_ohe(dfrec,  plot_biome)

# plotsT1 / plotsT2 also keyed by PlotID; add OHE
plotsT1_bio <- add_biome_ohe(plotsT1, plot_biome)
plotsT2_bio <- add_biome_ohe(plotsT2, plot_biome)

# --- 4) Save versions with one-hot biomes ---
write.csv(dfup_bio,    "upgrowth_biome_ohe.csv", row.names = FALSE)
write.csv(dfmort_bio,  "mortality_biome_ohe.csv", row.names = FALSE)
write.csv(dfrec_bio,   "recruitment_biome_ohe.csv", row.names = FALSE)
write.csv(plotsT1_bio, "plotsT1_biome_ohe.csv", row.names = FALSE)
write.csv(plotsT2_bio, "plotsT2_biome_ohe.csv", row.names = FALSE)
write.csv(dffinal, 'dffinal_Africa.csv', row.names = FALSE)

