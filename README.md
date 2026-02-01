# africa-matrix
Africa MATRIX: Demographic compensation across biomes stabilizes Africa’s forest structure under climate change
# Africa MATRIX

Africa MATRIX is a forest demographic modeling framework developed to quantify
growth, mortality, recruitment, and long-term structural dynamics of African
forests under baseline and climate-change scenarios.

This repository contains the complete R code used for preprocessing forest
inventory data, training Random Forest demographic models, validating model
performance, and running long-term forest projections.

## Repository contents

### scripts/

- `01_preprocess_africa_matrix.R`  
  Preprocesses harmonized African forest inventory data, constructs the
  species-group × DBH-class state space, computes structural and diversity
  metrics, and generates training datasets and plot-level abundance matrices.

- `02_train_rf_models.R`  
  Trains Random Forest models (ranger) for mortality, upgrowth, and recruitment,
  including repeated hyperparameter tuning and final model fitting.

- `03_cv_5fold_rate_models_rf.R`  
  Evaluates annual demographic rate models using 5-fold cross-validation and
  exports out-of-fold predictions.

- `04_interval_validation_t1_to_t2.R`  
  Validates emergent stand dynamics by projecting Inventory 1 forward to
  Inventory 2 and comparing predicted and observed stand structure.

- `05_run_matrix_projection.R`  
  Executes long-term (2010–2100) forest dynamics simulations under constant or
  scenario-based climate forcing (e.g., SSP1–2.6, SSP5–8.5).

## Data availability

Raw forest inventory data and precise plot coordinates are governed by
project-specific data-sharing agreements and cannot be redistributed here.

Processed datasets, trained Random Forest models, validation outputs, and
climate covariates supporting the analyses are archived on Figshare:

**Figshare DOI:** [INSERT FIGSHARE DOI HERE]

## Requirements

- R (≥ 4.2)
- Packages: tidyverse, ranger, mlr, foreach, doParallel

## Citation

If you use this code, please cite the associated manuscript and the Figshare
data archive.

## Contact

Desmond Sosu Mensah  
Department of Forestry and Natural Resources, Purdue University  
Email: dmensah@purdue.edu / desmondsosumensah@gmail.com
