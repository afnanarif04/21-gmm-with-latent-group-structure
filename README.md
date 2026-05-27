# Replication Package

## Overview

This repository contains the data and code required to replicate the
simulation and empirical results reported in the associated research paper. The
paper develops a bias-corrected method of moments estimator for dynamic panel
data models with a short time dimension and latent group structure in the slope
coefficients.

The estimator removes the incidental parameters bias within latent groups and
recovers the unknown group membership from the data using a classification rule
based on the bias-corrected moments. The package reproduces (i) the Monte Carlo
evidence on classification accuracy and estimator performance, and (ii) the two
empirical illustrations on cross-country savings rates and on income and
democracy.

## Software Requirements

- R (version 4.3.0 or later)
- RStudio (recommended, but not required)

### R Packages

The core code uses only base R. Parallel execution of the simulations uses the
built-in `parallel` package. No external packages are required to run the
estimation scripts.

```r
# parallel is part of base R; no installation needed.
# The simulation scripts auto-detect the platform:
#   Windows -> PSOCK cluster (parallel::makeCluster)
#   macOS / Linux -> forking (parallel::mclapply)
```

## Repository Structure

```
.
├── README.md
├── LICENSE
├── data/
│   ├── README_data.md
│   ├── PWT_savings_clean.csv
│   └── democracy_5yr_clean.csv
├── code/
│   ├── bc_functions.R                  # core estimator functions
│   ├── 01a_simulation_classification.R # Monte Carlo: classification accuracy
│   ├── 01b_simulation_estimation.R     # Monte Carlo: bias, RMSE, size
│   ├── 02a_estimation_savings.R        # empirical application 1
│   └── 02b_estimation_democracy.R      # empirical application 2
└── output/
    └── (empty — populated when the code runs)
```

## Data

All data used in this study are publicly available. The `data/` folder contains
the two processed datasets used in the empirical illustrations. See
`data/README_data.md` for variable definitions, sources, and download
instructions.

### Data Sources

| Dataset | Source | URL |
|---------|--------|-----|
| Cross-country savings (investment share, GDP per capita) | Penn World Table version 11.0 | https://www.rug.nl/ggdc/productivity/pwt/ |
| Income and democracy (Freedom House index, log GDP per capita) | Acemoglu, Johnson, Robinson and Yared (2008) replication data | https://economics.mit.edu/people/faculty/daron-acemoglu/data-archive |

## Code

### `code/bc_functions.R`

Core function library. Defines the within-group bias-corrected moment
conditions, the generalised jackknife bias correction (valid for any time
dimension at or above four), the classification step, the iterative estimation
algorithm, the pooled benchmark estimators, the oracle estimator, and the
information criterion for selecting the number of groups. This file is sourced
by all other scripts and is not run on its own.

### `code/01a_simulation_classification.R`

Monte Carlo simulation evaluating classification accuracy as the time dimension
grows. Reports the average proportion of units correctly assigned to their
group across replications, for several combinations of the cross-sectional and
time dimensions. Outputs `results_classification_T.rds` to `output/`.

Estimated runtime: approximately 10 to 20 minutes on a standard desktop with
parallel execution.

### `code/01b_simulation_estimation.R`

Monte Carlo simulation evaluating estimator performance. Reports the bias, root
mean squared error, and empirical size of the within-groups, pooled
bias-corrected, latent-group, and oracle estimators across combinations of the
cross-sectional and time dimensions. Outputs `results_estimation_NT.rds` to
`output/`.

Estimated runtime: approximately 20 to 40 minutes on a standard desktop with
parallel execution.

### `code/02a_estimation_savings.R`

Empirical application to cross-country savings rates using the Penn World Table.
Loads `data/PWT_savings_clean.csv`, selects the number of groups by the
information criterion, estimates the pooled benchmarks and the group-specific
coefficients, and writes the results and group membership to `output/`.

Estimated runtime: under one minute.

### `code/02b_estimation_democracy.R`

Empirical application to income and democracy using the Acemoglu, Johnson,
Robinson and Yared (2008) data. Loads `data/democracy_5yr_clean.csv`, selects
the number of groups, estimates the pooled benchmarks and the group-specific
coefficients, and writes the results and group membership to `output/`.

Estimated runtime: under one minute.

## Replication Instructions

1. Clone or download this repository.
2. Open RStudio and set the working directory to the `code/` folder, or run the
   scripts with `Rscript` from within the `code/` folder. Each script sets its
   own working directory automatically and references `../data/` and
   `../output/`.
3. Run the scripts in the following order:
   - `01a_simulation_classification.R` for the classification Monte Carlo.
   - `01b_simulation_estimation.R` for the estimation Monte Carlo.
   - `02a_estimation_savings.R` for the savings application.
   - `02b_estimation_democracy.R` for the democracy application.
4. All output is written to the `output/` folder.

## Notes

- A random seed is set in every script for reproducibility.
- The simulation scripts detect the operating system and choose the appropriate
  parallel backend automatically. All four script files and the data files must
  be kept in their respective folders for the relative paths to resolve.
- Results may vary slightly across platforms due to floating-point arithmetic
  and differences in random number streams under parallel execution.
