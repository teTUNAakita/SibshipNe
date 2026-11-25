# SibshipNe

R code and simulation results accompanying the manuscript:

**Akita, T. Bias-reduced estimation of contemporary effective population size from sparse sibship data.**

## Overview

This repository provides the R scripts used to evaluate a bias-reduced estimator of parental effective size based on half-sib (HS) and full-sib (FS) counts. The estimator combines a Chapman-type correction with Rao–Blackwellization (RB) and remains finite even when no sibling pairs are detected.

The analyses include comparisons with the conventional moment estimator, approximate confidence intervals based on a scaled-Poisson approximation, individual-based simulations accounting for dependence among offspring-pair comparisons, and sensitivity to kinship misclassification, including a correction for known half-sib false-negative probabilities.

## Requirements

- R
- Optional: the `Rcpp` package and a compatible C++ compiler for accelerating the individual-based simulations.

The analyses presented in the manuscript were conducted in the following computational environment:

- R version 4.6.2 (2026-10-29)
- Platform: aarch64-apple-darwin23
- Operating system: macOS Sequoia 15.8.1
- Rcpp version 1.1.2

All scripts can be run using base R. The individual-based simulation script optionally uses Rcpp to accelerate computation and automatically falls back to a base R implementation if Rcpp is unavailable or compilation fails.

## Repository contents

| Script | Description |
| --- | --- |
| `sim_and_plot_Figure1_multinomial.R` | Multinomial simulations, analytical bias calculations, and estimator comparisons for Figure 1. |
| `sim_multinomial_S4_1.R` | Multinomial simulations across 48 scenarios varying the expected weighted kin count and full-sib contribution (Appendix S4.1; Table S1). |
| `plot_FigureS1_conditional_coverage.R` | Confidence interval coverage conditional on observing no full-sib pairs (Figure S1). |
| `sim_individual_S4_2.R` | Individual-based simulations under a gamma-weight reproductive model, implemented using equivalent Dirichlet–multinomial parental allocations (Appendix S4.2; Table S2). |
| `plot_Figure2_IBM.R` | Relative bias, variance-to-mean ratio of weighted kin counts, and confidence interval coverage under sparse-kin conditions (Figure 2). |
| `sim_and_plot_Figure3_misclassification.R` | Sensitivity to kinship misclassification and evaluation of the half-sib false-negative correction (Figure 3; Appendix S4.3–S4.4). |

## Reproducing the results

Run the following commands in a terminal from the repository root. Alternatively, the scripts can be run directly in R or RStudio with the working directory set to the repository root.

### Figure 1

```sh
Rscript sim_and_plot_Figure1_multinomial.R
```

Results are written to `multinomial_main_results/`.

### Table S1 and Figure S1

```sh
Rscript sim_multinomial_S4_1.R
Rscript plot_FigureS1_conditional_coverage.R
```

The first script runs 100,000 replicates for each of 48 scenarios. The second script uses the resulting `Table_S1_multinomial_full.csv` to generate Figure S1. Results are written to `multinomial_S4_1_results/`.

### Table S2 and Figure 2

A pilot run (200 replicates per scenario) can be performed using:

```sh
Rscript sim_individual_S4_2.R
```

To reproduce the full simulation design (10,000 replicates per scenario across 96 scenarios) and generate Figure 2:

```sh
IBM_MODE=full Rscript sim_individual_S4_2.R
Rscript plot_Figure2_IBM.R
```

Alternatively, from an R session started in the repository root:

```r
Sys.setenv(IBM_MODE = "full")
source("sim_individual_S4_2.R")
source("plot_Figure2_IBM.R")
```

Pilot and full-run results are written to `individual_S4_2_pilot/` and `individual_S4_2_full/`, respectively. The simulation script saves a checkpoint for each scenario and reuses matching checkpoints on subsequent runs. To regenerate all simulations from scratch, back up and remove the corresponding `scenario_*.csv` files before running the script.

Figure 2 can also be regenerated directly from the supplied `individual_S4_2_full/Table_S2_individual_full.csv`, without rerunning the simulations.

### Figure 3

```sh
Rscript sim_and_plot_Figure3_misclassification.R
```

This script evaluates nine combinations of false-positive and false-negative probabilities, using 100,000 replicates. Results are written to `misclassification_results/`.

## Reproducibility notes

- The simulation scripts specify random seeds internally. Exact numerical reproduction may depend on the R version and, for the individual-based simulations, the computational backend.
- The conventional moment estimator is evaluated conditional on a positive weighted kin count, whereas the RB estimator is evaluated across all replicates. Their reported bias and RMSE therefore refer to different sets of replicates.
- The reference effective size in the individual-based simulations is defined from marginal parental-sharing probabilities averaged over reproductive weights, rather than from the realized reproductive weights in each replicate.
- The half-sib false-negative correction assumes a known false-negative probability no greater than 0.5; it does not correct for false positives or adjust confidence intervals.

## Citation

If you use the code or methods in this repository, please cite the accompanying manuscript. Full bibliographic information and a permanent archive DOI will be added when available.

## License

The code is distributed under the MIT License. See [LICENSE](LICENSE) for details.
