# Simulation code

R code for the simulation study in:

> Saji, A., Thomas, T., Ghosh, S. **A Comparative Evaluation of Statistical
> Matching Techniques for Data Integration with an Extension.**

Statistical matching (data fusion) combines two data sources that share a set
of common variables (Z) but each hold a separate variable of interest (X in
File B, Y in File A). Most methods rely on the Conditional Independence
Assumption (CIA): that X and Y are independent given Z. This code simulates
data under controlled, varying degrees of CIA violation and compares how
different matching methods perform.

All data are simulated; no external or real-world data are used anywhere in
this code.

## Contents

| Script | Reproduces | Compares |
|---|---|---|
| `01_comparison_all_methods.R` | Figure 2 / Table S1 | Regression imputation, Hot Deck, Multiple Imputation, NIBAS (continuous Y) |
| `02_NIBASY2_vs_hotdeck.R` | Figure 3 / Table S2 | Hot Deck vs. NIBAS-Y2, our proposed extension of NIBAS to a binary outcome (Y), via a latent-variable probit formulation |
| `03_prior_sensitivity.R` | Supplementary Figure S2 | NIBAS only: sensitivity of its estimate/coverage to the prior mean on rho(X,Y\|Z,U,V) |
| `04_sample_size_varying.R` | Supplementary Figure S1 | All four methods from `01_comparison_all_methods.R`, across a grid of file sizes (n = 2,000 to 50,000) |

NIBAS is the Non-Iterative Bayesian Approach to Statistical Matching
(Rässler, 2003). NIBAS-Y2 is the extension proposed in this paper.

`01_comparison_all_methods.R` and `02_NIBASY2_vs_hotdeck.R` are the two main
simulation studies. `03_prior_sensitivity.R` and `04_sample_size_varying.R`
are secondary robustness checks built on top of the same data-generating
mechanism and method implementations, included for full transparency and
to support the Supplementary Figures.

## Requirements

- R >= 4.0
- Packages: `MASS`, `ggplot2`, `ggtext`

  ```r
  install.packages(c("MASS", "ggplot2", "ggtext"))
  ```

  (`ggtext` is only used by `01_comparison_all_methods.R` and
  `02_NIBASY2_vs_hotdeck.R`, for the panel-label formatting in Figures 2
  and 3.)

- Optional: `FNN`, for fast nearest-neighbour search used by Hot Deck
  matching. Without it, the relevant scripts fall back automatically to a
  correct but slower brute-force search.

  ```r
  install.packages("FNN")
  ```

`02_NIBASY2_vs_hotdeck.R`, `03_prior_sensitivity.R`, and
`04_sample_size_varying.R` also use the base-R `parallel` package
(`mclapply`), which ships with R.

## How to run

From inside this folder:

```r
source("01_comparison_all_methods.R")
source("02_NIBASY2_vs_hotdeck.R")
source("03_prior_sensitivity.R")
source("04_sample_size_varying.R")
```

or from the shell:

```sh
Rscript 01_comparison_all_methods.R
Rscript 02_NIBASY2_vs_hotdeck.R
Rscript 03_prior_sensitivity.R
Rscript 04_sample_size_varying.R
```

All four scripts are independent of each other and can be run in any order,
or on their own.

### What each run produces

Each script writes its outputs into the current working directory:

- a cached `.rds` file with the raw simulation draws
- a `*_raw_replications.csv` audit trail (one row per method x scenario x
  replicate, or x prior mean / sample size for scripts 03 and 04)
- a `*_performance.csv` summary table (bias, RMSE, empirical SE, coverage by
  method and scenario)
- a `.png` figure (Figure 2, Figure 3, or the corresponding Supplementary
  Figure)

### Runtime

- `01_comparison_all_methods.R` runs **serially on a single core by
  design** (see the comment in the script for why) and takes **several
  hours** for the full run (4 scenarios x 200 replications x 4 methods,
  N = 100,000 per file, m = 100 imputations for MI/NIBAS).
- `02_NIBASY2_vs_hotdeck.R` parallelises across replicates with
  `parallel::mclapply()` and takes roughly **45-60 minutes on 8 cores**.
- `03_prior_sensitivity.R` is the **slowest** script: 4 scenarios x 200
  replications x 7 prior means, each a full 100-imputation NIBAS fit. It
  parallelises across the 4 scenarios, but still takes **several hours**
  even so.
- `04_sample_size_varying.R` parallelises across all 28 (scenario,
  sample-size) grid cells and takes **well under an hour** on a multi-core
  machine, since most cells use far fewer than 100,000 rows per file.

`mclapply()` forks processes and is not available on Windows; scripts that
use it (02-04) automatically fall back to running jobs serially there
(correct, just slower).

Every script caches its simulation output to an `.rds` file after the first
run. Re-running the script loads the cache and regenerates the CSVs and
figure in seconds; set `FORCE_RERUN <- TRUE` at the top of the script (or
delete the `.rds` file) to redo the simulation from scratch.

### Reproducibility

All four scripts use fixed seeds and are deterministic:

- `01_comparison_all_methods.R` uses one continuous RNG stream across all
  four scenarios, so it must be run serially with the scenarios in order
  (as the script does) to reproduce the published figure exactly.
- `02_NIBASY2_vs_hotdeck.R` seeds each (scenario, replicate) job
  independently in `run_job()`, and `03_prior_sensitivity.R` /
  `04_sample_size_varying.R` seed each (scenario) / (scenario, sample-size)
  job independently in `run_scenario()` / `run_cell()`. For all three,
  results are identical no matter how many cores are used, or whether
  `PARALLEL` is left `TRUE` or set to `FALSE`.

## Contact

Questions about this code can be directed to the corresponding author,
Santu Ghosh (santu.g@stjohns.in).
