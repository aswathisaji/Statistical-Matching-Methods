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
| `02_catnibas_vs_hotdeck.R` | Figure 3 / Table S2 | Hot Deck vs. NIBAS-Y2, our proposed extension of NIBAS to a binary outcome (Y), via a latent-variable probit formulation |

NIBAS is the Non-Iterative Bayesian Approach to Statistical Matching
(Rässler, 2003). NIBAS-Y2 is the extension proposed in this paper.

## Requirements

- R >= 4.0
- Packages: `MASS`, `ggplot2`, `ggtext`

  ```r
  install.packages(c("MASS", "ggplot2", "ggtext"))
  ```

- Optional: `FNN`, for fast nearest-neighbour search used by Hot Deck
  matching. Without it, both scripts fall back automatically to a correct
  but slower brute-force search.

  ```r
  install.packages("FNN")
  ```

`02_catnibas_vs_hotdeck.R` also uses the base-R `parallel` package
(`mclapply`), which ships with R.

## How to run

From inside this folder:

```r
source("01_comparison_all_methods.R")
source("02_catnibas_vs_hotdeck.R")
```

or from the shell:

```sh
Rscript 01_comparison_all_methods.R
Rscript 02_catnibas_vs_hotdeck.R
```

The two scripts are independent of each other and can be run in either
order, or on their own.

### What each run produces

Both scripts write their outputs into the current working directory:

- a cached `.rds` file with the raw simulation draws
- a `*_raw_replications.csv` audit trail (one row per method x scenario x
  replicate)
- a `*_performance.csv` summary table (bias, RMSE, empirical SE, coverage by
  method and scenario)
- a `.png` figure (Figure 2 or Figure 3 of the manuscript)

### Runtime

- `01_comparison_all_methods.R` runs **serially on a single core by
  design** (see the comment in the script for why) and takes **several
  hours** for the full run (4 scenarios x 200 replications x 4 methods,
  N = 100,000 per file, m = 100 imputations for MI/NIBAS).
- `02_catnibas_vs_hotdeck.R` parallelises across replicates with
  `parallel::mclapply()` and takes roughly **45-60 minutes on 8 cores**.
  `mclapply()` does not fork on Windows, where it automatically falls back
  to running serially (correct, just slower).

Both scripts cache their simulation output to an `.rds` file after the
first run. Re-running the script loads the cache and regenerates the CSVs
and figure in seconds; set `FORCE_RERUN <- TRUE` at the top of the script
(or delete the `.rds` file) to redo the simulation from scratch.

### Reproducibility

Both scripts use fixed seeds (123-based) and are deterministic:

- `01_comparison_all_methods.R` uses one continuous RNG stream across all
  four scenarios, so it must be run serially with the scenarios in order
  (as the script does).
- `02_catnibas_vs_hotdeck.R` seeds each (scenario, replicate) job
  independently, so results are identical no matter how many cores are
  used.

## Contact

Questions about this code can be directed to the corresponding author,
Santu Ghosh (santu.g@stjohns.in).
