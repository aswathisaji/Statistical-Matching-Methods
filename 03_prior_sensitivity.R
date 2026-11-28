################################################################################
# NIBAS Prior-Mean Sensitivity -- continuous Y
#
# Reproduces Supplementary Figure S2 in: Saji, A., Thomas, T., Ghosh, S.
# "A Comparative Evaluation of Statistical Matching Techniques for Data
# Integration with an Extension."
#
# This script looks at NIBAS on its own (no comparison against Hot Deck, MI
# or Regression -- that is 01_comparison_all_methods.R). It asks: how
# sensitive is NIBAS's estimate and coverage to the choice of its own prior
# mean on the unidentifiable partial correlation rho(X,Y|Z,U,V)?
#
# ------------------------------------------------------------------------------
# DATA-GENERATING MECHANISM -- identical to 01_comparison_all_methods.R
#   Z, U, V ~ iid N(0, 1)
#   W | Z   ~ N(rho_ZW * Z, 1 - rho_ZW^2)
#   X = a_XZ*Z + a_XU*U + a_XV*V + a_XW*W + e_X
#   Y = b_YZ*Z + b_YU*U + b_YV*V + b_YW*W + e_Y,   e_X, e_Y ~ iid N(0, 1)
#
# Same four rho_ZW (CIA-violation) scenarios as the other scripts. NIBAS's
# prior mean on rho(X,Y|Z,U,V) is swept over {0.2, 0.3, ..., 0.8}, with the
# prior SD held fixed at 0.10; rho itself is still redrawn at every one of
# the 100 imputations per replicate (see draw_r() inside fit_nibas()).
#
# ESTIMAND
#   beta_1, the slope of the linear regression of Y on X. The true value is
#   obtained by a 2,000,000-row Monte Carlo check (true_b1_mc()) rather than
#   the closed-form formula used in 01_comparison_all_methods.R -- both give
#   the same answer; this script just uses the simulation check directly.
#   Bias is a property of (method x scenario) only: it does not depend on
#   the prior mean in principle, so this sweep isolates how far an
#   increasingly misspecified prior mean pulls NIBAS away from that bias.
#
# REPRODUCIBILITY
#   The four rho_ZW scenarios are run in parallel (one process per scenario),
#   but each scenario seeds its own RNG stream explicitly in run_scenario()
#   via set.seed(seed), so results are identical regardless of the number of
#   cores used, or whether PARALLEL is left TRUE or set to FALSE.
#
# RUNTIME
#   This is the slowest of the four scripts: 4 scenarios x 200 replications
#   x 7 prior means, each a full 100-imputation NIBAS fit -- several hours
#   even with parallelism across scenarios. Results are cached to RDS_CACHE
#   after the first run; delete that file, or set FORCE_RERUN <- TRUE below,
#   to regenerate it from scratch.
#
# OUTPUTS (written to the working directory)
#   prior_sensitivity_raw.rds              - cached simulation draws
#   prior_sensitivity_raw_replications.csv - per-replicate audit trail
#   prior_sensitivity_performance.csv      - bias / RMSE / coverage table
#   prior_sensitivity.png                  - Supplementary Figure S2
#
# REQUIRES: MASS, ggplot2
#   install.packages(c("MASS", "ggplot2"))
################################################################################

## ======================  0. CONFIGURATION  ==================================

FORCE_RERUN <- FALSE
RDS_CACHE   <- "prior_sensitivity_raw.rds"

N_SIM    <- 200             # replications per (scenario, prior mean) cell
M_IMP    <- 100
N1       <- 100000
N2       <- 100000
SEED     <- 20260916
PARALLEL <- TRUE            # parallelise across the 4 scenarios; see REPRODUCIBILITY above

rho_ZW_values <- c(0.00, 0.50, 0.75, 0.99)

# DGM coefficients
a_XZ <- 1.0; a_XU <- 0.3; a_XV <- -0.2; a_XW <- 1.0
b_YZ <- 1.0; b_YU <- -0.3; b_YV <- 0.2; b_YW <- 1.0

PRIOR_MU_GRID <- seq(0.2, 0.8, by = 0.1)   # the prior-mean sweep
PRIOR_SD      <- 0.10                      # held fixed

cia_short <- c("0" = "Conditional Dependence", "0.5" = "Moderate Conditional Dependence",
               "0.75" = "Low Conditional Dependence", "0.99" = "Conditional Independence")

## ======================  1. DEPENDENCIES  ===================================

suppressPackageStartupMessages({ library(MASS); library(ggplot2) })
if (PARALLEL && !requireNamespace("parallel", quietly = TRUE)) {
  message("package 'parallel' not available -- running serially"); PARALLEL <- FALSE
}
if (PARALLEL) RNGkind("L'Ecuyer-CMRG")

partial_rho <- function(rho_ZW) {
  vW  <- 1 - rho_ZW^2
  cov <- a_XW * b_YW * vW
  vX  <- a_XW^2 * vW + 1
  vY  <- b_YW^2 * vW + 1
  cov / sqrt(vX * vY)
}

## ======================  2. DATA-GENERATING MECHANISM  =====================

gen_data <- function(rho_ZW, n1 = N1, n2 = N2) {
  n <- n1 + n2
  Z <- stats::rnorm(n); U <- stats::rnorm(n); V <- stats::rnorm(n)
  W <- rho_ZW * Z + sqrt(1 - rho_ZW^2) * stats::rnorm(n)
  X <- a_XZ * Z + a_XU * U + a_XV * V + a_XW * W + stats::rnorm(n)
  Y <- b_YZ * Z + b_YU * U + b_YV * V + b_YW * W + stats::rnorm(n)
  iA <- 1:n1; iB <- (n1 + 1):n
  list(A = data.frame(Y = Y[iA], Z = Z[iA], U = U[iA], V = V[iA]),
       B = data.frame(X = X[iB], Z = Z[iB], U = U[iB], V = V[iB]))
}

true_b1_mc <- function(rho_ZW, n = 2e6) {
  Z <- stats::rnorm(n); U <- stats::rnorm(n); V <- stats::rnorm(n)
  W <- rho_ZW * Z + sqrt(1 - rho_ZW^2) * stats::rnorm(n)
  X <- a_XZ * Z + a_XU * U + a_XV * V + a_XW * W + stats::rnorm(n)
  Y <- b_YZ * Z + b_YU * U + b_YV * V + b_YW * W + stats::rnorm(n)
  unname(stats::coef(stats::lm(Y ~ X))[2])
}

## ======================  3. NIBAS ONLY  =====================================

pool_rubin <- function(q, u) {
  m <- length(q); qbar <- mean(q); ubar <- mean(u)
  b <- if (m > 1) stats::var(q) else 0
  tvar <- ubar + (1 + 1 / m) * b
  lambda <- (1 + 1 / m) * b / tvar
  df <- if (is.finite(lambda) && lambda > 0) (m - 1) / lambda^2 else 1e6
  se <- sqrt(tvar); tcrit <- stats::qt(0.975, df)
  c(est = qbar, se = se, lo = qbar - tcrit * se, hi = qbar + tcrit * se, df = df)
}

slope_ci <- function(y, xi) {
  fit <- stats::lm(y ~ xi)
  est <- unname(stats::coef(fit)[2]); se <- sqrt(stats::vcov(fit)[2, 2])
  c(est = est, se = se)
}

draw_r <- function(mu, sd) {
  for (t in 1:2000) {
    r <- stats::rnorm(1, mu, sd)
    if (r > 0 && r < 0.999) return(r)
  }
  min(max(mu, 1e-3), 0.999)
}

fit_nibas <- function(A, B, prior_mu, prior_sd = PRIOR_SD, m = M_IMP) {
  nA <- nrow(A); nB <- nrow(B); p <- 4L
  fX <- stats::lm(X ~ Z + U + V, data = B); bH <- stats::coef(fX); s2X <- summary(fX)$sigma^2
  fY <- stats::lm(Y ~ Z + U + V, data = A); aH <- stats::coef(fY); s2Y <- summary(fY)$sigma^2
  VBx <- chol2inv(chol(crossprod(stats::model.matrix(fX))))
  VBy <- chol2inv(chol(crossprod(stats::model.matrix(fY))))
  MMa <- stats::model.matrix(~ Z + U + V, data = A)
  q <- u <- numeric(m)
  for (j in seq_len(m)) {
    sX <- sqrt(s2X * (nB - p) / stats::rchisq(1, nB - p))
    sY <- sqrt(s2Y * (nA - p) / stats::rchisq(1, nA - p))
    bD <- MASS::mvrnorm(1, bH, sX^2 * VBx)
    aD <- MASS::mvrnorm(1, aH, sY^2 * VBy)
    r  <- draw_r(prior_mu, prior_sd)        # rho(X,Y|Z,U,V) -- redrawn every imputation
    muX <- as.numeric(MMa %*% bD)
    muY <- as.numeric(MMa %*% aD)
    cm  <- muX + (sX / sY) * r * (A$Y - muY)
    xi  <- stats::rnorm(nA, cm, sX * sqrt(max(1 - r^2, 1e-10)))
    ci  <- slope_ci(A$Y, xi); q[j] <- ci["est"]; u[j] <- ci["se"]^2
  }
  pool_rubin(q, u)
}

safe_fit <- function(expr) {
  out <- tryCatch(expr, error = function(e) NULL)
  if (is.null(out) || any(!is.finite(out[c("est", "se")])))
    return(c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, df = NA_real_))
  out
}

## ======================  4. ONE SCENARIO  ==================================

run_scenario <- function(rho_ZW, n_sim, seed, b1_true) {
  set.seed(seed)
  pc <- partial_rho(rho_ZW)
  out <- vector("list", n_sim)
  for (s in seq_len(n_sim)) {
    d <- gen_data(rho_ZW)
    out[[s]] <- do.call(rbind, lapply(PRIOR_MU_GRID, function(mu) {
      r <- safe_fit(fit_nibas(d$A, d$B, mu, PRIOR_SD))
      data.frame(rho_ZW = rho_ZW, pc_XY = pc, b1_true = b1_true,
                 prior_mu = mu, rep = s,
                 est = unname(r["est"]),
                 covered = as.integer(r["lo"] <= b1_true & b1_true <= r["hi"]),
                 ci_width = unname(r["hi"] - r["lo"]),
                 stringsAsFactors = FALSE)
    }))
  }
  do.call(rbind, out)
}

################################################################################
## ======================  5. SIMULATION (cached)  ===========================
## The only slow part. Everything below (raw audit CSV, performance table,
## figure) is cheap and re-derives from rep_level/b1_truth every time.
################################################################################

if (file.exists(RDS_CACHE) && !FORCE_RERUN) {
  cat(sprintf("Loading cached simulation from %s (set FORCE_RERUN <- TRUE to redo it)\n", RDS_CACHE))
  cached    <- readRDS(RDS_CACHE)
  rep_level <- cached$rep_level
  b1_truth  <- cached$b1_truth
} else {
  set.seed(SEED)
  b1_truth <- vapply(rho_ZW_values, true_b1_mc, numeric(1))
  names(b1_truth) <- as.character(rho_ZW_values)

  cat(sprintf("NIBAS prior-mean sensitivity -- prior mean 0.2 -> 0.8 (sd fixed at %.2f), N1=N2=%d\n",
              PRIOR_SD, N1))
  cat(sprintf("  %d scenarios x %d prior means x N_SIM = %d\n\n",
              length(rho_ZW_values), length(PRIOR_MU_GRID), N_SIM))

  truth_tab <- data.frame(rho_ZW = rho_ZW_values,
                          CIA = cia_short[as.character(rho_ZW_values)],
                          true_pc_XY = round(partial_rho(rho_ZW_values), 4),
                          b1_true = round(b1_truth, 4))
  cat("True rho(X,Y|Z,U,V) and true slope, by scenario:\n")
  print(truth_tab, row.names = FALSE); cat("\n")

  t0 <- Sys.time()
  seeds <- SEED + seq_along(rho_ZW_values)
  run_one <- function(i) {
    cat(sprintf("  scenario %d/%d : rho_ZW = %.2f\n", i, length(rho_ZW_values), rho_ZW_values[i]))
    run_scenario(rho_ZW_values[i], N_SIM, seeds[i], b1_truth[as.character(rho_ZW_values[i])])
  }
  rep_level <- if (PARALLEL) {
    do.call(rbind, parallel::mclapply(seq_along(rho_ZW_values), run_one,
            mc.cores = min(length(rho_ZW_values), max(1L, parallel::detectCores() - 1L)),
            mc.set.seed = TRUE))
  } else do.call(rbind, lapply(seq_along(rho_ZW_values), run_one))
  cat(sprintf("\nElapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  saveRDS(list(rep_level = rep_level, b1_truth = b1_truth), RDS_CACHE)
  cat(sprintf("Cached: %s (reload instead of re-running next time)\n", RDS_CACHE))
}

## ---------------------------- raw replication-level audit -------------------
raw_ps <- data.frame(
  rho_ZW = rep_level$rho_ZW, Condition = cia_short[as.character(rep_level$rho_ZW)],
  Prior_mu = rep_level$prior_mu, Rep = rep_level$rep,
  True_b1 = round(rep_level$b1_true, 4), Estimate = round(rep_level$est, 6),
  Covered = rep_level$covered, stringsAsFactors = FALSE)
raw_ps <- raw_ps[order(raw_ps$rho_ZW, raw_ps$Prior_mu, raw_ps$Rep), ]
write.csv(raw_ps, "prior_sensitivity_raw_replications.csv", row.names = FALSE)
cat(sprintf("Saved: prior_sensitivity_raw_replications.csv (%d rows)\n", nrow(raw_ps)))

## ======================  6. PERFORMANCE (saved)  ===========================

perf_one <- function(d) {
  truth <- d$b1_true[1]; ok <- !is.na(d$est)
  est <- d$est[ok]; cov <- d$covered[ok]; wid <- d$ci_width[ok]; R <- length(est)
  m <- mean(est)
  data.frame(
    rho_ZW = d$rho_ZW[1], pc_XY = round(d$pc_XY[1], 4), b1_true = truth,
    prior_mu = d$prior_mu[1], n_conv = R,
    mean_est = m, bias = m - truth, rel_bias_pct = 100 * (m - truth) / truth,
    emp_se = stats::sd(est), rmse = sqrt(mean((est - truth)^2)),
    coverage = mean(cov), avg_ci_width = mean(wid),
    stringsAsFactors = FALSE)
}

grp  <- with(rep_level, interaction(rho_ZW, prior_mu, drop = TRUE, lex.order = TRUE))
perf <- do.call(rbind, lapply(split(rep_level, grp), perf_one)); rownames(perf) <- NULL
perf <- perf[order(perf$rho_ZW, perf$prior_mu), ]

show <- perf
show[sapply(show, is.numeric)] <- lapply(show[sapply(show, is.numeric)], round, 4)
write.csv(show, "prior_sensitivity_performance.csv", row.names = FALSE)
cat("\nSaved: prior_sensitivity_performance.csv (bias / RMSE / coverage by scenario and prior mean)\n")

cat("\n======================  NIBAS, prior mean 0.2 -> 0.8  ======================\n")
print(show[, c("rho_ZW", "pc_XY", "prior_mu", "mean_est", "bias", "rel_bias_pct",
               "rmse", "coverage", "avg_ci_width")],
      row.names = FALSE)

## ======================  7. FIGURE  ========================================

perf$Scenario <- factor(
  sprintf("%s\nrho(Z1,W) = %.2f", cia_short[as.character(perf$rho_ZW)], perf$rho_ZW),
  levels = sprintf("%s\nrho(Z1,W) = %.2f", cia_short[as.character(rho_ZW_values)], rho_ZW_values))
truth_pc <- unique(perf[, c("Scenario", "pc_XY", "b1_true")])

## Single plot, 4 panels (one per rho_ZW scenario). x = prior mean
## (0.2 -> 0.8), y = estimated slope. Point = mean estimate; vertical error
## bar = 95% CI (mean +/- 1.96 x empirical SE, same SE definition as Figure 2
## in 01_comparison_all_methods.R). Dashed horizontal = true beta1.
z975 <- stats::qnorm(0.975)
perf$ci_lo <- perf$mean_est - z975 * perf$emp_se
perf$ci_hi <- perf$mean_est + z975 * perf$emp_se

g <- ggplot(perf, aes(prior_mu, mean_est)) +
  geom_hline(data = truth_pc, aes(yintercept = b1_true),
             linetype = "dashed", colour = "grey15", linewidth = 0.4) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.03,
                linewidth = 0.6, colour = "black") +
  geom_point(size = 1.8, colour = "black") +
  facet_wrap(~ Scenario, nrow = 1) +
  scale_x_continuous(breaks = PRIOR_MU_GRID) +
  labs(x = expression(paste("NIBAS prior mean for ", rho, "(X,Y|Z1", ",Z2", ",Z3", ")")),
       y = expression("Estimated slope  " * hat(beta)[1]))+
  theme_bw(base_size = 10) +
  theme(strip.text = element_text(size = 8),
        panel.grid.minor = element_blank())

ggsave("prior_sensitivity.png", g, width = 30, height = 11, units = "cm", dpi = 600)
cat("\nFigure written: prior_sensitivity.png\n")
################################################################################
