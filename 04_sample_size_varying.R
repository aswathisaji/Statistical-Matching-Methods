################################################################################
# Sample-Size Sensitivity -- Regression, Hot Deck, MI, NIBAS (continuous Y)
#
# Reproduces Supplementary Figure S1 in: Saji, A., Thomas, T., Ghosh, S.
# "A Comparative Evaluation of Statistical Matching Techniques for Data
# Integration with an Extension."
#
# Asks: how does each method's estimate and its 95% band behave as the file
# size (n1 = n2) grows? Method implementations and the data-generating
# mechanism are identical to 01_comparison_all_methods.R; this script simply
# re-runs them across a grid of sample sizes instead of a single one.
#
# ------------------------------------------------------------------------------
# DATA-GENERATING MECHANISM -- identical to 01_comparison_all_methods.R
#   Z, U, V ~ iid N(0, 1); W | Z ~ N(rho_ZW * Z, 1 - rho_ZW^2)   (omitted)
#   X = a_XZ*Z + a_XU*U + a_XV*V + a_XW*W + e_X
#   Y = b_YZ*Z + b_YU*U + b_YV*V + b_YW*W + e_Y,   e_X, e_Y ~ iid N(0, 1)
#
# Sample size n (= n1 = n2, File A / File B size) is swept from 2,000 to
# 50,000, over the same four rho_ZW (CIA-violation) scenarios and the same
# four methods as 01_comparison_all_methods.R, with M_IMP = 100 imputations
# for MI/NIBAS throughout. The true slope is the closed-form analytic value
# (b1_true_analytic()): bias is a property of (method x scenario) only and
# does not depend on n -- only the width of the 95% band (empirical SE)
# shrinks as n grows.
#
# REPRODUCIBILITY
#   The simulation is parallelised over all 28 (scenario, sample-size) grid
#   cells, but each cell seeds its own RNG stream explicitly in run_cell()
#   via set.seed(seed), so results are identical regardless of the number of
#   cores used, or whether PARALLEL is left TRUE or set to FALSE.
#
# RUNTIME
#   4 scenarios x 7 sample sizes x N_SIM = 200 x 4 methods, parallelised over
#   all 28 grid cells (most of which use far fewer than the N = 100,000 rows
#   of the main comparison) -- well under an hour on a multi-core machine.
#   Results are cached to RDS_CACHE after the first run; delete that file,
#   or set FORCE_RERUN <- TRUE below, to regenerate it from scratch.
#
# OUTPUTS (written to the working directory)
#   sample_size_varying_raw.rds              - cached simulation draws
#   sample_size_varying_raw_replications.csv - per-replicate audit trail
#   sample_size_varying_performance.csv      - bias / RMSE / coverage table
#   sample_size_varying.png                  - Supplementary Figure S1
#
# REQUIRES: MASS, ggplot2
#   install.packages(c("MASS", "ggplot2"))
# OPTIONAL: FNN, for fast nearest-neighbour search (install.packages("FNN"));
#   a brute-force fallback is used automatically if it is not installed.
################################################################################

## ======================  0. CONFIGURATION  ==================================

FORCE_RERUN <- FALSE
RDS_CACHE   <- "sample_size_varying_raw.rds"

N_SIM    <- 200             # replications per (scenario, n) cell, as reported in the paper
M_IMP    <- 100
SEED     <- 2026
PARALLEL <- TRUE            # parallelise across the 28 grid cells; see REPRODUCIBILITY above

N_GRID        <- c(2000, 5000, 10000, 20000, 30000, 40000, 50000)
rho_ZW_values <- c(0.00, 0.50, 0.75, 0.99)

# DGM coefficients
a_XZ <- 1.0; a_XU <- 0.3; a_XV <- -0.2; a_XW <- 1.0
b_YZ <- 1.0; b_YU <- -0.3; b_YV <- 0.2; b_YW <- 1.0

# NIBAS prior on the unidentified partial correlation rho(X, Y | Z, U, V)
PRIOR_MU <- 0.5
PRIOR_SD <- 0.10

## ======================  1. DEPENDENCIES  ===================================

suppressPackageStartupMessages({ library(MASS); library(ggplot2) })
if (PARALLEL && !requireNamespace("parallel", quietly = TRUE)) {
  message("package 'parallel' not available -- running serially"); PARALLEL <- FALSE
}
if (PARALLEL) RNGkind("L'Ecuyer-CMRG")
HAVE_FNN <- requireNamespace("FNN", quietly = TRUE)   # fast k-d-tree NN for large n

## closed-form quantities ---------------------------------------------------
partial_rho <- function(rho_ZW) {
  vW  <- 1 - rho_ZW^2
  cov <- a_XW * b_YW * vW
  vX  <- a_XW^2 * vW + 1
  vY  <- b_YW^2 * vW + 1
  cov / sqrt(vX * vY)
}
b1_true_analytic <- function(rho_ZW) {
  cxy <- (1 + rho_ZW)^2 + a_XU * b_YU + a_XV * b_YV + (1 - rho_ZW^2)
  vx  <- (1 + rho_ZW)^2 + a_XU^2 + a_XV^2 + (1 - rho_ZW^2) + 1
  cxy / vx
}
cia_status <- function(pc) {
  ifelse(pc < 0.05, "CIA holds",
  ifelse(pc < 0.20, "Mildly violated",
  ifelse(pc < 0.40, "Moderately violated", "Strongly violated")))
}
# Panel-label wording -- must match 01_comparison_all_methods.R and
# 03_prior_sensitivity.R exactly, since the three figures are read together.
cia_word <- c("0"    = "Conditional Dependence",
              "0.5"  = "Moderate Conditional Dependence",
              "0.75" = "Low Conditional Dependence",
              "0.99" = "Conditional Independence")

## ======================  2. DATA-GENERATING MECHANISM  =====================

gen_data <- function(rho_ZW, n1, n2) {
  n <- n1 + n2
  Z <- stats::rnorm(n); U <- stats::rnorm(n); V <- stats::rnorm(n)
  W <- rho_ZW * Z + sqrt(1 - rho_ZW^2) * stats::rnorm(n)
  X <- a_XZ * Z + a_XU * U + a_XV * V + a_XW * W + stats::rnorm(n)
  Y <- b_YZ * Z + b_YU * U + b_YV * V + b_YW * W + stats::rnorm(n)
  iA <- 1:n1; iB <- (n1 + 1):n
  list(A = data.frame(Y = Y[iA], Z = Z[iA], U = U[iA], V = V[iA]),
       B = data.frame(X = X[iB], Z = Z[iB], U = U[iB], V = V[iB]))
}

## ======================  3. METHOD IMPLEMENTATIONS  ========================
## Identical to 01_comparison_all_methods.R.
## Each fit_*() returns c(est, se, lo, hi, df) for b1 = slope of Y on X.

pool_rubin <- function(q, u) {
  m <- length(q); qbar <- mean(q); ubar <- mean(u)
  b <- if (m > 1) stats::var(q) else 0
  tvar <- ubar + (1 + 1 / m) * b
  lambda <- (1 + 1 / m) * b / tvar
  df <- if (is.finite(lambda) && lambda > 0) (m - 1) / lambda^2 else 1e6
  se <- sqrt(tvar); tcrit <- stats::qt(0.975, df)
  c(est = qbar, se = se, lo = qbar - tcrit * se, hi = qbar + tcrit * se, df = df)
}

slope_ci <- function(y, xi, normal = TRUE) {
  fit <- stats::lm(y ~ xi)
  est <- unname(stats::coef(fit)[2]); se <- sqrt(stats::vcov(fit)[2, 2])
  df  <- if (normal) Inf else fit$df.residual
  crit <- if (is.finite(df)) stats::qt(0.975, df) else stats::qnorm(0.975)
  c(est = est, se = se, lo = est - crit * se, hi = est + crit * se, df = df)
}

draw_r <- function(mu, sd = PRIOR_SD) {
  for (t in 1:2000) {
    r <- stats::rnorm(1, mu, sd)
    if (r > 0 && r < 0.999) return(r)
  }
  min(max(mu, 1e-3), 0.999)
}

fit_regression <- function(A, B) {
  f  <- stats::lm(X ~ Z + U + V, data = B)
  xi <- as.numeric(stats::predict(f, newdata = A))
  slope_ci(A$Y, xi, normal = FALSE)
}

fit_hotdeck <- function(A, B) {
  SA <- as.matrix(A[, c("Z", "U", "V")])       # plain Euclidean, equal weights
  SB <- as.matrix(B[, c("Z", "U", "V")])
  if (HAVE_FNN) {
    nn <- FNN::get.knnx(SB, SA, k = 1, algorithm = "kd_tree")$nn.index[, 1]
  } else {
    bsq <- rowSums(SB^2); nn <- integer(nrow(SA))   # brute-force fallback
    for (st in seq(1, nrow(SA), by = 1000)) {
      id <- st:min(st + 999, nrow(SA))
      d2 <- outer(rowSums(SA[id, , drop = FALSE]^2), bsq, "+") -
        2 * SA[id, , drop = FALSE] %*% t(SB)
      nn[id] <- max.col(-d2, ties.method = "first")
    }
  }
  slope_ci(A$Y, B$X[nn], normal = FALSE)
}

fit_MI <- function(A, B, m = M_IMP) {
  nB <- nrow(B); p <- 4L
  f  <- stats::lm(X ~ Z + U + V, data = B)
  bH <- stats::coef(f); s2 <- summary(f)$sigma^2
  Vb <- chol2inv(chol(crossprod(stats::model.matrix(f))))
  MMa <- stats::model.matrix(~ Z + U + V, data = A)
  q <- u <- numeric(m)
  for (j in seq_len(m)) {
    sX <- sqrt(s2 * (nB - p) / stats::rchisq(1, nB - p))
    bD <- MASS::mvrnorm(1, bH, sX^2 * Vb)
    xi <- stats::rnorm(nrow(A), as.numeric(MMa %*% bD), sX)
    ci <- slope_ci(A$Y, xi); q[j] <- ci["est"]; u[j] <- ci["se"]^2
  }
  pool_rubin(q, u)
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
    sY <- sqrt(s2Y * (nA - p) / stats::rchisq(1, nA - p))
    sX <- sqrt(s2X * (nB - p) / stats::rchisq(1, nB - p))
    aD <- MASS::mvrnorm(1, aH, sY^2 * VBy)
    bD <- MASS::mvrnorm(1, bH, sX^2 * VBx)
    r  <- draw_r(prior_mu, prior_sd)             # rho(X,Y|Z,U,V) -- redrawn every imputation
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

## ======================  4. ONE (scenario x sample size) CELL  =============

run_cell <- function(rho_ZW, n, n_sim, seed, b1_true) {
  set.seed(seed)
  pc <- partial_rho(rho_ZW)
  methods <- list(
    "Regression" = function(A, B) fit_regression(A, B),
    "Hot Deck"   = function(A, B) fit_hotdeck(A, B),
    "MI"         = function(A, B) fit_MI(A, B),
    "NIBAS"      = function(A, B) fit_nibas(A, B, PRIOR_MU)
  )
  recs <- vector("list", n_sim)
  for (s in seq_len(n_sim)) {
    d <- gen_data(rho_ZW, n1 = n, n2 = n)
    recs[[s]] <- do.call(rbind, lapply(names(methods), function(mn) {
      r <- safe_fit(methods[[mn]](d$A, d$B))
      data.frame(rho_ZW = rho_ZW, n = n, pc_XY = pc,
                 CIA_status = cia_status(pc), b1_true = b1_true,
                 method = mn, rep = s,
                 est = unname(r["est"]), se = unname(r["se"]),
                 covered = as.integer(r["lo"] <= b1_true & b1_true <= r["hi"]),
                 stringsAsFactors = FALSE)
    }))
  }
  do.call(rbind, recs)
}

################################################################################
## ======================  5. SIMULATION (cached)  ===========================
## The only slow part. Everything below (raw audit CSV, performance/MCSE
## table, figure) is cheap and re-derives from rep_level/b1_truth every time.
################################################################################

if (file.exists(RDS_CACHE) && !FORCE_RERUN) {
  cat(sprintf("Loading cached simulation from %s (set FORCE_RERUN <- TRUE to redo it)\n", RDS_CACHE))
  cached    <- readRDS(RDS_CACHE)
  rep_level <- cached$rep_level
  b1_truth  <- cached$b1_truth
} else {
  b1_truth <- setNames(b1_true_analytic(rho_ZW_values), as.character(rho_ZW_values))
  truth_tab <- data.frame(rho_ZW = rho_ZW_values,
                          CIA = cia_word[as.character(rho_ZW_values)],
                          pc_XY = round(partial_rho(rho_ZW_values), 4),
                          b1_true = round(b1_truth, 4))
  cat("True slope (analytic, closed form):\n")
  print(truth_tab, row.names = FALSE); cat("\n")

  grid <- expand.grid(rho_ZW = rho_ZW_values, n = N_GRID)
  grid <- grid[order(grid$rho_ZW, grid$n), ]; rownames(grid) <- NULL
  grid$seed <- SEED + seq_len(nrow(grid))

  cat(sprintf("Sample-size sweep: %d scenarios x %d sizes x 4 methods x N_SIM=%d\n\n",
              length(rho_ZW_values), length(N_GRID), N_SIM))

  t0 <- Sys.time()
  run_one <- function(i) {
    cat(sprintf("  cell %2d/%d : rho_ZW = %.2f  n = %d\n",
                i, nrow(grid), grid$rho_ZW[i], grid$n[i]))
    run_cell(grid$rho_ZW[i], grid$n[i], N_SIM, grid$seed[i],
             b1_truth[as.character(grid$rho_ZW[i])])
  }
  rep_level <- if (PARALLEL) {
    do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), run_one,
            mc.cores = max(1L, parallel::detectCores() - 1L), mc.set.seed = TRUE))
  } else do.call(rbind, lapply(seq_len(nrow(grid)), run_one))
  cat(sprintf("\nElapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  saveRDS(list(rep_level = rep_level, b1_truth = b1_truth), RDS_CACHE)
  cat(sprintf("Cached: %s (reload instead of re-running next time)\n", RDS_CACHE))
}

## ---------------------------- raw replication-level audit -------------------
raw_ss <- data.frame(
  rho_ZW = rep_level$rho_ZW, CIA_status = rep_level$CIA_status, n = rep_level$n,
  Method = rep_level$method, Rep = rep_level$rep,
  True_b1 = round(rep_level$b1_true, 4),
  Estimate = round(rep_level$est, 6), SE = round(rep_level$se, 6),
  Covered = rep_level$covered, stringsAsFactors = FALSE)
raw_ss <- raw_ss[order(raw_ss$rho_ZW, raw_ss$n, raw_ss$Method, raw_ss$Rep), ]
write.csv(raw_ss, "sample_size_varying_raw_replications.csv", row.names = FALSE)
cat(sprintf("Saved: sample_size_varying_raw_replications.csv (%d rows)\n", nrow(raw_ss)))

## ======================  6. PERFORMANCE + MCSE  ============================

perf_one <- function(d) {
  truth <- d$b1_true[1]; ok <- !is.na(d$est)
  est <- d$est[ok]; se <- d$se[ok]; cov <- d$covered[ok]; R <- length(est)
  m <- mean(est); emp <- stats::sd(est)
  bias <- mean(est - truth); rmse <- sqrt(mean((est - truth)^2)); coverage <- mean(cov)
  data.frame(
    rho_ZW = d$rho_ZW[1], n = d$n[1], pc_XY = round(d$pc_XY[1], 4),
    CIA_status = d$CIA_status[1], b1_true = truth, method = d$method[1],
    n_conv = R, n_fail = sum(!ok),
    mean_est = m, bias = bias, bias_mcse = emp / sqrt(R),
    rel_bias_pct = 100 * bias / truth,
    emp_se = emp, emp_se_mcse = emp / sqrt(2 * (R - 1)),
    avg_model_se = mean(se), se_ratio = mean(se) / emp,
    rmse = rmse, rmse_mcse = stats::sd((est - truth)^2) / (2 * rmse * sqrt(R)),
    coverage = coverage, coverage_mcse = sqrt(coverage * (1 - coverage) / R),
    ci_lo = m - 1.96 * emp, ci_hi = m + 1.96 * emp, ci_hw = 1.96 * emp,
    stringsAsFactors = FALSE)
}

grp  <- with(rep_level, interaction(rho_ZW, n, method, drop = TRUE))
perf <- do.call(rbind, lapply(split(rep_level, grp), perf_one)); rownames(perf) <- NULL
perf$method <- factor(perf$method, levels = c("Regression", "Hot Deck", "MI", "NIBAS"))
perf <- perf[order(perf$rho_ZW, perf$method, perf$n), ]

show <- perf
show[sapply(show, is.numeric)] <- lapply(show[sapply(show, is.numeric)], round, 4)

## Saved BEFORE plotting, on purpose: everything the figure needs (mean_est,
## ci_lo/ci_hi, b1_true) is safely on disk even if the ggplot step fails, and
## the plot can be redone from this CSV alone with no re-simulation.
write.csv(show, "sample_size_varying_performance.csv", row.names = FALSE)
cat("\nSaved: sample_size_varying_performance.csv (everything the figure below needs)\n")

cat("\n==================  PERFORMANCE  ==================\n")
print(show[, c("rho_ZW", "n", "CIA_status", "method", "b1_true", "mean_est",
               "bias", "rel_bias_pct", "emp_se", "ci_hw", "coverage", "rmse")],
      row.names = FALSE)

## ======================  7. FIGURE  ========================================
## Small multiples: method (rows) x CIA scenario (columns). Each panel: mean
## estimate (line + points) with its 95% band (ribbon, mean +/- 1.96 x
## empirical SE -- same SE definition as Figure 2), and the true beta1 for
## that scenario (dashed). x = sample size, log scale, so the 1/sqrt(n)
## narrowing of the band is easy to read.

perf$Method <- factor(perf$method, levels = c("Regression", "Hot Deck", "MI", "NIBAS"))
mk_panel <- function(rho) sprintf("%s\nrho(Z1,W) = %.2f", cia_word[as.character(rho)], rho)
perf$Scenario <- factor(mk_panel(perf$rho_ZW), levels = mk_panel(rho_ZW_values))
truth_df <- unique(perf[, c("Scenario", "Method", "b1_true")])

col_est <- "#1F6FEB"
g <- ggplot(perf, aes(n, mean_est)) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), fill = col_est, alpha = 0.16) +
  geom_hline(data = truth_df, aes(yintercept = b1_true),
             linetype = "dashed", colour = "grey15", linewidth = 0.4) +
  geom_line(colour = col_est, linewidth = 0.7) +
  geom_point(colour = col_est, size = 1.1) +
  scale_x_log10(breaks = N_GRID, labels = paste0(N_GRID / 1000, "k")) +
  facet_grid(Method ~ Scenario, scales = "free_y", switch = "y") +
  labs(x = "Sample size", y = expression("Estimated slope  " * hat(beta)[1])) +
  theme_bw(base_size = 10) +
  theme(
    strip.background   = element_rect(fill = "grey85"),
    strip.text         = element_text(face = "bold", size = 8, colour = "black"),
    strip.placement    = "outside",
    panel.grid.minor   = element_blank(),
    panel.spacing      = unit(0.7, "lines"),
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 7))

ggsave("sample_size_varying.png", g, width = 34, height = 20, units = "cm", dpi = 600)
cat("\nFigure written: sample_size_varying.png\n")
################################################################################
