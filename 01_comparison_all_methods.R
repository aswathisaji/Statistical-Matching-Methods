################################################################################
# Comparison of Statistical Matching Methods under Varying CIA Violation
# (Regression imputation, Hot Deck, Multiple Imputation, NIBAS) -- continuous Y
#
# Reproduces Figure 2 (and the corresponding rows of Supplementary Table S1)
# in: Saji, A., Thomas, T., Ghosh, S. "A Comparative Evaluation of Statistical
# Matching Techniques for Data Integration with an Extension."
#
# ------------------------------------------------------------------------------
# DATA-GENERATING MECHANISM
#   Z, U, V ~ iid N(0, 1)                     (observed matching variables)
#   W | Z   ~ N(rho_ZW * Z, 1 - rho_ZW^2)      (unobserved confounder)
#   X = a_XZ*Z + a_XU*U + a_XV*V + a_XW*W + e_X
#   Y = b_YZ*Z + b_YU*U + b_YV*V + b_YW*W + e_Y,    e_X, e_Y ~ iid N(0, 1)
#
#   File A = (Y, Z, U, V), n1 = 100,000 rows (X withheld)
#   File B = (X, Z, U, V), n2 = 100,000 rows (Y withheld)
#   W is never observed in either file. rho_ZW controls how well (Z, U, V)
#   capture its influence on X and Y, i.e. how badly the Conditional
#   Independence Assumption (CIA) is violated: rho_ZW = 0.99 is close to CIA,
#   rho_ZW = 0 is the strongest violation considered.
#
# ESTIMAND
#   beta_1, the slope of the linear regression of Y on X. Its true value is
#   available in closed form from the DGM coefficients (b1_true_analytic()).
#
# METHODS (see manuscript Section 3)
#   Regression  - single imputation of X from a linear model fit on File B
#   Hot Deck    - 1-nearest-neighbour donor imputation (Euclidean distance on
#                 Z, U, V)
#   MI          - m = 100 Bayesian-linear-regression imputations of X, pooled
#                 with Rubin's combining rules
#   NIBAS       - as MI, but the unidentifiable partial correlation
#                 rho(X,Y|Z,U,V) is drawn from its prior afresh at every one
#                 of the m imputations (see draw_r() inside fit_nibas())
#
# REPRODUCIBILITY
#   A single RNG stream (seed = 123, default RNG kind) runs serially across
#   the four CIA scenarios and all four methods -- there is no per-scenario
#   or per-method reseeding. This exact order must be preserved: running the
#   scenarios in a different order, in parallel, or under a different RNG
#   kind will desynchronise the stream and will not reproduce the published
#   figure, even with the same seed.
#
# RUNTIME
#   The full simulation (4 scenarios x 200 replications x 4 methods, with
#   N = 100,000 per file and m = 100 imputations for MI/NIBAS) takes several
#   hours on a single core -- it is run serially on purpose (see above).
#   Results are cached to RDS_CACHE after the first run; delete that file,
#   or set FORCE_RERUN <- TRUE below, to regenerate it from scratch.
#
# OUTPUTS (written to the working directory)
#   comparison_all_methods_seed123_raw.rds      - cached simulation draws
#   comparison_all_methods_raw_replications.csv - per-replicate audit trail
#   comparison_all_methods_performance.csv      - bias / RMSE / coverage table
#   comparison_all_methods.png                  - Figure 2
#
# REQUIRES: MASS, ggplot2, ggtext
#   install.packages(c("MASS", "ggplot2", "ggtext"))
# OPTIONAL: FNN, for fast nearest-neighbour search (install.packages("FNN"));
#   a brute-force fallback is used automatically if it is not installed.
################################################################################

## ======================  0. CONFIGURATION  ==================================

FORCE_RERUN <- FALSE
RDS_CACHE   <- "comparison_all_methods_seed123_raw.rds"

N_SIM <- 200                # replications per scenario, as reported in the paper
M_IMP <- 100                 # imputations per replicate, for MI and NIBAS
N1    <- 100000              # File A size
N2    <- 100000              # File B size
SEED  <- 123

rho_ZW_values <- c(0.00, 0.50, 0.75, 0.99)   # CIA-violation scenarios

# DGM coefficients
a_XZ <- 1.0; a_XU <- 0.3; a_XV <- -0.2; a_XW <- 1.0
b_YZ <- 1.0; b_YU <- -0.3; b_YV <- 0.2; b_YW <- 1.0

# NIBAS prior on the unidentified partial correlation rho(X, Y | Z, U, V)
PRIOR_MU <- 0.5
PRIOR_SD <- 0.10


## ======================  1. DEPENDENCIES  ===================================

suppressPackageStartupMessages({ library(MASS); library(ggplot2); library(ggtext) })
HAVE_FNN <- requireNamespace("FNN", quietly = TRUE)   # fast k-d-tree NN search --
                                                       # recommended at N1 = N2 = 100,000
                                                       # (the brute-force fallback is
                                                       # correct but slow, ~150 sec/call)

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

## large-sample check of the true slope (not used by the cached run below;
## kept for anyone who wants to verify b1_true_analytic() by simulation) ----
true_b1_mc <- function(rho_ZW, n = 2e6) {
  Z <- stats::rnorm(n); U <- stats::rnorm(n); V <- stats::rnorm(n)
  W <- rho_ZW * Z + sqrt(1 - rho_ZW^2) * stats::rnorm(n)
  X <- a_XZ * Z + a_XU * U + a_XV * V + a_XW * W + stats::rnorm(n)
  Y <- b_YZ * Z + b_YU * U + b_YV * V + b_YW * W + stats::rnorm(n)
  unname(stats::coef(stats::lm(Y ~ X))[2])
}

## ======================  3. METHOD IMPLEMENTATIONS  ========================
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
    # Draw order (sY, sX, aD, bD) must stay fixed -- it is what the RNG
    # stream was matched against when Figure 2 was produced.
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

## ======================  4. ONE SCENARIO  =================================

safe_fit <- function(expr) {
  out <- tryCatch(expr, error = function(e) NULL)
  if (is.null(out) || any(!is.finite(out[c("est", "se")])))
    return(c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, df = NA_real_))
  out
}

run_scenario <- function(rho_ZW, n_sim, b1_true) {
  # No set.seed() here -- a single continuous RNG stream runs across all 4
  # scenarios, seeded once at SEED = 123 before this is first called (see
  # Section 5 below). Do not reseed per scenario.
  pc <- partial_rho(rho_ZW)
  methods <- list(
    "Regression" = function(A, B) fit_regression(A, B),
    "Hot Deck"   = function(A, B) fit_hotdeck(A, B),
    "MI"         = function(A, B) fit_MI(A, B),
    "NIBAS"      = function(A, B) fit_nibas(A, B, PRIOR_MU)   # prior mean = PRIOR_MU (0.5)
  )
  recs <- vector("list", n_sim)
  for (s in seq_len(n_sim)) {
    d <- gen_data(rho_ZW)
    recs[[s]] <- do.call(rbind, lapply(names(methods), function(mn) {
      r <- safe_fit(methods[[mn]](d$A, d$B))
      data.frame(rho_ZW = rho_ZW, pc_XY = pc, b1_true = b1_true,
                 CIA_status = cia_status(pc),
                 method = mn, rep = s,
                 est = unname(r["est"]), se = unname(r["se"]),
                 covered = as.integer(r["lo"] <= b1_true & b1_true <= r["hi"]),
                 ci_width = unname(r["hi"] - r["lo"]),
                 stringsAsFactors = FALSE)
    }))
  }
  do.call(rbind, recs)
}

################################################################################
## ======================  5. SIMULATION (cached)  ==========================
## This is the only slow part. Everything below it (raw audit CSV,
## performance table, figure) is cheap and re-derives from rep_level/b1_truth
## every time the script is run.
################################################################################

if (file.exists(RDS_CACHE) && !FORCE_RERUN) {
  cat(sprintf("Loading cached simulation from %s (set FORCE_RERUN <- TRUE to redo it)\n", RDS_CACHE))
  cached    <- readRDS(RDS_CACHE)
  rep_level <- cached$rep_level
  b1_truth  <- cached$b1_truth
} else {
  cat(sprintf("Comparison of methods -- seed = %d, serial\n  %d scenarios x N_SIM = %d x 4 methods, N1 = N2 = %d\n\n",
              SEED, length(rho_ZW_values), N_SIM, N1))

  # Analytic truth (closed form) -- computed before any random draws are
  # taken, so it never perturbs the RNG stream seeded below.
  truth_tab <- data.frame(
    rho_ZW    = rho_ZW_values,
    pc_XY     = round(partial_rho(rho_ZW_values), 4),
    CIA_status = cia_status(partial_rho(rho_ZW_values)),
    b1_analytic = round(b1_true_analytic(rho_ZW_values), 4)
  )
  cat("True slope (analytic, closed form):\n")
  print(truth_tab, row.names = FALSE)
  cat("\n")
  b1_truth <- setNames(round(b1_true_analytic(rho_ZW_values), 4), as.character(rho_ZW_values))

  set.seed(SEED)   # single continuous stream from here on, across all 4 scenarios
  t0 <- Sys.time()
  rep_level <- do.call(rbind, lapply(seq_along(rho_ZW_values), function(i) {
    cat(sprintf("  scenario %d/%d : rho_ZW = %.2f\n", i, length(rho_ZW_values),
                rho_ZW_values[i]))
    run_scenario(rho_ZW_values[i], N_SIM, b1_truth[as.character(rho_ZW_values[i])])
  }))
  cat(sprintf("\nElapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  saveRDS(list(rep_level = rep_level, b1_truth = b1_truth), RDS_CACHE)
  cat(sprintf("Cached: %s (reload instead of re-running next time)\n", RDS_CACHE))
}

## ---------------------------- raw replication-level audit -------------------
raw_cont <- data.frame(
  rho_ZW = rep_level$rho_ZW, CIA_status = rep_level$CIA_status,
  Method = rep_level$method, Rep = rep_level$rep,
  True_b1 = round(rep_level$b1_true, 4),
  Estimate = round(rep_level$est, 6), SE = round(rep_level$se, 6),
  Covered = rep_level$covered, stringsAsFactors = FALSE)
raw_cont <- raw_cont[order(raw_cont$rho_ZW, raw_cont$Method, raw_cont$Rep), ]
write.csv(raw_cont, "comparison_all_methods_raw_replications.csv", row.names = FALSE)
cat(sprintf("Saved: comparison_all_methods_raw_replications.csv (%d rows)\n", nrow(raw_cont)))

## ======================  6. PERFORMANCE + MCSE  ===========================

perf_one <- function(d) {
  truth <- d$b1_true[1]; ok <- !is.na(d$est)
  est <- d$est[ok]; se <- d$se[ok]; cov <- d$covered[ok]; wid <- d$ci_width[ok]
  R <- length(est)
  bias <- mean(est - truth); emp <- stats::sd(est)
  rmse <- sqrt(mean((est - truth)^2)); coverage <- mean(cov)
  data.frame(
    rho_ZW = d$rho_ZW[1], pc_XY = round(d$pc_XY[1], 4),
    CIA_status = d$CIA_status[1], b1_true = round(truth, 4),
    method = d$method[1], n_conv = R, n_fail = sum(!ok),
    mean_est = mean(est),
    bias = bias, bias_mcse = emp / sqrt(R), rel_bias_pct = 100 * bias / truth,
    emp_se = emp, emp_se_mcse = emp / sqrt(2 * (R - 1)),
    avg_model_se = mean(se), se_ratio = mean(se) / emp,
    rmse = rmse, rmse_mcse = stats::sd((est - truth)^2) / (2 * rmse * sqrt(R)),
    coverage = coverage, coverage_mcse = sqrt(coverage * (1 - coverage) / R),
    avg_ci_width = mean(wid), stringsAsFactors = FALSE)
}

mlev <- c("Regression", "Hot Deck", "MI", "NIBAS")
grp  <- with(rep_level, interaction(rho_ZW, method, drop = TRUE))
perf <- do.call(rbind, lapply(split(rep_level, grp), perf_one)); rownames(perf) <- NULL
perf$method <- factor(perf$method, levels = mlev)
perf <- perf[order(perf$rho_ZW, perf$method), ]

num <- sapply(perf, is.numeric); pp <- perf; pp[num] <- lapply(pp[num], round, 4)
write.csv(pp, "comparison_all_methods_performance.csv", row.names = FALSE)
cat("\nSaved: comparison_all_methods_performance.csv (bias / RMSE / coverage by method and scenario)\n")
cat(sprintf("\n===============  PERFORMANCE  (N1 = N2 = %d)  ===============\n", N1))
print(pp[, c("rho_ZW", "CIA_status", "b1_true", "method",
             "mean_est","emp_se","bias", "rmse", "coverage")],
      row.names = FALSE)

## ======================  7. FIGURE 2  ======================================
## Forest plot of the estimated slope by method, one panel per CIA scenario.

fig <- perf
fig$Method <- factor(as.character(fig$method),
                     levels = rev(c("Regression", "Hot Deck", "MI", "NIBAS")))  # Regression at top

cia_word <- c("0"    = "Conditional Dependence",
              "0.5"  = "Moderate Conditional Dependence",
              "0.75" = "Low Conditional Dependence",
              "0.99" = "Conditional Independence")
mk_panel <- function(rho) sprintf("%s<br>rho(Z1,W) = %.2f",
                                  cia_word[as.character(rho)], rho)

fig$panel <- factor(mk_panel(fig$rho_ZW),
                    levels = mk_panel(sort(unique(fig$rho_ZW))))

z975 <- stats::qnorm(0.975)
fig$lo <- fig$mean_est - z975 * fig$emp_se
fig$hi <- fig$mean_est + z975 * fig$emp_se

truth_lines <- unique(fig[, c("panel", "b1_true")])

g_fig2 <- ggplot(fig, aes(x = mean_est, y = Method)) +
  geom_vline(data = truth_lines, aes(xintercept = b1_true),
             linetype = "dashed", colour = "black", linewidth = 0.45) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                width = 0.15, linewidth = 0.6, colour = "black") +
  geom_point(size = 1.8, colour = "black", shape = 16) +
  facet_wrap(~ panel, ncol = 2, scales = "free_x") +   # free x-axis per panel
  scale_x_continuous(expand = expansion(mult = 0.08)) +
  labs(x = "Estimated Slope", y = NULL) +
  theme_bw(base_size = 11) +
  theme(
    legend.position    = "none",
    strip.background   = element_rect(fill = "grey85"),
    strip.text         = element_markdown(colour = "black", face = "bold", size = 8.5),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.spacing.x    = unit(1.6, "lines"),   # separate the two columns so x labels don't collide
    axis.text.y        = element_text(size = 10),
    axis.text.x        = element_text(size = 9)
  )

ggsave(
  "comparison_all_methods.png",
  plot = g_fig2,
  width = 35,
  height = 20,
  units = "cm",
  dpi = 600,
  limitsize = TRUE
)
cat("Figure written: comparison_all_methods.png\n")
