################################################################################
# NIBAS-Y2 vs Hot Deck -- binary outcome, probit throughout
#
# Reproduces Figure 3 (and the corresponding rows of Supplementary Table S2)
# in: Saji, A., Thomas, T., Ghosh, S. "A Comparative Evaluation of Statistical
# Matching Techniques for Data Integration with an Extension."
#
# ------------------------------------------------------------------------------
# DATA-GENERATING MECHANISM (Y kept binary through a latent Y*)
#   Z, U, V ~ iid N(0, 1)
#   W | Z   ~ N(rho_ZW * Z, 1 - rho_ZW^2)
#   X  = Z + 0.3 U - 0.2 V + W + e_X
#   Y* = Z - 0.3 U + 0.2 V + W + e_Y,     e_X, e_Y ~ iid N(0, 1)
#   Y  = 1{Y* < 0}
#   File A = (Y, Z, U, V), File B = (X, Z, U, V); matched on (Z, U, V); W
#   is never observed in either file and controls the degree of CIA
#   violation via rho_ZW, as in 01_comparison_all_methods.R.
#
# ESTIMAND
#   The probit-scale slope of Y on X. Its true value is obtained from a
#   single large reference sample of N_TRUTH = 1,000,000 rows (true_beta()).
#
# METHODS (see manuscript Section 5, "Extension of NIBAS to Binary Outcomes")
#   Hot Deck  - 1-nearest-neighbour donor imputation of X, then a probit fit
#               of Y on the completed X (single imputation)
#   NIBAS-Y2  - m = 100 imputations via the latent-variable probit extension
#               of NIBAS, pooled with Rubin's rules. The unidentifiable
#               partial correlation rho(X,Y*|Z,U,V) is drawn from its prior
#               afresh at every one of the m imputations (see draw_r() inside
#               nibas_rubin())
#
# REPRODUCIBILITY
#   Replications are embarrassingly parallel: each (scenario, replicate) job
#   seeds its own RNG stream explicitly in run_job() via set.seed(job$seed),
#   so results are identical regardless of the number of cores used (or
#   whether parallel::mclapply is available at all -- see RUNTIME below).
#
# RUNTIME
#   The full simulation (4 scenarios x 200 replications, N = 100,000 per
#   file, m = 100 imputations for NIBAS-Y2) takes roughly 45-60 minutes on
#   8 cores via parallel::mclapply(). mclapply() forks processes and is not
#   available on Windows; there it silently falls back to running the jobs
#   serially (correct, just slower). Results are cached to RDS_CACHE after
#   the first run; delete that file, or set FORCE_RERUN <- TRUE below, to
#   regenerate it from scratch.
#
# OUTPUTS (written to the working directory)
#   catnibas_vs_hotdeck_raw.rds              - cached simulation draws
#   catnibas_vs_hotdeck_raw_replications.csv - per-replicate audit trail
#   catnibas_vs_hotdeck_performance.csv      - bias / RMSE / coverage table
#   catnibas_vs_hotdeck.png                  - Figure 3
#
# REQUIRES: MASS, ggplot2, ggtext (base-R 'parallel' is used for mclapply())
#   install.packages(c("MASS", "ggplot2", "ggtext"))
# OPTIONAL: FNN, for fast nearest-neighbour search (install.packages("FNN"));
#   a brute-force fallback is used automatically if it is not installed.
################################################################################

suppressPackageStartupMessages({ library(MASS); library(ggplot2); library(ggtext); library(parallel) })
HAVE_FNN <- requireNamespace("FNN", quietly = TRUE)

FORCE_RERUN <- FALSE
RDS_CACHE   <- "catnibas_vs_hotdeck_raw.rds"

## ---------------------------- settings -------------------------------------
N1 <- 100000; N2 <- 100000
N_SIM    <- 200
M_IMP    <- 100
PRIOR_MU <- 0.5; PRIOR_SD <- 0.1      # prior on rho(X,Y*|Z,U,V), support (0, 1)
c_thresh <- 0
N_TRUTH  <- 1000000
SEED     <- 123
rho_ZW_values <- c(0.00, 0.50, 0.75, 0.99)

a_XZ <- 1.0; a_XU <- 0.3; a_XV <- -0.2; a_XW <- 1.0
b_YsZ <- 1.0; b_YsU <- -0.3; b_YsV <- 0.2; b_YsW <- 1.0

RNGkind("L'Ecuyer-CMRG")   # safe for use across forked processes
N_CORES <- max(1L, min(8L, detectCores() - 1L))

## ---------------------------- helpers --------------------------------------
partial_rho <- function(rho_ZW) {
  vW <- 1 - rho_ZW^2
  a_XW * b_YsW * vW / sqrt((a_XW^2 * vW + 1) * (b_YsW^2 * vW + 1))
}

cia_status <- function(pc) {
  ifelse(pc < 0.05, "CIA Holds",
  ifelse(pc < 0.20, "Mildly Violated",
  ifelse(pc < 0.40, "Moderately Violated", "Strongly Violated")))
}

rtruncnorm <- function(n, mu, sigma, lo = -Inf, hi = Inf) {
  plo <- pnorm((lo - mu) / sigma)
  phi <- pnorm((hi - mu) / sigma)
  u   <- pmax(pmin(runif(n, plo, phi), 1 - 1e-10), 1e-10)
  mu + sigma * qnorm(u)
}

# Prior: TruncNormal(mu, sd) on (0, 1) (rejection sampling; endpoints
# excluded for numerical stability of sqrt(1 - r^2))
draw_r <- function(mu, sd) {
  for (t in 1:5000) {
    r <- rnorm(1, mu, sd)
    if (r > 0 && r < 0.999) return(r)
  }
  min(max(mu, 0.001), 0.999)
}

gen_data <- function(rho_ZW, n1, n2) {
  n <- n1 + n2
  Z <- rnorm(n); U <- rnorm(n); V <- rnorm(n)
  W <- rho_ZW * Z + sqrt(1 - rho_ZW^2) * rnorm(n)
  X  <- a_XZ * Z + a_XU * U + a_XV * V + a_XW * W + rnorm(n)
  Ys <- b_YsZ * Z + b_YsU * U + b_YsV * V + b_YsW * W + rnorm(n)
  Y  <- as.integer(Ys < c_thresh)
  iA <- seq_len(n1); iB <- (n1 + 1):n
  list(A = data.frame(Y = Y[iA], Z = Z[iA], U = U[iA], V = V[iA]),
       B = data.frame(X = X[iB], Z = Z[iB], U = U[iB], V = V[iB]))
}

impute_hotdeck <- function(A, B) {
  sA <- cbind(A$Z, A$U, A$V)
  sB <- cbind(B$Z, B$U, B$V)
  if (HAVE_FNN) {
    nn <- FNN::get.knnx(sB, sA, k = 1, algorithm = "kd_tree")$nn.index[, 1]
  } else {
    nn <- sapply(seq_len(nrow(sA)), function(i) {
      which.min(rowSums(sweep(sB, 2, sA[i, ], "-")^2))
    })
  }
  B$X[nn]
}

## Hot Deck: single imputation, probit slope on the completed file A
hotdeck_estimate <- function(A, B) {
  X_hd <- impute_hotdeck(A, B)
  fit  <- tryCatch(glm(A$Y ~ X_hd, family = binomial(link = "probit")),
                   error = function(e) NULL)
  if (is.null(fit) || !is.finite(coef(fit)["X_hd"])) return(c(est = NA, se = NA))
  c(est = unname(coef(fit)["X_hd"]),
    se  = unname(sqrt(vcov(fit)["X_hd", "X_hd"])))
}

## NIBAS-Y2: m imputations pooled by Rubin's rules
nibas_rubin <- function(A, B, prior_mu, prior_sd, c_thresh, m = M_IMP) {
  nA <- nrow(A); nB <- nrow(B); p <- 4L
  fX  <- lm(X ~ Z + U + V, data = B)
  bH  <- coef(fX); s2X <- summary(fX)$sigma^2
  XtB <- crossprod(cbind(1, B$Z, B$U, B$V))
  fY  <- glm(Y ~ Z + U + V, data = A, family = binomial(link = "probit"))
  aH  <- coef(fY); I_aH <- vcov(fY)
  DA  <- cbind(1, A$Z, A$U, A$V)

  b <- u <- rep(NA_real_, m)
  for (j in seq_len(m)) {
    sX <- sqrt(s2X * (nB - p) / rchisq(1, nB - p))        # sigma_X draw
    bD <- MASS::mvrnorm(1, bH, sX^2 * solve(XtB))          # beta_X | sigma_X^2
    aD <- MASS::mvrnorm(1, aH, I_aH)                       # probit parameter draw
    r  <- draw_r(prior_mu, prior_sd)                       # rho(X,Y*|Z,U,V) -- redrawn every imputation
    # latent mean: P(Y=1|z) = Phi(z'aD) and Y = 1{Y* < c}  =>  E[Y*|z] = -z'aD
    mu_Ys <- -as.vector(DA %*% aD)
    Ystar <- ifelse(A$Y == 1,
                    rtruncnorm(nA, mu_Ys, 1, -Inf, c_thresh),
                    rtruncnorm(nA, mu_Ys, 1, c_thresh, Inf))
    cm <- as.vector(DA %*% bD) + sX * r * (Ystar - mu_Ys)
    xi <- rnorm(nA, cm, sX * sqrt(max(1 - r^2, 1e-10)))
    fit <- tryCatch(glm(A$Y ~ xi, family = binomial(link = "probit")),
                    error = function(e) NULL)
    if (!is.null(fit) && is.finite(coef(fit)["xi"]) && abs(coef(fit)["xi"]) < 20) {
      b[j] <- coef(fit)["xi"]
      u[j] <- vcov(fit)["xi", "xi"]
    }
  }
  ok <- is.finite(b) & is.finite(u)
  b <- b[ok]; u <- u[ok]; M <- length(b)
  qbar <- mean(b)
  Ubar <- mean(u)
  Bvar <- var(b)
  Tvar <- Ubar + (1 + 1 / M) * Bvar
  df   <- if (Bvar > 0) (M - 1) * (1 + Ubar / ((1 + 1 / M) * Bvar))^2 else Inf
  se   <- sqrt(Tvar)
  tcrit <- if (is.finite(df)) qt(0.975, df) else qnorm(0.975)
  c(est = qbar, se = se, lo = qbar - tcrit * se, hi = qbar + tcrit * se,
    df = df, m_eff = M)
}

run_job <- function(job) {
  set.seed(job$seed)
  d  <- gen_data(job$rho_ZW, N1, N2)
  hd <- hotdeck_estimate(d$A, d$B)
  nb <- nibas_rubin(d$A, d$B, PRIOR_MU, PRIOR_SD, c_thresh)
  c(rho_ZW = job$rho_ZW, rep = job$rep,
    hd_est = hd["est"], hd_se = hd["se"],
    nb_est = nb["est"], nb_se = nb["se"], nb_lo = nb["lo"], nb_hi = nb["hi"],
    nb_df = nb["df"], nb_m = nb["m_eff"])
}

## Returns the point estimate AND its own SE, from the N_TRUTH = 1,000,000 sample
true_beta <- function(rho_ZW, seed) {
  set.seed(seed)
  n <- N_TRUTH
  Z <- rnorm(n); U <- rnorm(n); V <- rnorm(n)
  W <- rho_ZW * Z + sqrt(1 - rho_ZW^2) * rnorm(n)
  X  <- a_XZ * Z + a_XU * U + a_XV * V + a_XW * W + rnorm(n)
  Ys <- b_YsZ * Z + b_YsU * U + b_YsV * V + b_YsW * W + rnorm(n)
  fit <- glm(as.integer(Ys < c_thresh) ~ X, family = binomial(link = "probit"))
  c(est = unname(coef(fit)["X"]), se = unname(sqrt(vcov(fit)["X", "X"])))
}

################################################################################
## ---------------------------- SIMULATION (cached) ---------------------------
## This is the only slow part. Everything below it (audit trail, performance
## table, figure) is cheap and re-derives from R/truths/truths_se every time
## the script is run.
################################################################################
if (file.exists(RDS_CACHE) && !FORCE_RERUN) {
  cat(sprintf("Loading cached simulation from %s (set FORCE_RERUN <- TRUE to redo it)\n", RDS_CACHE))
  cached    <- readRDS(RDS_CACHE)
  R         <- cached$R
  truths    <- cached$truths
  truths_se <- cached$truths_se
} else {
  cat("=====================================================\n")
  cat("NIBAS-Y2 vs Hot Deck -- probit, Rubin's rules, empirical-SE bars\n")
  cat(sprintf("N1=N2=%d | N_SIM=%d | M_IMP=%d | truth n=%d | cores=%d\n\n",
              N1, N_SIM, M_IMP, N_TRUTH, N_CORES))

  truth_fits <- vapply(seq_along(rho_ZW_values),
                       function(i) true_beta(rho_ZW_values[i], SEED + 10 + i),
                       numeric(2))
  truths    <- setNames(truth_fits["est", ], as.character(rho_ZW_values))
  truths_se <- setNames(truth_fits["se", ],  as.character(rho_ZW_values))
  cat("True beta1 by scenario (and its own SE, from the N=1,000,000 fit):\n")
  print(round(rbind(beta1 = truths, SE = truths_se), 6)); cat("\n")

  jobs <- unlist(lapply(seq_along(rho_ZW_values), function(i) {
    lapply(seq_len(N_SIM), function(s)
      list(rho_ZW = rho_ZW_values[i], rep = s, seed = SEED + 1000 * i + s))
  }), recursive = FALSE)

  t0 <- Sys.time()
  out <- mclapply(jobs, run_job, mc.cores = N_CORES, mc.set.seed = FALSE)
  cat(sprintf("Replications done: %d jobs in %.1f min\n", length(jobs),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  R <- as.data.frame(do.call(rbind, out))

  saveRDS(list(R = R, truths = truths, truths_se = truths_se), RDS_CACHE)
  cat(sprintf("Cached: %s (reload instead of re-running next time)\n", RDS_CACHE))
}

## ---------------------------- raw replication-level audit -------------------
cia_lab   <- setNames(cia_status(partial_rho(rho_ZW_values)), as.character(rho_ZW_values))
truth_vec <- truths[as.character(R$rho_ZW)]
hd_lo <- R$hd_est - 1.96 * R$hd_se
hd_hi <- R$hd_est + 1.96 * R$hd_se
raw <- rbind(
  data.frame(rho_ZW = R$rho_ZW, CIA_status = cia_lab[as.character(R$rho_ZW)],
             Method = "Hot Deck", Rep = R$rep, True_beta1 = round(truth_vec, 4),
             Estimate = round(R$hd_est, 6), SE = round(R$hd_se, 6),
             CI_lower = round(hd_lo, 6), CI_upper = round(hd_hi, 6),
             Covered = as.integer(hd_lo <= truth_vec & truth_vec <= hd_hi)),
  data.frame(rho_ZW = R$rho_ZW, CIA_status = cia_lab[as.character(R$rho_ZW)],
             Method = "NIBAS-Y2", Rep = R$rep, True_beta1 = round(truth_vec, 4),
             Estimate = round(R$nb_est, 6), SE = round(R$nb_se, 6),
             CI_lower = round(R$nb_lo, 6), CI_upper = round(R$nb_hi, 6),
             Covered = as.integer(R$nb_lo <= truth_vec & truth_vec <= R$nb_hi))
)
raw <- raw[order(raw$rho_ZW, raw$Method, raw$Rep), ]
write.csv(raw, "catnibas_vs_hotdeck_raw_replications.csv", row.names = FALSE)
cat(sprintf("Saved: catnibas_vs_hotdeck_raw_replications.csv (%d rows)\n", nrow(raw)))
chk <- aggregate(Covered ~ rho_ZW + Method, data = raw, FUN = mean)
cat("\nCross-check -- coverage recomputed directly from the raw file:\n")
print(chk, row.names = FALSE)

## ---------------------------- performance (for the figure) ------------------
summ <- function(est, se, lo, hi, truth) {
  ok <- is.finite(est)
  e  <- est[ok]; s <- se[ok]
  data.frame(
    Mean_beta1 = mean(e),
    Bias       = mean(e - truth),
    RMSE       = sqrt(mean((e - truth)^2)),
    SE         = sd(e),
    SE_model   = mean(s),
    CI_lower   = mean(e) - 1.96 * sd(e),
    CI_upper   = mean(e) + 1.96 * sd(e),
    Coverage   = mean(lo[ok] <= truth & truth <= hi[ok]),
    Robust_SD  = IQR(e) / 1.349,
    Max_abs_dev_from_median = max(abs(e - median(e))),
    n_fail     = sum(!ok))
}

results <- do.call(rbind, lapply(seq_along(rho_ZW_values), function(i) {
  rho <- rho_ZW_values[i]; tr <- truths[[i]]
  Ri  <- R[R$rho_ZW == rho, ]
  pc  <- partial_rho(rho)
  hd  <- summ(Ri$hd_est, Ri$hd_se, Ri$hd_est - 1.96 * Ri$hd_se,
              Ri$hd_est + 1.96 * Ri$hd_se, tr)
  nb  <- summ(Ri$nb_est, Ri$nb_se, Ri$nb_lo, Ri$nb_hi, tr)
  rbind(cbind(rho_ZW = rho, pc_ZUV = round(pc, 4), CIA_status = cia_status(pc),
              beta1_true = round(tr, 4), Method = "Hot Deck", hd),
        cbind(rho_ZW = rho, pc_ZUV = round(pc, 4), CIA_status = cia_status(pc),
              beta1_true = round(tr, 4), Method = "NIBAS-Y2", nb))
}))
rownames(results) <- NULL
num <- c("rho_ZW", "pc_ZUV", "beta1_true", "Mean_beta1", "Bias", "RMSE", "SE",
         "SE_model", "CI_lower", "CI_upper", "Coverage", "Robust_SD",
         "Max_abs_dev_from_median")
results[num] <- lapply(results[num], as.numeric)
results$Bias_rel_pct <- round(100 * results$Bias / abs(results$beta1_true), 2)

cat("\n=====================================================\n")
print(results[, c("rho_ZW", "CIA_status", "Method", "beta1_true", "Mean_beta1",
                  "Bias", "Bias_rel_pct", "RMSE", "SE", "SE_model", "Coverage",
                  "Robust_SD", "Max_abs_dev_from_median")],
      digits = 4, row.names = FALSE)

## Saved BEFORE plotting, on purpose: if the figure step ever errors, this
## table (everything the figure needs -- Mean_beta1, CI_lower/upper, etc.)
## is already safely on disk and the plot can be redone from it directly,
## with no need to re-run anything above.
write.csv(results, "catnibas_vs_hotdeck_performance.csv", row.names = FALSE)
cat("\nSaved: catnibas_vs_hotdeck_performance.csv (everything the figure below needs)\n")

## ---------------------------- figure (Figure 3) ------------------------------
fig <- results
fig$Method <- factor(fig$Method, levels = rev(c("Hot Deck", "NIBAS-Y2")))
cia_word <- c("0" = "Conditional Dependence",
              "0.5" = "Moderate Conditional Dependence",
              "0.75" = "Low Conditional Dependence",
              "0.99" = "Conditional Independence")

mk_panel <- function(rho) sprintf("%s<br>rho(Z1,W) = %.2f",
                                  cia_word[as.character(rho)], rho)
fig$panel <- factor(mk_panel(fig$rho_ZW),
                    levels = mk_panel(sort(unique(fig$rho_ZW))))

truth_lines <- unique(fig[, c("panel", "beta1_true")])

g <- ggplot(fig, aes(x = Mean_beta1, y = Method)) +
  geom_vline(data = truth_lines, aes(xintercept = beta1_true),
             linetype = "dashed", colour = "black", linewidth = 0.45) +
  geom_errorbar(aes(xmin = CI_lower, xmax = CI_upper), orientation = "y",
                width = 0.15, linewidth = 0.6, colour = "black") +
  geom_point(size = 1.8, colour = "black", shape = 16) +
  facet_wrap(~ panel, ncol = 2, scales = "free_x") +
  labs(x = "Estimated slope (probit scale)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey85"),
        strip.text = element_markdown(colour = "black", face = "bold", size = 9),
        panel.grid = element_blank(),
        panel.spacing.x = unit(1.6, "lines"),
        axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 9))

ggsave("catnibas_vs_hotdeck.png", plot = g, width = 25, height = 15, units = "cm", dpi = 600)
cat("Figure written: catnibas_vs_hotdeck.png\n")
