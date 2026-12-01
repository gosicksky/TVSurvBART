## =============================================================================
## sim1.R -- Simulation study of the paper: point estimation
##
## Point estimation of the restricted mean survival time (RMST) under treatment
## strategies. Observational data with visits at times 0, 1, ..., 4 and follow-up to
## time 5: six covariates that respond to past treatment, a treatment that is started
## at most once and never stopped, linear or nonlinear treatment assignment, a
## constant or time-varying treatment effect on the event hazard and independent loss
## to follow-up of 15% or 40%. Cells: the 2 x 2 x 2 design with n = 1,000 and the
## nonlinear, constant-effect, 15% cell with n = 2,000; 500 replicates per cell.
## Methods: the weighted product-limit RMST estimator with the true intensities
## (Oracle-IPW), Poisson models (PH-IPW), TVSurvBART (TVSurvBART-IPW) and, in the
## linear cells, the generator's own model (Correct-IPW); the unweighted estimator;
## the Cox marginal structural model (Cox-MSM) with the Oracle-, PH- and
## TVSurvBART-IPW weights; the Monte Carlo truth is the reference. Every method
## estimates the RMST at tau = 3 and 5 under three strategies, and the contrasts
## early - never, late - never and early - late:
##   early     initiation at a time uniform on (0, 1];
##   late      initiation at a time uniform on (2, 3];
##   never     no initiation.
## Studies (--study):
##   main      the nine cells: unweighted, oracle, ph, tvsurvbart (default);
##   correct   the four linear cells: correct (Correct-IPW).
## Output: the data of the paper's Figure 1, Tables 1 and 3, Web Tables W1-W4 and W7,
## and the numbers of the text on loss to follow-up, weights and bias removed.
##
## Usage:  Rscript sim1.R [first_seed] [last_seed] [--study main,correct]
##                        [--cells c1,c2] [--methods m1,m2] [--quick] [--summary]
##   Default seeds 1..500. One result file per (cell, seed, method) is written to
##   results/ (results/quick/ with --quick). Existing files are skipped, so runs can
##   be resumed and several processes with different seed ranges can run in
##   parallel. Cells: nonlin_const15, nonlin_const40, nonlin_tv15, nonlin_tv40,
##   lin_const15, lin_const40, lin_tv15, lin_tv40, nonlin_const15_n2000. Methods:
##   unweighted, oracle, ph, correct, tvsurvbart. --quick shortens the TVSurvBART
##   chains and the Monte Carlo truth (for testing only). --summary only summarizes
##   the existing result files.
## Run time: one TVSurvBART fit (two models of 4 chains, each 5,000 burn-in + 2,000
##   x 50 sweeps) took a median of 1.7 h (3.4 h with n = 2,000) on one core of the
##   cluster used for the paper; on a recent desktop CPU it takes about 1 h (2 h with
##   n = 2,000; extrapolated from short chains). The other methods take a few seconds
##   per seed and cell. --quick: under a minute per seed and cell. Peak memory about
##   2.5 GB per process (4.5 GB with n = 2,000); the summary of a full run needs
##   about 4 GB.
## Packages: TVSurvBART (>= 0.0.5; TVSurvBART-IPW only), posterior, matrixStats.
## =============================================================================

## TVSurvBART, posterior and matrixStats are called with ::, so no package is attached
`%||%` <- function(a, b) if (is.null(a)) b else a

## -----------------------------------------------------------------------------
## 1. Settings
## -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt  <- function(name) { i <- match(paste0("--", name), args); if (is.na(i)) NULL else strsplit(args[i + 1], ",")[[1]] }
vals <- match(c("--study", "--cells", "--methods"), args) + 1
pos  <- args[!startsWith(args, "--") & !seq_along(args) %in% vals]   # positional arguments: the seeds
num  <- suppressWarnings(as.integer(pos))
usage <- "usage: Rscript sim1.R [first_seed] [last_seed] [--study main,correct] [--cells c1,c2] [--methods m1,m2] [--quick] [--summary]"
flags <- args[startsWith(args, "--") & !seq_along(args) %in% vals]
if (anyNA(num) || length(num) > 2 || !all(grepl("^[0-9]+$", pos)) ||
    !all(flags %in% c("--study", "--cells", "--methods", "--quick", "--summary")))
  stop(usage, call. = FALSE)                # an unknown --flag (a typo such as --quik) or a seed that is not a whole number
QUICK <- "--quick" %in% args
SEEDS <- if (length(num)) num[1]:num[length(num)] else 1:500
OUT   <- if (QUICK) file.path("results", "quick") else "results"

## cells: id = the cell number of the paper's runs (it enters the seeds), treatment assignment (initiation
## model), treatment effect, target loss to follow-up P{C < min(T, 5)} and sample size
CELLS <- list(nonlin_const15 = list(id = 1, assign = "nonlinear", effect = "constant", loss = 0.15, n = 1000),
              nonlin_const40 = list(id = 2, assign = "nonlinear", effect = "constant", loss = 0.40, n = 1000),
              nonlin_tv15 = list(id = 3, assign = "nonlinear", effect = "timevarying", loss = 0.15, n = 1000),
              nonlin_tv40 = list(id = 4, assign = "nonlinear", effect = "timevarying", loss = 0.40, n = 1000),
              lin_const15 = list(id = 5, assign = "linear", effect = "constant", loss = 0.15, n = 1000),
              lin_const40 = list(id = 6, assign = "linear", effect = "constant", loss = 0.40, n = 1000),
              lin_tv15 = list(id = 7, assign = "linear", effect = "timevarying", loss = 0.15, n = 1000),
              lin_tv40 = list(id = 8, assign = "linear", effect = "timevarying", loss = 0.40, n = 1000),
              nonlin_const15_n2000 = list(id = 9, assign = "nonlinear", effect = "constant", loss = 0.15, n = 2000))
STUDIES <- list(main = list(cells = names(CELLS), methods = c("unweighted", "oracle", "ph", "tvsurvbart"), seeds = 1:500),
                correct = list(cells = c("lin_const15", "lin_const40", "lin_tv15", "lin_tv40"), methods = "correct", seeds = 1:500))
STUDY <- opt("study") %||% "main"
if (!all(STUDY %in% names(STUDIES)) || !all(opt("cells") %in% names(CELLS)) ||
    !all(opt("methods") %in% unlist(lapply(STUDIES, `[[`, "methods")))) stop(usage, call. = FALSE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")   # R's default generators (R >= 3.6.0), whatever a profile sets
## paper names of the estimators, and the labels of the weight sets in the Cox-MSM and diagnostic columns
METHODS <- c(unweighted = "Unweighted", oracle = "Oracle-IPW", ph = "PH-IPW", correct = "Correct-IPW", tvsurvbart = "TVSurvBART-IPW")
WLAB <- c(oracle = "Oracle", ph = "PH", correct = "Correct", tvsurvbart = "TVSurvBART")

## -----------------------------------------------------------------------------
## 2. Data-generating process
## -----------------------------------------------------------------------------
## Unit visit intervals (j - 1, j], j = 1, ..., J = 5, and follow-up to TAU = 5; a treatment, once started at
## the initiation time U, is never stopped. Covariates at visit j: L_j = RHO L_{j-1} + PHI_A A(j - 1) + eps_j
## with L_1 ~ N_6(0, I), eps_j ~ N_6(0, 0.5^2 I) and A(t) = 1{U <= t}. Initiation intensity on (j - 1, j]
## while untreated: lambda^A = -log{1 - expit(ALPHA_A[j] + g(L_j))} = softplus(ALPHA_A[j] + g(L_j)), g linear
## or nonlinear. Event hazard LAMBDA0 exp(GAMMA'L_j), times exp(beta) after initiation: beta = -0.7 (constant
## effect), or 0.4 on (0, 2] and -0.9 after (time-varying effect). Loss to follow-up C ~ Exp(exp(alpha_C)),
## independent of everything else. Observed: X = min(T, C, 5), delta = 1{T <= C, T <= 5}, U when U <= X (else
## Inf), the last observed interval K and L_1, ..., L_K.
J       <- 5L
TAU     <- 5
BREAKS  <- 0:J                              # unit intervals: the partition of the nuisance intensities
TAUS    <- c(3, 5)                          # RMST horizons
LAMBDA0 <- 0.05
RHO     <- 0.5
PHI_A   <- 0.2
GAMMA   <- c(1.6, -1.2, 0.8, -2.0, 0.8, 0.4)
ALPHA_A <- c(-0.8, -0.7, -0.6, -0.5, -0.4)
BASE_SEED <- 20261009                       # data set r of cell id: set.seed(BASE_SEED + 1e5 id + r)
seed_data <- function(id, r) BASE_SEED + 100000 * id + r

g_nonlinear <- function(L) {
  L[, 4] / 3 - sqrt(abs(L[, 4] * L[, 5])) / 2 + cos(L[, 4] * L[, 6]) +
    L[, 1] * as.numeric(L[, 5] > 2) + L[, 2] * L[, 3]
}
g_linear <- function(L) as.numeric(L %*% c(0.5, -0.4, 0.3, 0.3, -0.2, 0.2))
g_of <- function(a) if (a == "linear") g_linear else g_nonlinear
## treatment effect on the event hazard in interval j (the change point t = 2 is an interval boundary)
beta_fun <- function(effect, j) {
  if (effect == "constant") -0.7 else if (j <= 2) 0.4 else -0.9
}

## treatment strategies = laws of the initiation time: early U ~ Unif(0, 1], late U ~ Unif(2, 3], never
## U = Inf; Q^g(U > t) and the density f^g(u) of strategy g
make_strategy <- function(name, w0, w1) list(name = name, w0 = w0, w1 = w1)
STRATEGIES <- list(
  early = make_strategy("early", 0, 1),
  late  = make_strategy("late", 2, 3),
  never = make_strategy("never", Inf, Inf)
)
CONTRAST_PAIRS <- list(c("early", "never"), c("late", "never"), c("early", "late"))
Q_surv <- function(st, t) {
  if (!is.finite(st$w1)) return(rep(1, length(t)))
  ifelse(t <= st$w0, 1, ifelse(t >= st$w1, 0, (st$w1 - t) / (st$w1 - st$w0)))
}
f_dens <- function(st, u) {
  if (!is.finite(st$w1)) return(rep(0, length(u)))
  ifelse(u > st$w0 & u <= st$w1, 1 / (st$w1 - st$w0), 0)
}

## all random numbers of a sample are drawn up front, in this order (the data sets depend on it), so that the
## true RMSTs can follow the same paths under every strategy (common random numbers)
gen_randoms <- function(n) {
  list(
    L1    = matrix(rnorm(n * 6), n, 6),
    eps   = array(rnorm(n * 6 * (J - 1), 0, 0.5), dim = c(n, 6, J - 1)),
    Eev   = matrix(rexp(n * J), n, J),     # Exp(1) budget for the event, per interval
    Einit = matrix(rexp(n * J), n, J),     # Exp(1) for initiation, per interval
    V     = runif(n),                      # uniform for strategy-drawn U
    Ec    = rexp(n)                        # Exp(1) for loss to follow-up
  )
}

## time (from the interval start) of the event in an interval with hazard h0 before s and h1 after s (s = 0:
## treated from the start, s = 1: untreated throughout); a value > 1 means no event in the interval
draw_event_rel <- function(E, h0, h1, s) {
  ifelse(E <= h0 * s, E / h0, s + (E - h0 * s) / h1)
}

## U_exo = NULL: natural course (initiation generated from the true intensity); U_exo = a vector: initiation
## times imposed (the true RMSTs under a strategy)
simulate_core <- function(rand, g_fun = g_nonlinear, effect = "constant", U_exo = NULL) {
  n <- nrow(rand$L1)
  L <- array(0, dim = c(n, 6, J))
  L[, , 1] <- rand$L1
  U_raw <- if (is.null(U_exo)) rep(Inf, n) else U_exo
  alive <- rep(TRUE, n)
  Tfail <- rep(Inf, n)
  p_true <- matrix(NA_real_, n, J)
  for (j in 1:J) {
    a <- j - 1
    if (j > 1) {
      A_visit <- as.numeric(U_raw <= a)          # treatment state AT the visit
      for (m in 1:6) L[, m, j] <- RHO * L[, m, j - 1] + PHI_A * A_visit + rand$eps[, m, j - 1]
    }
    Lj <- matrix(L[, , j], ncol = 6)
    p_true[, j] <- plogis(ALPHA_A[j] + g_fun(Lj))
    if (is.null(U_exo)) {
      h_A <- -log(1 - p_true[, j])
      TA  <- rand$Einit[, j] / h_A
      new <- (U_raw > a) & alive & (TA <= 1)     # untreated at the visit, initiates in (a, j]
      U_raw[new] <- a + TA[new]
    }
    h0 <- LAMBDA0 * exp(as.numeric(Lj %*% GAMMA))
    h1 <- h0 * exp(beta_fun(effect, j))
    s  <- pmin(pmax(U_raw - a, 0), 1)            # untreated time inside the interval
    rel <- draw_event_rel(rand$Eev[, j], h0, h1, s)
    fail <- alive & (rel <= 1)
    Tfail[fail] <- a + rel[fail]
    alive[fail] <- FALSE
  }
  ## an initiation generated after the failure is discarded: the subject stays untreated
  U <- U_raw
  U[is.finite(U_raw) & U_raw > Tfail] <- Inf
  list(L = L, p_true = p_true, Tfail = Tfail, U = U, U_raw = U_raw)
}

## the estimators use only X, delta, U, K and L[, , 1:K]; Oracle-IPW also p_true and alpha_C
make_observed <- function(sim, rand, alpha_C) {
  n <- length(sim$Tfail)
  C <- if (is.finite(alpha_C)) rand$Ec / exp(alpha_C) else rep(Inf, n)
  X <- pmin(sim$Tfail, C, TAU)
  delta <- as.numeric(sim$Tfail <= C & sim$Tfail <= TAU)
  U <- ifelse(sim$U <= X, sim$U, Inf)            # only initiations seen before X are observed
  K <- pmin(J, ceiling(pmax(X, 1e-8)))           # last interval in which the subject is observed
  list(n = n, L = sim$L, X = X, delta = delta, U = U, K = K,
       p_true = sim$p_true, alpha_C = alpha_C,
       Tfail = sim$Tfail, U_latent = sim$U, U_raw = sim$U_raw)   # the last three: never used by the estimators
}

simulate_observed <- function(n, alpha_C, g_fun = g_nonlinear, effect = "constant") {
  rand <- gen_randoms(n)
  make_observed(simulate_core(rand, g_fun, effect), rand, alpha_C)
}

## loss-to-follow-up intercept: the root of P{C < min(T, 5)} = target in the natural course, on 2e5 paths of
## seed 777 (the same paths for every cell; n does not enter). It resets the random stream: never call it
## inside a replicate.
calibrate_alpha_C <- function(target, g_fun = g_nonlinear, effect = "constant",
                              n = 2e5, seed = 777) {
  set.seed(seed)
  rand <- gen_randoms(n)
  sim  <- simulate_core(rand, g_fun, effect)
  Tref <- pmin(sim$Tfail, TAU)
  f <- function(a) mean(rand$Ec / exp(a) < Tref) - target
  uniroot(f, c(-8, 3), tol = 1e-4)$root
}
## alpha_C of each cell id, as calibrated for the paper's runs: calibrate_alpha_C(loss target, g, effect) (2e5
## paths, seed 777, uniroot with tol 1e-4) returns exactly these doubles. They are written in hexadecimal
## because R's parser does not read every 17-digit decimal to the nearest double (with R 4.4.2 on macOS, 3 of
## these 8 moved by 1 or 2 units in the last place); the comments give them to 17 significant digits. alpha_C
## does not depend on n, so cells 9, 52 and 54 (n = 2000, 2000, 4000) use the values of cells 1, 5 and 5.
ALPHA_C <- c(`1` = -0x1.85d168bc250d9p+1,   # -3.0454531592059593  nonlinear assignment, constant effect, 15% loss
             `2` = -0x1.d309f8cb74bc6p+0,   # -1.8243709084242581  nonlinear, constant, 40%
             `3` = -0x1.7f73189c8f8eep+1,   # -2.9956999554116157  nonlinear, time-varying, 15%
             `4` = -0x1.c413ac8727ff7p+0,   # -1.7659252004596036  nonlinear, time-varying, 40%
             `5` = -0x1.84ba5fe4d8bbdp+1,   # -3.0369377009787670  linear, constant, 15%
             `6` = -0x1.d0a08ec40827bp+0,   # -1.8149499157517812  linear, constant, 40%
             `7` = -0x1.7f32e5cb4461bp+1,   # -2.9937407724871838  linear, time-varying, 15%
             `8` = -0x1.c3f6e9efe77ddp+0)   # -1.7654863558486718  linear, time-varying, 40%
ALPHA_C[c("9", "52", "54")] <- ALPHA_C[c("1", "5", "5")]

## data set r of cell id (n subjects; assign "linear" or "nonlinear"; effect "constant" or "timevarying"); the
## random stream continues from the data (the Dirichlet draws of the calibration study come next)
gen_data <- function(id, r, n, assign, effect) {
  set.seed(seed_data(id, r))
  simulate_observed(n, ALPHA_C[[as.character(id)]], g_of(assign), effect)
}

## -----------------------------------------------------------------------------
## 3. True RMSTs
## -----------------------------------------------------------------------------
## targets: the RMST of each strategy at each tau ("early@5") and the contrasts early - never, late - never
## and early - late ("early-never@5")
add_contrasts <- function(psi, snames, taus) {
  for (tt in taus) for (pr in CONTRAST_PAIRS) if (all(pr %in% snames)) {
    psi[paste0(pr[1], "-", pr[2], "@", tt)] <-
      psi[paste0(pr[1], "@", tt)] - psi[paste0(pr[2], "@", tt)]
  }
  psi
}

## Monte Carlo truth as in the paper's runs: N = 5e6 paths in 20 batches of 2.5e5, batch b after
## set.seed(seed + b) (seeds BASE_SEED + 1, ..., + 20). Every path is followed under each strategy with the
## same random numbers (U = w0 + V (w1 - w0); never: U = Inf) and without censoring, so a batch's RMST is the
## mean of min(T, tau); psi = the mean of the batch means, se = their SD / sqrt(20). g does not enter (U is
## imposed), so the truth depends on the effect only.
compute_truth <- function(strategies = STRATEGIES, g_fun = g_nonlinear, effect = "constant",
                          N = 5e6, batch = 2.5e5, taus = TAUS, seed = BASE_SEED) {
  nb <- ceiling(N / batch)
  rows <- vector("list", nb)
  for (b in seq_len(nb)) {
    set.seed(seed + b)
    rand <- gen_randoms(batch)
    psi <- do.call(c, lapply(names(strategies), function(nm) {
      st <- strategies[[nm]]
      U_exo <- if (is.finite(st$w1)) st$w0 + rand$V * (st$w1 - st$w0) else rep(Inf, batch)
      sim <- simulate_core(rand, g_fun, effect, U_exo)
      setNames(vapply(taus, function(tt) mean(pmin(sim$Tfail, tt)), numeric(1)),
               paste0(nm, "@", taus))
    }))
    rows[[b]] <- add_contrasts(psi, names(strategies), taus)
  }
  M <- do.call(rbind, rows)
  list(psi = colMeans(M), se = apply(M, 2, sd) / sqrt(nb))
}

## the truth of an effect ("constant" or "timevarying"): computed on first use (under a minute; with --quick
## N = 5e5, two batches) and cached in OUT as truth_<effect>.rds = list(psi, se, effect, N, seed), with the
## values of the paper's truth files (byte for byte when written by the same R version). It resets the random
## stream.
TRUTH_N <- if (QUICK) 5e5 else 5e6
truth_of <- function(effect) {
  f <- file.path(OUT, sprintf("truth_%s.rds", effect))
  if (file.exists(f)) return(readRDS(f))
  cat("Computing the true RMSTs of the", effect, "effect ...\n")
  tr <- compute_truth(effect = effect, N = TRUTH_N)
  tr$effect <- effect; tr$N <- TRUTH_N; tr$seed <- BASE_SEED
  tmp <- paste0(f, ".tmp", Sys.getpid()); saveRDS(tr, tmp); file.rename(tmp, f)
  tr
}

## -----------------------------------------------------------------------------
## 4. Methods
## -----------------------------------------------------------------------------
## Each IPW method supplies n x J matrices of the initiation (A) and loss-to-follow-up (C) intensities on the
## unit intervals (0 where the subject is not observed); the weights, the RMST estimator and the Cox-MSM are
## common to all.
## (a) Weights and the direct RMST estimator. At the pooled event times u < 5, W^g_i(u) = R^g_i(u) / G_i(u-)
##     with G_i = exp(-Lambda^C_i) and the likelihood ratio R^g_i(u) = Q^g(U > u) exp{Lambda^A_i(u)} while
##     untreated at u (U >= u), frozen at f^g(U) exp{Lambda^A_i(U)} / lambda^A_i(U) after an initiation at
##     U < u; the cumulative intensities are exact integrals of the piecewise-constant matrices. No
##     normalization, cap or truncation. Weighted product-limit S^g(u_k) = prod (1 - sum W D Y dN / sum W D Y)
##     with subject multipliers D (1/n for the point estimate, a Dirichlet draw in the Bayesian bootstrap),
##     integrated exactly to tau; the RMST of a strategy whose weighted risk set empties before tau is NA.
cum_haz <- function(rates, times, breaks = BREAKS) {       # n x length(times)
  len <- diff(breaks)
  Lam <- matrix(0, nrow(rates), length(times))
  for (p in seq_along(len)) {
    seg <- pmin(pmax(times - breaks[p], 0), len[p])
    Lam <- Lam + rates[, p] %o% seg
  }
  Lam
}
cum_haz_own <- function(rates, t_vec, breaks = BREAKS) {   # subject-specific time
  len <- diff(breaks); out <- numeric(nrow(rates))
  for (p in seq_along(len)) out <- out + rates[, p] * pmin(pmax(t_vec - breaks[p], 0), len[p])
  out
}
rate_at <- function(rates, t_vec, breaks = BREAKS) {       # intensity at subject-specific time
  P <- ncol(rates)
  p <- pmin(pmax(findInterval(t_vec, breaks, left.open = TRUE), 1L), P)
  rates[cbind(seq_len(nrow(rates)), p)]
}

## R^g_i(t) at the times `times` (n x K); U = observed initiation time (Inf if none before X).
## mode = "unweighted": the strategy-compatibility indicator only (weight one)
compute_R <- function(st, U, rates_A, times, mode = c("ipw", "unweighted")) {
  mode <- match.arg(mode)
  n <- length(U); K <- length(times)
  unchanged <- matrix(U, n, K) >= matrix(times, n, K, byrow = TRUE)   # "no change before t"
  Qt <- matrix(Q_surv(st, times), n, K, byrow = TRUE)
  fU <- f_dens(st, U)
  if (mode == "ipw") {
    R_unch <- Qt * exp(cum_haz(rates_A, times))
    val <- numeric(n)
    fin <- is.finite(U)
    if (any(fin)) {
      ra <- rates_A[fin, , drop = FALSE]
      val[fin] <- fU[fin] * exp(cum_haz_own(ra, U[fin])) / rate_at(ra, U[fin])   # frozen after change
    }
    R_ch <- matrix(val, n, K)
  } else {
    R_unch <- (Qt > 0) * 1
    R_ch   <- matrix(as.numeric(fU > 0), n, K)
  }
  ifelse(unchanged, R_unch, R_ch)
}
## W = R / G(t-), G = exp(-Lambda^C)
compute_W <- function(st, U, rates_A, rates_C, times, mode = c("ipw", "unweighted")) {
  mode <- match.arg(mode)
  R <- compute_R(st, U, rates_A, times, mode)
  if (mode == "ipw") R / exp(-cum_haz(rates_C, times)) else R
}
## the weight matrices of the three strategies
wl <- function(obs, rA, rC, times) lapply(STRATEGIES, function(st) compute_W(st, obs$U, rA, rC, times))

event_times <- function(obs) sort(unique(obs$X[obs$delta == 1 & obs$X < TAU]))

## W: n x K weights at the K event times; D: length-n subject multipliers
wkm_steps <- function(W, D, obs, times) {
  K <- length(times)
  if (K == 0) return(list(times = numeric(0), S = numeric(0), supported = TRUE, t_bad = NA_real_))
  Y   <- outer(obs$X, times, ">=")
  WY  <- W * D * Y                                  # D recycles down rows: D[i] multiplies row i
  den <- colSums(WY)
  num <- colSums(WY * (outer(obs$X, times, "==") * obs$delta))
  bad <- which(!(den > 0))
  kmax <- if (length(bad)) bad[1] - 1L else K
  S <- if (kmax > 0) cumprod(1 - num[seq_len(kmax)] / den[seq_len(kmax)]) else numeric(0)
  list(times = times[seq_len(kmax)], S = S, supported = length(bad) == 0,
       t_bad = if (length(bad)) times[bad[1]] else NA_real_)
}
## exact integral of the step function (1 on [0, u_1), S_k on [u_k, u_{k+1}))
step_rmst <- function(u, S, tau) {
  keep <- u < tau
  sum(c(1, S[keep]) * diff(c(0, u[keep], tau)))
}
## RMST at tau; if the weighted risk set empties before tau, NA with bounds (S = 0 or S = S(t0) after the last
## supported event time t0)
rmst_value <- function(fit, tau) {
  if (fit$supported || fit$t_bad >= tau)
    return(list(psi = step_rmst(fit$times, fit$S, tau), supported = TRUE,
                t0 = tau, lower = NA_real_, upper = NA_real_))
  t0 <- if (length(fit$times)) max(fit$times) else 0
  S0 <- if (length(fit$S)) fit$S[length(fit$S)] else 1
  lower <- step_rmst(fit$times, fit$S, t0)
  list(psi = NA_real_, supported = FALSE, t0 = t0, lower = lower, upper = lower + (tau - t0) * S0)
}
## point estimates of one method from its intensity matrices ($psi: the 12 targets; $fits: the product-limit
## fit of each strategy, whose $supported counts the unsupported strategies)
estimate_strategies <- function(obs, rates_A, rates_C, strategies = STRATEGIES, D = NULL,
                                taus = c(3, 5), mode = "ipw") {
  n <- obs$n
  if (is.null(D)) D <- rep(1 / n, n)
  times <- event_times(obs)
  fits <- lapply(strategies, function(st) {
    W <- compute_W(st, obs$U, rates_A, rates_C, times, mode)
    wkm_steps(W, D, obs, times)
  })
  psi <- do.call(c, lapply(names(strategies), function(nm)
    setNames(vapply(taus, function(tt) rmst_value(fits[[nm]], tt)$psi, numeric(1)),
             paste0(nm, "@", taus))))
  list(fits = fits, psi = add_contrasts(psi, names(strategies), taus),
       D_used = D, times = times)
}
## the 12 targets from precomputed weight matrices and subject multipliers D (with D = 1/n:
## estimate_strategies()$psi, bit for bit)
psi_from_W <- function(Wl, D, obs, times) {
  fits <- lapply(Wl, function(W) wkm_steps(W, D, obs, times))
  psi <- do.call(c, lapply(names(Wl), function(nm)
    setNames(vapply(TAUS, function(tt) rmst_value(fits[[nm]], tt)$psi, numeric(1)), paste0(nm, "@", TAUS))))
  add_contrasts(psi, names(Wl), TAUS)
}
## Bayesian bootstrap multipliers: one Dirichlet(1, ..., 1) draw over the subjects
dirichlet_draw <- function(n) { e <- rexp(n); e / sum(e) }

## (b) Oracle-IPW: the true intensities on the observed intervals. Unweighted:
##     estimate_strategies(..., mode = "unweighted") with the strategy-compatibility indicator as the weight
##     and no censoring weights.
oracle_rates <- function(obs) {
  mask <- outer(obs$K, 1:J, ">=")                # intervals actually observed
  list(rates_A = -log(1 - obs$p_true) * mask,
       rates_C = matrix(exp(obs$alpha_C), obs$n, J) * mask)
}

## (c) PH-IPW: two piecewise-exponential models (Poisson GLMs with a log-exposure offset, interval effects and
##     L1-L6 at the visit) on records of one row per subject and observed interval: initiation (exposure while
##     untreated and under observation, event = initiation) and loss to follow-up (exposure under observation,
##     event = loss before 5; the administrative end at 5 is not an event). subj_w = n D multiplies every
##     record of a subject (coupled draws); independent draws plug N(MLE, vcov) coefficient draws into
##     rates_from_coef().
cov_records <- function(obs) {                   # id, jn, j (factor), L1..L6 per (subject, observed interval)
  n <- obs$n; K <- obs$K
  id <- rep.int(seq_len(n), K); jn <- sequence(K)
  Lm <- matrix(0, length(id), 6)
  for (j in 1:J) {
    w <- which(jn == j)
    if (length(w)) Lm[w, ] <- matrix(obs$L[id[w], , j], ncol = 6)
  }
  colnames(Lm) <- paste0("L", 1:6)
  data.frame(id = id, jn = jn, j = factor(jn, levels = 1:J), Lm)
}
build_records <- function(cr, obs, process = c("treat", "censor")) {
  process <- match.arg(process)
  id <- cr$id; a <- cr$jn - 1; Xi <- obs$X[id]
  if (process == "treat") {
    Ui   <- obs$U[id]
    expo <- pmin(Xi, Ui, cr$jn) - a
    ev   <- as.numeric(is.finite(Ui) & Ui > a & Ui <= cr$jn)
  } else {
    expo <- pmin(Xi, cr$jn) - a
    ev   <- as.numeric(obs$delta[id] == 0 & Xi < TAU & Xi > a & Xi <= cr$jn)
  }
  rec <- cbind(cr, expo = expo, ev = ev)
  rec[rec$expo > 0, ]
}
## the records of both processes, shared by PH-IPW, Correct-IPW and TVSurvBART-IPW
prep_ph <- function(obs) {
  cr <- cov_records(obs)
  list(obs = obs, cr = cr,
       Xd = model.matrix(~ j + L1 + L2 + L3 + L4 + L5 + L6, data = cr),
       rec_A = build_records(cr, obs, "treat"),
       rec_C = build_records(cr, obs, "censor"))
}
fit_ph_process <- function(rec, subj_w = NULL) {
  w <- if (is.null(subj_w)) rep(1, nrow(rec)) else subj_w[rec$id]
  fit <- suppressWarnings(
    glm(ev ~ j + L1 + L2 + L3 + L4 + L5 + L6 + offset(log(expo)),
        family = poisson(), data = rec, weights = w,
        control = glm.control(epsilon = 1e-10, maxit = 50)))
  list(fit = fit, w_used = w)
}
rates_from_coef <- function(coef, prep) {
  coef[is.na(coef)] <- 0
  r <- matrix(0, prep$obs$n, J)
  r[cbind(prep$cr$id, prep$cr$jn)] <- exp(drop(prep$Xd %*% coef))
  r
}
ph_rates <- function(prep, subj_w = NULL) {
  fa <- fit_ph_process(prep$rec_A, subj_w)
  fc <- fit_ph_process(prep$rec_C, subj_w)
  list(rates_A = rates_from_coef(coef(fa$fit), prep),
       rates_C = rates_from_coef(coef(fc$fit), prep), fa = fa, fc = fc)
}

## (d) Correct-IPW (linear cells): the generator's own model. Initiation intensity softplus(alpha_j + theta'L)
##     on the PH-IPW records, fitted by Newton-Raphson with step halving on the continuous-time Poisson
##     likelihood sum w {d log lambda - lambda e} (concave: a unique MLE); a step that does not ascend is
##     rejected and the fit reported as not converged. Loss to follow-up: a constant rate, MLE = weighted
##     events / weighted exposure. A fit is used only if it converged with max |score| < GATE_GRAD (else NA
##     estimates or an NA draw). Independent draws: coefficients from N(MLE, inverse observed information) and
##     log rate_C from N(log MLE, 1 / events) about the unweighted fit, from the stream
##     set.seed(seed_indep(id, r)), set once per data set.
GATE_GRAD <- 1e-5
seed_indep <- function(cell_id, r) BASE_SEED + 9e8 + 1e6 * cell_id + 1000 * r
softplus <- function(x) ifelse(x > 35, x, log1p(exp(pmin(x, 35))))       # exact to double precision
## design on records or covariate rows: J interval indicators (the intercepts alpha_j), then L1..L6
softplus_design <- function(d) {
  X <- cbind(outer(d$jn, seq_len(J), "==") * 1, as.matrix(d[, paste0("L", 1:6)]))
  colnames(X) <- c(paste0("alpha", seq_len(J)), paste0("theta", 1:6))
  X
}
## weighted MLE; vcov = inverse observed information of the weighted log likelihood (as glm's for PH-IPW)
fit_softplus_A <- function(rec, subj_w = NULL, tol = 1e-10, maxit = 100) {
  w <- if (is.null(subj_w)) rep(1, nrow(rec)) else subj_w[rec$id]
  X <- softplus_design(rec); d <- rec$ev; e <- rec$expo
  ll <- function(b) { lam <- softplus(drop(X %*% b)); sum(w * (d * log(lam) - lam * e)) }
  ## start: the per-interval weighted rate D_j / E_j on the softplus scale (log(expm1(r))), theta = 0
  Dj <- vapply(seq_len(J), function(j) sum((w * d)[rec$jn == j]), numeric(1))
  Ej <- vapply(seq_len(J), function(j) sum((w * e)[rec$jn == j]), numeric(1))
  r0 <- pmax(ifelse(Ej > 0, Dj / Ej, 0), 1e-6)
  b <- c(log(expm1(r0)), rep(0, 6)); names(b) <- colnames(X)
  cur <- ll(b); conv <- FALSE; it <- 0L; nonascent <- FALSE
  for (it in seq_len(maxit)) {
    eta <- drop(X %*% b); lam <- softplus(eta); p <- plogis(eta)
    s <- w * (d / lam - e) * p                                       # d l / d eta
    h <- w * (-d * p^2 / lam^2 + (d / lam - e) * p * (1 - p))        # d2 l / d eta2 (<= 0)
    g <- colSums(X * s); H <- crossprod(X, X * h)
    step <- tryCatch(solve(-H, g), error = function(err) NULL)
    if (is.null(step)) break
    t <- 1; nb <- b + step; nv <- ll(nb)
    while (!(is.finite(nv) && nv >= cur - 1e-12 * abs(cur)) && t > 1e-8) { t <- t / 2; nb <- b + t * step; nv <- ll(nb) }
    if (!(is.finite(nv) && nv >= cur - 1e-12 * abs(cur)) || (t < 1 && !(nv > cur))) {   # a non-ascent step is
      nonascent <- TRUE; break                                                            # rejected; conv stays FALSE
    }
    b <- nb; dec <- nv - cur; cur <- nv
    if (max(abs(t * step)) < tol || abs(dec) < tol * (abs(cur) + tol)) { conv <- TRUE; break }
  }
  eta <- drop(X %*% b); lam <- softplus(eta); p <- plogis(eta)
  h <- w * (-d * p^2 / lam^2 + (d / lam - e) * p * (1 - p))
  info <- -crossprod(X, X * h)
  V <- tryCatch(solve(info), error = function(err) matrix(NA_real_, length(b), length(b)))
  dimnames(V) <- list(names(b), names(b))
  list(coef = b, vcov = V, loglik = cur, iter = it, converged = conv,
       grad_max = max(abs(colSums(X * (w * (d / lam - e) * p)))), nonascent = nonascent)
}
## constant censoring rate: MLE and the variance of its log (1 / sum of weighted events)
fit_const_C <- function(rec, subj_w = NULL) {
  w <- if (is.null(subj_w)) rep(1, nrow(rec)) else subj_w[rec$id]
  ev <- sum(w * rec$ev); ex <- sum(w * rec$expo)
  list(rate = ev / ex, var_log = if (ev > 0) 1 / ev else NA_real_, events = ev, exposure = ex)
}
## n x J intensity matrices on the observed intervals (the cells rates_from_coef() fills)
correct_rates_from <- function(bA, rateC, prep) {
  cr <- prep$cr
  rA <- matrix(0, prep$obs$n, J); rC <- matrix(0, prep$obs$n, J)
  rA[cbind(cr$id, cr$jn)] <- softplus(drop(softplus_design(cr) %*% bA))
  rC[cbind(cr$id, cr$jn)] <- rateC
  list(rates_A = rA, rates_C = rC)
}
correct_rates <- function(prep, subj_w = NULL) {
  fa <- fit_softplus_A(prep$rec_A, subj_w)
  fc <- fit_const_C(prep$rec_C, subj_w)
  c(correct_rates_from(fa$coef, fc$rate, prep), list(fa = fa, fc = fc))
}
## the fit with its gate: rates, $ok and the diagnostics (converged, iter, grad_max, loglik, nonascent,
## gate_ok, rateC, eventsC, exposureC)
correct_fit_gated <- function(prep, subj_w = NULL) {
  f  <- correct_rates(prep, subj_w)
  fa <- f$fa; fc <- f$fc
  ok <- isTRUE(fa$converged) && is.finite(fa$grad_max) && fa$grad_max < GATE_GRAD &&
        all(is.finite(fa$coef)) && is.finite(fc$rate) && fc$rate > 0
  f$ok <- ok
  f$diag <- c(converged = as.numeric(isTRUE(fa$converged)), iter = fa$iter, grad_max = fa$grad_max,
              loglik = fa$loglik, nonascent = as.numeric(isTRUE(fa$nonascent)), gate_ok = as.numeric(ok),
              rateC = fc$rate, eventsC = fc$events, exposureC = fc$exposure)
  f
}
## one independent-scheme parameter draw (11 coefficients, then the log censoring rate); the intensities
## follow from correct_rates_from(bA, exp(lc), prep)
draw_correct_params <- function(fit) {
  bA <- MASS::mvrnorm(1, fit$fa$coef, fit$fa$vcov)
  lc <- rnorm(1, log(fit$fc$rate), sqrt(fit$fc$var_log))
  list(bA = bA, lc = lc)
}

## (e) TVSurvBART-IPW as in the paper's runs: TVSurvBART::wbart() on start-stop records, one per subject
##     and observed interval (id, t1 = j - 1, t2 = j - 1 + exposure, death = event, L1-L6 at the visit and the
##     record start j - 1 as a 7th tree input): one model for initiation (A) and one for loss to follow-up
##     (C), on the PH-IPW records. No random effects; piecewise-constant baseline on the knots 0:5 with
##     Gamma(0.5, 0.5) heights; 100 trees, base 0.95, power 2, numcut 100, sparse FALSE; leaf prior
##     c = 100 / s_F^2 + 1/2, d = 100 / s_F^2 with s_F = log(1000) / (qnorm(0.975) sqrt(2)) = 2.492. Point
##     fit: 4 chains per model of 5,000 burn-in + 2,000 x 50 sweeps; chain k of model M starts from
##     set.seed(sub-seed k of M), the sub-seeds drawn from the data seed (model A before C, chains in order).
##     A record's intensity in a draw is yhat.train x exp(baseline log height), checked against the engine's
##     cumulative hazard (relative error below 1e-8, else the model counts as failed and its intensities are
##     NA); the posterior-mean intensities average all 4 x 2,000 retained draws (the mean of the chain means),
##     and 400 single draws spread evenly over them are stored for the independent scheme. Coupled draw b:
##     K = 4 one-chain refits of 200 + 300 sweeps, refit k warm-started from the final state of point-fit
##     chain k (its cutpoints included; xinfo is never passed) with subject weights n D_b and seed
##     seed_refit(id, r, b, k); the K posterior-mean intensity matrices are averaged before the weights.
##     tvsb_rates() restores the caller's random stream, so no other result depends on whether TVSurvBART ran.
##     Only TVSurvBART-IPW needs the engine: tvsb_rates() checks it first, so that the other methods and the
##     summaries run without it.
tvsb_engine_check <- function() {
  ld <- tryCatch(loadNamespace("TVSurvBART"), error = function(e) e)
  if (inherits(ld, "error"))
    stop("TVSurvBART-IPW needs TVSurvBART 0.0.5 or later, which could not be loaded: ", conditionMessage(ld), call. = FALSE)
  if (!all(c("subj.w", "init") %in% names(formals(TVSurvBART::wbart))))
    stop("TVSurvBART-IPW needs TVSurvBART 0.0.5 or later (wbart arguments subj.w and init)", call. = FALSE)
}
TVSB <- list(chains = 4L, nskip = 5000L, ndpost = 2000L, keepevery = 50L, n_keep = 400L,   # point fit, stored draws
             refit_chains = 4L, burn = 200L, keep = 300L)                                    # coupled refits
if (QUICK) TVSB[c("nskip", "ndpost", "keepevery", "burn", "keep")] <- list(100L, 100L, 1L, 20L, 30L)   # test chains
TVSB$n_keep <- min(TVSB$n_keep, TVSB$chains * TVSB$ndpost)
TVSB_MAX_CHAINS <- 64L                      # sub-seeds drawn per model, whatever the number of chains
## seed of refit k of Dirichlet draw b of data set r of cell id: disjoint from the data seeds (all below
## BASE_SEED + 1e7 for id <= 99) and from the sub-seeds (in [1e9, 2e9)), unique for id <= 99, r <= 999,
## b <= 1000, k <= 4
seed_refit <- function(cell_id, r, b, k = 1L) BASE_SEED + 5e8 + 1e8 * (k - 1) + 1e6 * cell_id + 1000 * r + b

## per-(model, chain) sub-seeds of `seed`: chain k of model M uses sub$M[k], whatever the number of chains
tvsb_sub_seeds <- function(seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  s <- 1000000000L + sample.int(1000000000L, 2L * TVSB_MAX_CHAINS) - 1L
  list(A = s[seq_len(TVSB_MAX_CHAINS)], C = s[TVSB_MAX_CHAINS + seq_len(TVSB_MAX_CHAINS)])
}
tvsb_wbart_args <- function(nskip, ndpost, keepevery = 1L, ntree = 100L, s_F = log(1000) / (qnorm(0.975) * sqrt(2))) {
  dd <- ntree / s_F^2
  list(start.stop = TRUE, random.effects = FALSE,
       baseline.type = "piecewise", ns.knot = 0:J, pw.shape = 0.5, pw.rate = 0.5,
       ntree = as.integer(ntree), base = 0.95, power = 2, numcut = 100L, sparse = FALSE,
       c = dd + 0.5, d = dd,
       nskip = as.integer(nskip), ndpost = as.integer(ndpost), keepevery = as.integer(keepevery),
       printevery = 100000L)
}

## start-stop records sorted by (id, jn); checks the structure the engine relies on (a subject's records
## contiguous, every record but the last spanning its whole interval, the event on the last record only). pos:
## the engine's internal row of each record
tvsb_records <- function(rec, n) {
  rec <- rec[order(rec$id, rec$jn), , drop = FALSE]
  id <- rec$id; jn <- rec$jn; expo <- rec$expo; ev <- rec$ev
  Lm <- as.matrix(rec[, paste0("L", 1:6)])
  if (!nrow(rec) || any(id < 1 | id > n) || any(jn < 1 | jn > J) || any(!is.finite(expo) | expo <= 0 | expo > 1 + 1e-12) ||
      any(!(ev %in% c(0, 1))) || any(!is.finite(Lm))) stop("malformed records")
  first <- !duplicated(id); last <- !duplicated(id, fromLast = TRUE)
  if (any(!first & c(FALSE, diff(jn) != 1L)))
    stop("a subject's records must cover consecutive intervals (duplicate or missing jn)")
  if (any(!last & abs(expo - 1) > 1e-12))
    stop("every record but a subject's last must span its whole unit interval")
  if (any(ev[!last] != 0)) stop("an event on a record that is not the subject's last")
  ss <- data.frame(id = id, t1 = jn - 1, t2 = jn - 1 + expo, death = ev, Lm, check.names = FALSE)
  ss$start <- jn - 1
  rank <- cumsum(first)
  pos <- seq_len(nrow(ss)) + rank - 1L          # internal row of each record (start rows)
  list(ss = ss, id = id, jn = as.integer(jn), expo = expo, ev = ev, pos = pos,
       first_pos = pos[first][rank], subj = sort(unique(id)))
}
## overlap of each record [t1, t2] with [0, t]
tvsb_overlap <- function(r, t) pmax(pmin(r$ss$t2, t) - r$ss$t1, 0)

TVSB_DIAG_NAMES <- c("loglik_rhat", "loglik_ess", "Lam2_rhat", "Lam2_ess", "Lam4_rhat", "Lam4_ess",
                     "subj_rhat_max", "subj_share_gt_1.01", "sec", "failed")
## convergence summaries 'conv' of a point fit, per model and t = 2, 4: over the subjects with exposure in
## [0, t] ('all') and those whose records cover [0, t] ('cov', the subjects whose weight at t uses
## Lambda_i(t)), the number, the median, 90th percentile and maximum of the per-subject R-hat of Lambda_i(t)
## and the share above 1.01, the median, 10th percentile and minimum of its bulk ESS and the share below 400;
## R-hat and ESS of the cov means of Lambda_i(t) and of exp(Lambda_i(t)); conv_sec, conv_failed. Diagnostics
## only (no random numbers).
TVSB_CONV_T <- c(2, 4)
TVSB_CONV_SET <- c("n", "rhat_med", "rhat_p90", "rhat_max", "rhat_share_gt_1.01",
                   "ess_med", "ess_p10", "ess_min", "ess_share_lt_400")
TVSB_CONV_NAMES <- c(unlist(lapply(TVSB_CONV_T, function(t) c(
  paste0("t", t, "_", rep(c("all", "cov"), each = length(TVSB_CONV_SET)), "_", TVSB_CONV_SET),
  paste0("t", t, "_", c("wmeanLam_rhat", "wmeanLam_ess", "wmeanExpLam_rhat", "wmeanExpLam_ess"))))),
  "conv_sec", "conv_failed")
tvsb_conv_na <- function(failed = NA_real_, sec = NA_real_) {
  v <- setNames(rep(NA_real_, length(TVSB_CONV_NAMES)), TVSB_CONV_NAMES)
  v[["conv_failed"]] <- failed; v[["conv_sec"]] <- sec
  v
}
## the result of a failed model: NA matrices, failed = 1
tvsb_failed_model <- function(n, chains, msg) {
  na_mat <- matrix(NA_real_, n, J)
  list(ok = FALSE, rates = na_mat, rates_chain = rep(list(na_mat), chains),
       diag = setNames(c(rep(NA_real_, 9), 1), TVSB_DIAG_NAMES), state = NULL, draws = NULL,
       draw_src = NULL, rec_index = NULL, gate = NA_real_, error = msg, warnings = character(0),
       conv = tvsb_conv_na())
}
## vectorized posterior::rhat() (rank-normalized split R-hat, the larger of bulk and folded) and
## posterior::ess_bulk() (Geyer's initial monotone sequence, capped at 1 / log10(S)) for many series at once;
## X: a list over chains of (draws x series) matrices. They agree with posterior's functions to rounding error
## (about 1e-13).
tvsb_split_z <- function(X, fold = FALSE) {
  nd <- nrow(X[[1]])
  if (fold) {                                                 # fold_draws(): |x - median of all draws|
    med <- matrixStats::colMedians(do.call(rbind, X))
    X <- lapply(X, function(M) abs(M - rep(med, each = nd)))
  }
  half <- nd / 2; i1 <- seq_len(floor(half)); i2 <- ceiling(half + 1):nd     # .split_chains()
  Z <- rbind(do.call(rbind, lapply(X, function(M) M[i1, , drop = FALSE])),
             do.call(rbind, lapply(X, function(M) M[i2, , drop = FALSE])))
  R <- matrixStats::colRanks(Z, ties.method = "average", preserveShape = TRUE)
  z <- stats::qnorm((R - 3 / 8) / (nrow(Z) - 2 * 3 / 8 + 1))                      # z_scale()
  rg <- matrixStats::colRanges(z)
  bad <- !is.finite(rg[, 1]) | !is.finite(rg[, 2]) | abs(rg[, 2] - rg[, 1]) < .Machine$double.eps
  list(z = z, h = length(i1), K = 2L * length(X), bad = bad)
}
tvsb_rhat_z <- function(s) {                                  # .rhat() of every split, z-scaled series
  ns <- ncol(s$z); zz <- s$z; dim(zz) <- c(s$h, s$K * ns)
  cm <- matrixStats::colMeans2(zz); cv <- matrixStats::colVars(zz, center = cm)
  vb <- s$h * matrixStats::colVars(matrix(cm, s$K, ns)); vw <- matrixStats::colMeans2(matrix(cv, s$K, ns))
  out <- sqrt((vb / vw + s$h - 1) / s$h); out[s$bad] <- NA_real_
  out
}
tvsb_ess_z <- function(s, block = 64L) {                   # .ess() of every split, z-scaled series
  ns <- ncol(s$z); N <- s$h; K <- s$K; zz <- s$z; dim(zz) <- c(N, K * ns)
  if (N < 3L) return(rep(NA_real_, ns))
  Mt2 <- 2L * stats::nextn(N)
  mx <- matrixStats::colMeans2(zz); vx <- matrixStats::colVars(zz, center = mx)
  acm <- matrix(0, N, ns)                                     # acov_means: mean over the K split chains
  for (b0 in seq(1L, ns, by = block)) {
    ss <- b0:min(ns, b0 + block - 1L); cc <- as.vector(outer(seq_len(K), (ss - 1L) * K, `+`))
    Y <- matrix(0, Mt2, length(cc)); Y[seq_len(N), ] <- zz[, cc] - rep(mx[cc], each = N)
    ac <- Re(stats::mvfft(Mod(stats::mvfft(Y))^2, inverse = TRUE))[seq_len(N), , drop = FALSE]  # autocovariance()
    ac <- ac / rep(ac[1, ], each = N) * rep(vx[cc] * (N - 1) / N, each = N)
    ac[, vx[cc] == 0] <- 0
    for (j in seq_len(K)) acm[, ss] <- acm[, ss] + ac[, seq(j, length(cc), by = K), drop = FALSE]
  }
  acm <- acm / K
  cmv <- matrixStats::colVars(matrix(mx, K, ns))
  out <- vapply(seq_len(ns), function(i) {                    # .ess(): Geyer's initial monotone sequence
    if (s$bad[i]) return(NA_real_)
    a <- acm[, i]; mean_var <- a[1] * N / (N - 1); var_plus <- mean_var * (N - 1) / N
    if (K > 1) var_plus <- var_plus + cmv[i]
    rho <- rep.int(0, N); t <- 0; ev <- 1; rho[1] <- ev; od <- 1 - (mean_var - a[2]) / var_plus; rho[2] <- od
    while (t < N - 5 && !is.nan(ev + od) && (ev + od > 0)) {
      t <- t + 2; ev <- 1 - (mean_var - a[t + 1]) / var_plus; od <- 1 - (mean_var - a[t + 2]) / var_plus
      if ((ev + od) >= 0) { rho[t + 1] <- ev; rho[t + 2] <- od }
    }
    max_t <- t
    if (ev > 0) rho[max_t + 1] <- ev
    t <- 0
    while (t <= max_t - 4) {
      t <- t + 2
      if (rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]) { rho[t + 1] <- (rho[t - 1] + rho[t]) / 2; rho[t + 2] <- rho[t + 1] }
    }
    S <- K * N; tau <- -1 + 2 * sum(rho[1:max_t]) + rho[max_t + 1]
    tau <- max(tau, 1 / log10(S))
    S / tau
  }, numeric(1))
  out
}
tvsb_rhat_ess_many <- function(X, rhat = TRUE, ess = TRUE) {
  ns <- ncol(X[[1]]); na <- rep(NA_real_, ns)
  if (!ns) return(list(rhat = numeric(0), ess = numeric(0)))
  if (nrow(X[[1]]) < 4L) return(list(rhat = na, ess = na))
  sb <- tvsb_split_z(X)
  list(rhat = if (rhat) pmax(tvsb_rhat_z(sb), tvsb_rhat_z(tvsb_split_z(X, fold = TRUE))) else na,
       ess = if (ess) tvsb_ess_z(sb) else na)
}
## S: per t, a list over chains of (subjects with exposure in [0, t]) x draws matrices of Lambda_i(t); cover:
## per t, the cov set; same24: subjects whose records all end by t = 2 (Lambda_i(4) = Lambda_i(2): R-hat and
## ESS copied); map42: their row at t = 2; srh2: the per-subject R-hat at t = 2 of diag (posterior::rhat),
## reused. attr "subj": the per-subject vectors (conv_subj)
tvsb_conv_stats <- function(S, cover, same24, map42, srh2) {
  out <- tvsb_conv_na(failed = 0)
  rh <- function(x) as.numeric(posterior::rhat(x))
  es <- function(x) as.numeric(posterior::ess_bulk(x))
  set_stats <- function(r, e) {
    if (!length(r)) return(c(0, rep(NA_real_, length(TVSB_CONV_SET) - 1L)))
    na1 <- function(f, x) if (all(is.na(x))) NA_real_ else f(x)
    c(length(r), na1(function(x) stats::median(x, na.rm = TRUE), r),
      na1(function(x) unname(stats::quantile(x, 0.9, na.rm = TRUE)), r),
      na1(function(x) max(x, na.rm = TRUE), r), na1(function(x) mean(x > 1.01, na.rm = TRUE), r),
      na1(function(x) stats::median(x, na.rm = TRUE), e), na1(function(x) unname(stats::quantile(x, 0.1, na.rm = TRUE)), e),
      na1(function(x) min(x, na.rm = TRUE), e), na1(function(x) mean(x < 400, na.rm = TRUE), e))
  }
  prev <- NULL; subj <- list()
  for (tt in TVSB_CONV_T) {
    St <- lapply(S[[as.character(tt)]], base::t)             # per chain: draws x subjects
    cv <- cover[[as.character(tt)]]; ns <- if (length(St)) ncol(St[[1]]) else 0L
    if (!ns) next
    r <- e <- rep(NA_real_, ns)
    if (tt == 2) {
      v <- tvsb_rhat_ess_many(St, rhat = length(srh2) != ns)
      r <- if (length(srh2) == ns) srh2 else v$rhat; e <- v$ess
      prev <- list(r = r, e = e)
    } else {
      re <- if (!is.null(prev)) same24 & !is.na(map42) else rep(FALSE, ns)
      r[re] <- prev$r[map42[re]]; e[re] <- prev$e[map42[re]]
      if (any(!re)) {
        v <- tvsb_rhat_ess_many(lapply(St, function(M) M[, !re, drop = FALSE]))
        r[!re] <- v$rhat; e[!re] <- v$ess
      }
    }
    p <- paste0("t", tt, "_")
    subj[[as.character(tt)]] <- list(rhat = r, ess = e, cover = cv)
    out[paste0(p, "all_", TVSB_CONV_SET)] <- set_stats(r, e)
    out[paste0(p, "cov_", TVSB_CONV_SET)] <- set_stats(r[cv], e[cv])
    if (any(cv)) {
      mL <- vapply(St, function(M) rowMeans(M[, cv, drop = FALSE]), numeric(nrow(St[[1]])))
      mE <- vapply(St, function(M) rowMeans(exp(M[, cv, drop = FALSE])), numeric(nrow(St[[1]])))
      out[paste0(p, c("wmeanLam_rhat", "wmeanLam_ess", "wmeanExpLam_rhat", "wmeanExpLam_ess"))] <-
        c(rh(mL), es(mL), rh(mE), es(mE))
    }
  }
  attr(out, "subj") <- subj
  out
}

## One model (A or C): `chains` chains with the given sub-seeds, the hard gate, per-chain means, diagnostics,
## final states and stored draws. A failure while fitting never stops the run: the model gets NA matrices and
## failed = 1.
tvsb_fit_model <- function(rec, n, args, chains, seeds, keep_draws, n_keep_store, subj_w, init_state, subj_diag) {
  t0 <- proc.time()[[3]]
  warns <- character(0)
  res <- tryCatch(withCallingHandlers({
    r <- tvsb_records(rec, n)
    R <- nrow(r$ss); nd <- args$ndpost
    w_rec <- if (is.null(subj_w)) rep(1, R) else as.numeric(subj_w[r$id])
    ev1 <- which(r$ev == 1)
    ov2 <- tvsb_overlap(r, 2); ov4 <- tvsb_overlap(r, 4)
    subj2 <- rowsum(ov2, r$id)[, 1] > 0            # subjects with exposure in [0, 2]
    ## conv (diagnostics only): exposure in [0, t] per subject, the 'all' and 'cov' sets, Lambda_i(4) per draw
    ex2 <- rowsum(ov2, r$id)[, 1]; ex4 <- rowsum(ov4, r$id)[, 1]; subj4 <- ex4 > 0
    cvr <- list(`2` = abs(ex2 - 2)[subj2] < 1e-9, `4` = abs(ex4 - 4)[subj4] < 1e-9)
    same24 <- (rowsum(as.numeric(ov4 != ov2), r$id)[, 1] == 0)[subj4]          # records all end by t = 2
    map42 <- match(which(subj4), which(subj2))
    S4 <- vector("list", chains); cv_sec <- 0
    ## stored single draws: n_keep_store positions spread evenly over the chains * nd retained draws
    tot <- chains * nd
    keep_pos <- if (!keep_draws) integer(0) else if (n_keep_store >= tot) seq_len(tot) else
      unique(as.integer(round(seq(tot / n_keep_store, tot, length.out = n_keep_store))))
    a <- args
    if (!is.null(subj_w)) a$subj.w <- as.numeric(subj_w[r$subj])          # sort(unique(id)) order
    if (!is.null(init_state)) a$init <- init_state     # the engine takes init's cutpoints as xinfo itself
    lev <- ave(r$jn, r$id, FUN = seq_along)                               # position within subject
    means <- vector("list", chains); states <- vector("list", chains); stored <- vector("list", chains)
    ll <- L2 <- L4 <- matrix(NA_real_, nd, chains); S2 <- vector("list", chains); gate <- numeric(chains)
    ss <- r$ss
    for (k in seq_len(chains)) {
      set.seed(seeds[k], kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
      junk <- utils::capture.output(
        f <- suppressMessages(do.call(TVSurvBART::wbart, c(list(quote(ss)), a))))
      rm(junk)
      if (!isFALSE(f$randomEffects)) stop("the engine did not honor random.effects = FALSE")
      if (!identical(dim(f$yhat.train), c(nd, R + length(r$subj))))
        stop("unexpected yhat.train dimensions ", paste(dim(f$yhat.train), collapse = " x "))
      ## record intensity per draw: yhat.train (= exp f, no further exp) x exp(log baseline height)
      lam <- f$yhat.train[, r$pos, drop = FALSE] * exp(f$nsDraws[, r$jn, drop = FALSE])
      ## hard gate: record intensities, integrated within subject, reproduce fit$cumHazard
      cum <- lam * rep(r$expo, each = nd)
      for (l in 2:J) { ix <- which(lev == l); if (length(ix)) cum[, ix] <- cum[, ix - 1L] + cum[, ix] }
      eng <- f$cumHazard[, r$pos + 1L, drop = FALSE] - f$cumHazard[, r$first_pos, drop = FALSE]
      gate[k] <- max(abs(cum - eng) / pmax(abs(eng), 1e-300))
      if (!all(is.finite(lam)) || any(lam <= 0) || !is.finite(gate[k]) || gate[k] > 1e-8)
        stop(sprintf("hard gate failed in chain %d: max relative error vs cumHazard %.3g", k, gate[k]))
      states[k] <- list(f$finalState)
      rm(f, cum, eng)
      means[[k]] <- colMeans(lam)
      ll[, k] <- drop(log(lam[, ev1, drop = FALSE]) %*% w_rec[ev1]) - drop(lam %*% (w_rec * r$expo))
      L2[, k] <- drop(lam %*% ov2); L4[, k] <- drop(lam %*% ov4)
      if (subj_diag) S2[[k]] <- rowsum(t(lam) * ov2, r$id)[subj2, , drop = FALSE]   # subjects x draws
      if (subj_diag) {                                                    # conv: Lambda_i(4), subjects x draws
        t_cv <- proc.time()[[3]]
        S4[k] <- list(tryCatch(rowsum(t(lam) * ov4, r$id)[subj4, , drop = FALSE], error = function(e) NULL))
        cv_sec <- cv_sec + proc.time()[[3]] - t_cv
      }
      if (length(keep_pos)) {
        kp <- keep_pos[(keep_pos - 1L) %/% nd + 1L == k]
        stored[[k]] <- lam[kp - (k - 1L) * nd, , drop = FALSE]
      }
      rm(lam); invisible(gc(verbose = FALSE))
    }
    fill <- function(v) { m <- matrix(0, n, J); m[cbind(r$id, r$jn)] <- v; m }
    rh <- function(x) as.numeric(posterior::rhat(x))
    es <- function(x) as.numeric(posterior::ess_bulk(x))
    srh <- if (subj_diag && sum(subj2) > 0)
      vapply(seq_len(sum(subj2)), function(s) rh(vapply(S2, function(M) M[s, ], numeric(nd))), numeric(1))
      else NA_real_
    t_cv <- proc.time()[[3]]
    conv <- if (!subj_diag) tvsb_conv_na() else
      tryCatch(suppressWarnings(tvsb_conv_stats(list(`2` = S2, `4` = S4), cvr, same24, map42, srh)),
               error = function(e) tvsb_conv_na(failed = 1))
    conv[["conv_sec"]] <- if (subj_diag) cv_sec + proc.time()[[3]] - t_cv else NA_real_
    conv_subj <- attr(conv, "subj"); attr(conv, "subj") <- NULL          # per-subject R-hat / ESS, with subject ids
    if (!is.null(conv_subj)) for (tt in names(conv_subj))
      conv_subj[[tt]]$id <- as.integer(r$subj[if (tt == "2") subj2 else subj4])
    rm(S2, S4)
    dg <- c(loglik_rhat = rh(ll), loglik_ess = es(ll), Lam2_rhat = rh(L2), Lam2_ess = es(L2),
            Lam4_rhat = rh(L4), Lam4_ess = es(L4),
            subj_rhat_max = if (all(is.na(srh))) NA_real_ else max(srh, na.rm = TRUE),
            subj_share_gt_1.01 = if (all(is.na(srh))) NA_real_ else mean(srh > 1.01, na.rm = TRUE),
            sec = NA_real_, failed = 0)
    list(ok = TRUE, rates = fill(Reduce(`+`, means) / chains), rates_chain = lapply(means, fill),
         diag = dg, state = if (all(vapply(states, is.null, logical(1)))) NULL else states,
         draws = if (length(keep_pos)) do.call(rbind, stored) else NULL,
         draw_src = if (length(keep_pos)) data.frame(chain = (keep_pos - 1L) %/% nd + 1L,
                                                     iter = (keep_pos - 1L) %% nd + 1L) else NULL,
         rec_index = data.frame(id = as.integer(r$id), jn = r$jn), gate = max(gate), error = NA_character_,
         conv = conv, conv_subj = conv_subj)
  }, warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }),
  error = function(e) tvsb_failed_model(n, chains, conditionMessage(e)))
  res$diag[["sec"]] <- proc.time()[[3]] - t0
  res$warnings <- unique(warns)
  res
}

## Posterior-mean TVSurvBART intensities of models A and C (n x J; 0 where a model has no record; NA when its
## fit failed) with the per-chain matrices, diag, conv and conv_subj, the final states and, with keep_draws,
## the TVSB$n_keep stored single draws (draws_A, draws_C: draws x records, records in rec_index_A, rec_index_C
## order).
##   point fit (init = NULL): TVSB$chains chains of TVSB$nskip + TVSB$ndpost x TVSB$keepevery sweeps each;
##   refit (init = a point fit): per model one chain of TVSB$burn + TVSB$keep sweeps, warm-started from the
##     final state of chain init_chain of `init`, subject weights subj_w (indexed by subject id, r_i = n D_i).
## diag (per model, prefix A_ or C_): R-hat and bulk ESS of the log-likelihood, of Lambda(2) and of Lambda(4)
## (totals over the subjects), the largest per-subject R-hat of Lambda_i(2) and the share above 1.01 (point
## fits), seconds and the failure flag; then chains.
tvsb_rates <- function(prep, seed, keep_draws = FALSE, subj_w = NULL, init = NULL, init_chain = 1L,
                       subj_diag = is.null(init)) {
  tvsb_engine_check()
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) runif(1)
  old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  n <- prep$obs$n; refit <- !is.null(init)
  ch <- if (refit) 1L else TVSB$chains
  init_failed <- refit && (isTRUE(init$diag[["A_failed"]] == 1) || isTRUE(init$diag[["C_failed"]] == 1))
  sub <- tvsb_sub_seeds(seed)
  args <- if (refit) tvsb_wbart_args(TVSB$burn, TVSB$keep) else tvsb_wbart_args(TVSB$nskip, TVSB$ndpost, TVSB$keepevery)
  fit_one <- function(model) {
    if (init_failed) return(tvsb_failed_model(n, 1L, "init (the point fit) failed: no state to warm-start from"))
    tvsb_fit_model(if (model == "A") prep$rec_A else prep$rec_C, n, args, ch, sub[[model]][seq_len(ch)], keep_draws,
                   TVSB$n_keep, subj_w, if (refit) init[[paste0("state_", model)]][[init_chain]], subj_diag)
  }
  fA <- fit_one("A")
  fC <- fit_one("C")
  pre <- function(x, p) setNames(x, paste0(p, names(x)))
  n_keep <- if (keep_draws && fA$ok && fC$ok) min(nrow(fA$draws), nrow(fC$draws)) else 0L
  list(rates_A = fA$rates, rates_C = fC$rates,
       rates_A_chain = fA$rates_chain, rates_C_chain = fC$rates_chain,
       diag = c(pre(fA$diag, "A_"), pre(fC$diag, "C_"), chains = ch),
       conv = c(pre(fA$conv, "A_"), pre(fC$conv, "C_")),
       conv_subj = list(A = fA$conv_subj, C = fC$conv_subj),
       state_A = fA$state, state_C = fC$state,
       draws_A = if (n_keep > 0) fA$draws else NULL, draws_C = if (n_keep > 0) fC$draws else NULL,
       rec_index_A = fA$rec_index, rec_index_C = fC$rec_index, n_keep = n_keep,
       meta = list(engine_version = as.character(utils::packageVersion("TVSurvBART")), seed = seed,
                   settings = c(list(mode = if (refit) "refit" else "point", chains = ch,
                                     init_chain = if (refit) as.integer(init_chain) else NA_integer_),
                                args[c("nskip", "ndpost", "keepevery", "ntree", "c", "d")]),
                   sub_seeds = list(A = sub$A[seq_len(ch)], C = sub$C[seq_len(ch)]),
                   draw_src = if (n_keep > 0) fA$draw_src else NULL,
                   gate = c(A = fA$gate, C = fC$gate), error = c(A = fA$error, C = fC$error),
                   warnings = list(A = fA$warnings, C = fC$warnings)))
}
## intensity matrices of stored single draw `iter` (1..tv$n_keep) of a keep_draws fit; A and C paired by index
tvsb_draw_rates <- function(tv, iter) {
  n <- nrow(tv$rates_A); J <- ncol(tv$rates_A)
  failed <- isTRUE(tv$diag[["A_failed"]] == 1) || isTRUE(tv$diag[["C_failed"]] == 1)
  if (failed) { m <- matrix(NA_real_, n, J); return(list(rates_A = m, rates_C = m)) }
  fill <- function(v, ix) { m <- matrix(0, n, J); m[cbind(ix$id, ix$jn)] <- v; m }
  list(rates_A = fill(tv$draws_A[iter, ], tv$rec_index_A),
       rates_C = fill(tv$draws_C[iter, ], tv$rec_index_C))
}
## the K = TVSB$refit_chains refits of the coupled draw with multipliers D (draw b of data set r of cell id),
## refit k from point-fit chain k
tvsb_refits <- function(prep, tv, D, id, r, b)
  lapply(seq_len(TVSB$refit_chains), function(k)
    tvsb_rates(prep, seed = seed_refit(id, r, b, k), subj_w = prep$obs$n * D, init = tv, init_chain = k))
## intensities of a coupled draw: the mean of the K refits' posterior-mean matrices (summed in chain order);
## drop = k: the leave-one-chain-out mean of the other K - 1 refits (for the refit Monte Carlo noise)
tvsb_refit_mean <- function(nus, drop = NULL) {
  sA <- Reduce(`+`, lapply(nus, `[[`, "rates_A")); sC <- Reduce(`+`, lapply(nus, `[[`, "rates_C"))
  if (is.null(drop)) return(list(rates_A = sA / length(nus), rates_C = sC / length(nus)))
  list(rates_A = (sA - nus[[drop]]$rates_A) / (length(nus) - 1), rates_C = (sC - nus[[drop]]$rates_C) / (length(nus) - 1))
}

## (f) Cox-MSM (Tables 1 and 3, Web Table W2): a weighted Cox model with strategy indicators
##     (never = reference) fitted to the cloned pseudo-populations with the same unnormalized weights
##     W = R / G and clones as the direct estimator: common Breslow baseline, Breslow ties, BFGS from 0
##     (reltol 1e-12, maxit 200, no Newton step), S_g(t) = exp{-exp(beta_g) H0(t)} integrated exactly to tau.
##     With E_g(k), A_g(k) the weighted events and at-risk of strategy g at u_k: loglik(beta) = sum_k [sum_g
##     E_g(k) beta_g - Etot(k) log sum_g A_g(k) exp(beta_g)].
strat_sums <- function(W, obs, times) {
  WY <- W * outer(obs$X, times, ">=")
  list(num = colSums(WY * (outer(obs$X, times, "==") * obs$delta)), den = colSums(WY))
}
cox_msm <- function(sums, taus, times) {
  gn <- names(sums); free <- setdiff(gn, "never")
  E <- sapply(sums, function(s) s$num); A <- sapply(sums, function(s) s$den)      # K x G
  Etot <- rowSums(E); ok <- Etot > 0
  full_beta <- function(b) { be <- setNames(rep(0, length(gn)), gn); be[free] <- b; be }
  negll <- function(b) {
    be <- full_beta(b); den <- as.vector(A %*% exp(be))
    -(sum(E %*% be) - sum(Etot[ok] * log(den[ok])))
  }
  grad <- function(b) {
    be <- full_beta(b); den <- as.vector(A %*% exp(be))
    G <- colSums(E[ok, , drop = FALSE]) -
      colSums(Etot[ok] * sweep(A[ok, , drop = FALSE], 2, exp(be), "*") / den[ok])
    -G[free]
  }
  opt <- optim(rep(0, length(free)), negll, grad, method = "BFGS", control = list(reltol = 1e-12, maxit = 200))
  be <- full_beta(opt$par)
  den <- as.vector(A %*% exp(be))
  H0  <- cumsum(ifelse(ok, Etot / den, 0))
  psi <- do.call(c, lapply(gn, function(g) {
    S <- exp(-exp(be[g]) * H0)
    setNames(vapply(taus, function(tt) step_rmst(times, S, tt), numeric(1)), paste0(g, "@", taus))
  }))
  list(psi = add_contrasts(psi, gn, taus), beta = be[free], converged = opt$convergence == 0)
}
## one data set, a named list of weight sets (each with rates_A, rates_C): per set w the columns
## CoxMSM-<w>|<target>, cox_beta:<w>|early, cox_beta:<w>|late (log hazard ratios against never) and
## cox_conv:<w> (1 if optim() converged); NA columns when a weight is not finite or the fit stops
coxmsm_columns <- function(obs, sets, taus = c(3, 5), times = event_times(obs)) {
  gn <- names(STRATEGIES); free <- setdiff(gn, "never")
  na_psi <- add_contrasts(setNames(rep(NA_real_, length(gn) * length(taus)),
                                   paste0(rep(gn, each = length(taus)), "@", taus)), gn, taus)
  out <- numeric(0)
  for (nm in names(sets)) {
    Wl <- lapply(STRATEGIES, function(st) compute_W(st, obs$U, sets[[nm]]$rates_A, sets[[nm]]$rates_C, times))
    cx <- NULL
    if (all(vapply(Wl, function(W) all(is.finite(W)), logical(1))))
      cx <- tryCatch(cox_msm(lapply(Wl, strat_sums, obs = obs, times = times), taus, times),
                     error = function(e) NULL)
    if (is.null(cx)) cx <- list(psi = na_psi, beta = setNames(rep(NA_real_, length(free)), free), converged = NA)
    out <- c(out, setNames(cx$psi, paste0("CoxMSM-", nm, "|", names(cx$psi))),
             setNames(cx$beta, paste0("cox_beta:", nm, "|", names(cx$beta))),
             setNames(as.numeric(cx$converged), paste0("cox_conv:", nm)))
  }
  out
}

## -----------------------------------------------------------------------------
## 5. Metrics
## -----------------------------------------------------------------------------
## (a) weight diagnostics at t = 2 and 4 for one weight set: per strategy, over the subjects at risk (X >= t)
##     with a positive finite W(t): their number, the Kish ESS (sum W)^2 / sum W^2, the 99th percentile and
##     the maximum of log W; named wd:<label>:<strategy>:<t>:<stat>; all NA when no weight at risk is finite
##     (a failed fit)
weight_diag <- function(obs, rates, label) {
  out <- numeric(0)
  for (st in STRATEGIES) for (tt in c(2, 4)) {
    W  <- compute_W(st, obs$U, rates$rates_A, rates$rates_C, tt)[, 1]
    at <- obs$X >= tt
    pf <- paste("wd", label, st$name, tt, sep = ":")
    if (any(at) && !any(is.finite(W[at]))) {
      out[paste0(pf, c(":n_pos", ":ess", ":q99logW", ":maxlogW"))] <- NA_real_
      next
    }
    w  <- W[at & is.finite(W) & W > 0]
    out[paste0(pf, ":n_pos")]  <- length(w)
    out[paste0(pf, ":ess")]    <- if (length(w)) sum(w)^2 / sum(w^2) else NA_real_
    out[paste0(pf, ":q99logW")] <- if (length(w)) unname(quantile(log(w), 0.99)) else NA_real_
    out[paste0(pf, ":maxlogW")] <- if (length(w)) max(log(w)) else NA_real_
  }
  out
}

## (b) support of one weight set (Web Table W3), per strategy. $fixed: at t = 2, 4, 5- (= 5 - 1e-8) and u_K
##     (the last pooled event time below 5), over the at-risk subjects (X >= t) with a positive finite W(t) (W
##     uncapped): n_pos, ESS, quantiles of W, of log W and of the normalized weights W / mean(W), and the
##     largest share max W / sum W. $record: positivity (supported = the weighted risk set stays positive at
##     every pooled event time below 5; t_bad = the first event time where it is empty; t0 = the last
##     supported event time, u_K when supported), sup_pos_time = the supremum of t <= 5 at which a subject at
##     risk has a positive weight (continuous time) and its check, the RMST bounds of an unsupported strategy
##     (lower_<tau>, upper_<tau>), and the illustrative adequate support: the last pooled event time through
##     which n_pos >= m and ESS >= 10 hold at every pooled event time (adq<m>_last; 0 if the first fails),
##     m = 20 and 10, with the first failing time and its n_pos and ESS
EPS5 <- 1e-8
wstats <- function(Wcol, at) {
  nf <- sum(at & !is.finite(Wcol))
  out <- c(n_at_risk = sum(at), n_nonfinite = nf, n_pos = NA, ess = NA, q50W = NA, q90W = NA, q99W = NA, maxW = NA,
           q99logW = NA, maxlogW = NA, q99normW = NA, maxnormW = NA, max_share = NA)
  if (any(at) && !any(is.finite(Wcol[at]))) return(out)          # failed fit: all NA
  w <- Wcol[at & is.finite(Wcol) & Wcol > 0]
  out["n_pos"] <- length(w)
  if (length(w)) {
    q <- unname(quantile(w, c(0.5, 0.9, 0.99))); wn <- w / mean(w)
    out[c("ess", "q50W", "q90W", "q99W", "maxW", "q99logW", "maxlogW", "q99normW", "maxnormW", "max_share")] <-
      c(sum(w)^2 / sum(w^2), q, max(w), unname(quantile(log(w), 0.99)), max(log(w)),
        unname(quantile(wn, 0.99)), max(wn), max(w) / sum(w))
  }
  out
}
## supremum of t <= 5 at which some subject at risk (X >= t) has R^g(t) > 0 (continuous time), and its check
sup_positive <- function(st, obs, rA, rC) {
  U <- obs$U; X <- obs$X; fin <- is.finite(U)
  rU <- rep(NA_real_, obs$n); if (any(fin)) rU[fin] <- rate_at(rA[fin, , drop = FALSE], U[fin])
  full <- fin & f_dens(st, U) > 0 & is.finite(rU) & rU > 0      # changed inside the window: positive on [0, X]
  s_i <- ifelse(full, X, pmin(X, U, st$w1))                       # otherwise positive while unchanged and Q^g > 0
  s <- min(TAU, max(s_i))
  Wv <- compute_W(st, U, rA, rC, c(s - 1e-9, s + 1e-9))
  before <- any(X >= s - 1e-9 & is.finite(Wv[, 1]) & Wv[, 1] > 0)
  after  <- s < TAU && any(X >= s + 1e-9 & is.finite(Wv[, 2]) & Wv[, 2] > 0)
  c(sup_pos_time = s, sup_check_ok = as.numeric(before && !after))
}
## first pooled event time at which `ok` fails: the last adequately supported time (0 if the first event time
## fails, u_K if the rule never fails), and n_pos and ESS at the first failure
scan_rule <- function(ok, times, npos, ess) {
  b <- which(!ok)[1]
  if (is.na(b)) return(c(last = times[length(times)], fail_time = NA_real_, fail_npos = NA_real_, fail_ess = NA_real_))
  c(last = if (b > 1) times[b - 1] else 0, fail_time = times[b], fail_npos = npos[b], fail_ess = ess[b])
}
support_ds <- function(obs, rates, times = event_times(obs)) {
  K <- length(times); uK <- times[K]; D <- rep(1 / obs$n, obs$n); Y <- outer(obs$X, times, ">=")
  TT <- c(`2` = 2, `4` = 4, `5-` = 5 - EPS5, u_K = uK)
  rA <- rates$rates_A; rC <- rates$rates_C
  out <- lapply(names(STRATEGIES), function(sn) {
    st <- STRATEGIES[[sn]]
    W <- compute_W(st, obs$U, rA, rC, times); f <- wkm_steps(W, D, obs, times)
    P <- Y & is.finite(W) & W > 0; Wp <- W; Wp[!P] <- 0          # positive-weight at-risk entries
    npos <- colSums(P); s1 <- colSums(Wp); s2 <- colSums(Wp^2); ess <- ifelse(npos > 0, s1^2 / s2, 0)
    rv <- lapply(TAUS, function(tt) rmst_value(f, tt))
    adq <- lapply(c(20, 10), function(m) setNames(scan_rule(npos >= m & ess >= 10, times, npos, ess),
                                                   paste0("adq", m, "_", c("last", "fail_time", "fail_npos", "fail_ess"))))
    rec <- c(K = K, uK = uK, supported = as.numeric(f$supported), t_bad = f$t_bad,
             t0 = if (length(f$times)) max(f$times) else NA_real_, sup_positive(st, obs, rA, rC),
             setNames(unlist(lapply(rv, function(v) c(v$lower, v$upper))), paste0(c("lower_", "upper_"), rep(TAUS, each = 2))),
             unlist(adq), npos_uK = npos[[K]], ess_uK = ess[[K]])
    WT <- compute_W(st, obs$U, rA, rC, unname(TT))
    list(record = data.frame(strategy = sn, t(rec)),
         fixed = data.frame(strategy = sn, time_label = names(TT), time_value = unname(TT),
                            t(vapply(seq_along(TT), function(j) wstats(WT[, j], obs$X >= TT[[j]]), numeric(13)))))
  })
  list(fixed = do.call(rbind, lapply(out, `[[`, "fixed")), record = do.call(rbind, lapply(out, `[[`, "record")))
}

## (c) caps (Web Table W4): a cap c = 10 or 20 acts on the raw likelihood ratio R^g_i(u) at every pooled event
##     time, before the censoring factor: W^c = min(R, c) / G(u-) (not a cap on W = R/G, no normalization).
##     $psi: the capped RMSTs (rows cap 10, 20; the 12 targets). $frac: the affected fractions as num / den
##     per strategy and cap, so that both the pooled fraction (sums over data sets) and the per-data-set share
##     follow, with n = the number of subjects, entries or events behind den: at t = 2, 4, 5- (horizon_type
##     fixed_time_t) the positive-weight risk set (X >= t, 0 < W(t) < Inf, W uncapped) and those of it with
##     R(t-) > c, as a count (a_) and as uncapped weight mass (b_); pooled over the event times u < tau
##     (horizon_type pooled_event_times_u_lt_tau): the positive at-risk entries with R > c (c_), the subjects
##     ever capped (d_) and the weight of the events capped (e_)
CAPS <- c(10, 20)
caps_ds <- function(obs, rates, times = event_times(obs)) {
  n <- obs$n; D <- rep(1 / n, n); rA <- rates$rates_A; rC <- rates$rates_C
  TT <- c(`2` = 2, `4` = 4, `5-` = 5 - EPS5)
  Gd <- exp(-cum_haz(rC, times)); GdT <- exp(-cum_haz(rC, TT))   # G(u-) at the pooled event times and at TT
  Y <- outer(obs$X, times, ">="); ev <- which(obs$delta == 1 & obs$X < TAU); kev <- match(obs$X[ev], times)
  fits <- list(); FR <- list()
  fr <- function(sn, cap, type, hor, ms, num, den, cnt)
    data.frame(strategy = sn, cap = cap, horizon_type = type, horizon = hor, measure = ms, num = num, den = den, n = cnt)
  for (sn in names(STRATEGIES)) {
    st <- STRATEGIES[[sn]]
    R <- compute_R(st, obs$U, rA, times); W <- R / Gd           # W = compute_W(st, U, rA, rC, times)
    E <- Y & is.finite(W) & W > 0
    RT <- compute_R(st, obs$U, rA, TT); WT <- RT / GdT
    for (cap in CAPS) {
      fits[[paste(cap, sn)]] <- wkm_steps(pmin(R, cap) / Gd, D, obs, times)
      for (j in seq_along(TT)) {
        P <- obs$X >= TT[[j]] & is.finite(WT[, j]) & WT[, j] > 0; hit <- P & RT[, j] > cap
        FR[[length(FR) + 1]] <- fr(sn, cap, "fixed_time_t", names(TT)[j],
                                   c("a_share_pos_at_risk_R_gt_cap", "b_share_weight_mass_R_gt_cap"),
                                   c(sum(hit), sum(WT[hit, j])), c(sum(P), sum(WT[P, j])), sum(P))
      }
      for (tt in TAUS) {
        cols <- times < tt
        Ek <- E[, cols, drop = FALSE]; capped <- Ek & R[, cols, drop = FALSE] > cap; subj_any <- rowSums(Ek) > 0
        e_in <- ev[obs$X[ev] < tt]; k_in <- kev[obs$X[ev] < tt]
        we <- W[cbind(e_in, k_in)]; okw <- is.finite(we) & we > 0; re <- R[cbind(e_in, k_in)]
        FR[[length(FR) + 1]] <- fr(sn, cap, "pooled_event_times_u_lt_tau", paste0("tau=", tt),
                                   c("c_share_entries_R_gt_cap", "d_share_subjects_ever_capped", "e_share_weighted_events_capped"),
                                   c(sum(capped), sum(rowSums(capped)[subj_any] > 0), sum(we[okw] * (re[okw] > cap))),
                                   c(sum(Ek), sum(subj_any), sum(we[okw])), c(sum(Ek), sum(subj_any), sum(okw)))
      }
    }
  }
  psi <- t(vapply(CAPS, function(cap) add_contrasts(do.call(c, lapply(names(STRATEGIES), function(sn)
    setNames(vapply(TAUS, function(tt) rmst_value(fits[[paste(cap, sn)]], tt)$psi, numeric(1)), paste0(sn, "@", TAUS)))),
    names(STRATEGIES), TAUS), numeric(3 * length(TAUS) * 2)))
  rownames(psi) <- CAPS
  list(psi = psi, frac = do.call(rbind, FR))
}

## (d) Monte Carlo precision and convergence of TVSurvBART (Web Table W7). tvsb_chain_psi(): the 12 targets
##     from each point-fit chain's posterior-mean intensities (12 x chains) and the Monte Carlo SE of the
##     pooled estimate, SD over the chains / sqrt(chains). flag_shares(): a subject is flagged at d = 2 or 4
##     when its Lambda_i(d) has R-hat > 1.01 or bulk ESS < 400 in model A or C (tv$conv_subj); per strategy,
##     over the positive-weight risk set at t = 2, 4, 5- (5 - 1e-6; flags of d = 2 at t = 2, of d = 4 later),
##     and over the weighted events before 5 (each at its own event time; flags of d = 2 if X <= 2): the
##     flagged share of the subjects and of the weight mass (also by model), of the 10 largest normalized
##     weights and of their mass, whether the largest is flagged, and ESS
tvsb_chain_psi <- function(obs, tv, times = event_times(obs)) {
  D0 <- rep(1 / obs$n, obs$n)
  ch <- vapply(seq_along(tv$rates_A_chain), function(k)
    psi_from_W(wl(obs, tv$rates_A_chain[[k]], tv$rates_C_chain[[k]], times), D0, obs, times), numeric(3 * length(TAUS) * 2))
  list(chain = ch, mcse = apply(ch, 1, sd) / sqrt(ncol(ch)))
}
TOPK <- 10
wshares <- function(w, f, fA, fC) {
  tot <- sum(w); o <- order(w, decreasing = TRUE); top <- o[seq_len(min(TOPK, length(w)))]
  data.frame(n_pos = length(w), n_flag = sum(f), share_subjects = mean(f), share_mass = sum(w[f]) / tot,
             share_mass_A = sum(w[fA]) / tot, share_mass_C = sum(w[fC]) / tot,
             top10_share_flagged = mean(f[top]), top10_mass_share_flagged = sum(w[top][f[top]]) / sum(w[top]),
             top10_share_of_total = sum(w[top]) / tot, max_norm_weight = w[o[1]] / tot, max_flagged = as.numeric(f[o[1]]),
             ess = tot^2 / sum(w^2))
}
flag_shares <- function(obs, tv) {
  n <- obs$n; TT <- c(`2` = 2, `4` = 4, `5-` = 5 - 1e-6)
  bad_of <- function(e) (e$rhat > 1.01 | e$ess < 400) %in% TRUE
  flags_at <- function(cs, d) {
    fl <- list(A = logical(n), C = logical(n))
    for (m in c("A", "C")) { e <- cs[[m]][[as.character(d)]]; if (!is.null(e)) fl[[m]][e$id] <- bad_of(e) }
    fl$any <- fl$A | fl$C
    fl
  }
  FL <- list(`2` = flags_at(tv$conv_subj, 2), `4` = flags_at(tv$conv_subj, 4))
  rows <- list()
  for (sn in names(STRATEGIES)) {
    st <- STRATEGIES[[sn]]
    Wt <- compute_W(st, obs$U, tv$rates_A, tv$rates_C, unname(TT))
    for (j in seq_along(TT)) {
      tt <- TT[[j]]; fl <- FL[[if (tt <= 2) "2" else "4"]]
      P <- obs$X >= tt & is.finite(Wt[, j]) & Wt[, j] > 0
      rows[[length(rows) + 1]] <- cbind(data.frame(strategy = sn, t = names(TT)[j]), wshares(Wt[P, j], fl$any[P], fl$A[P], fl$C[P]))
    }
    times <- event_times(obs); W <- compute_W(st, obs$U, tv$rates_A, tv$rates_C, times)
    ev <- which(obs$delta == 1 & obs$X < TAU); we <- W[cbind(ev, match(obs$X[ev], times))]
    ok <- is.finite(we) & we > 0; ev <- ev[ok]; we <- we[ok]
    fe <- ifelse(obs$X[ev] <= 2, FL$`2`$any[ev], FL$`4`$any[ev])
    rows[[length(rows) + 1]] <- data.frame(strategy = sn, t = "events<5", n_pos = length(we), n_flag = sum(fe),
      share_subjects = mean(fe), share_mass = sum(we[fe]) / sum(we),
      share_mass_A = sum(we[ifelse(obs$X[ev] <= 2, FL$`2`$A[ev], FL$`4`$A[ev])]) / sum(we),
      share_mass_C = sum(we[ifelse(obs$X[ev] <= 2, FL$`2`$C[ev], FL$`4`$C[ev])]) / sum(we),
      top10_share_flagged = NA, top10_mass_share_flagged = NA, top10_share_of_total = NA,
      max_norm_weight = if (length(we)) max(we) / sum(we) else NA_real_,
      max_flagged = if (length(we)) as.numeric(fe[which.max(we)]) else NA_real_, ess = sum(we)^2 / sum(we^2))
  }
  do.call(rbind, rows)
}

## (e) intervals (Table 2, Web Table W5): the coverage of the truth by the closed 95% percentile interval
##     (lo <= truth <= hi; lo and hi the 2.5% and 97.5% quantiles, R's type 7, of the B draws of a scheme) and
##     its width hi - lo
cover_width <- function(lo, hi, truth) list(cover = lo <= truth & truth <= hi, width = hi - lo)

## (f) Figure 1 (this script only): for one replicate and the intensity sets `fits` (named; the true
##     intensities first), (a)-(b) the fitted against the true log initiation intensity on (2, 3] of the
##     subjects untreated and under observation at t = 2 (X >= 2, U >= 2); (c)-(d)
##     log R^never_i(t) = Lambda^A_i(t), the unnormalized treatment factor of the weight before 1/G, at t = 2
##     and 4 of the subjects under observation at t with R > 0; $points: one row per subject and panel
##     (log W = log R - log G added, not plotted); $stats: n, mean, SD, 99th percentile, maximum and minimum
##     of log R and log W, and n, correlation, SD ratio and RMSE of the fits
figure1_data <- function(obs, fits) {
  ar <- which(obs$X >= 2 & obs$U >= 2)
  true2 <- log(fits[[1]]$rates_A[ar, 3])                                # interval (2, 3]
  pts <- list(); st <- list(); lw <- list()
  for (tt in c(2, 4)) for (m in names(fits)) {
    R <- compute_R(STRATEGIES$never, obs$U, fits[[m]]$rates_A, tt)[, 1]
    W <- compute_W(STRATEGIES$never, obs$U, fits[[m]]$rates_A, fits[[m]]$rates_C, tt)[, 1]
    k <- obs$X >= tt & R > 0; x <- log(R[k]); lw[[paste(m, tt)]] <- log(W[k])
    pts[[length(pts) + 1]] <- data.frame(panel = if (tt == 2) "(c)" else "(d)", method = m, t = tt, subject = which(k),
                                         true_loglambda = NA_real_, loglambda = NA_real_, logR = x, logW = log(W[k]))
    st[[paste("logR", m, tt)]] <- c(n = length(x), mean = mean(x), sd = sd(x), q99 = unname(quantile(x, 0.99)), max = max(x), min = min(x))
  }
  for (j in seq_along(fits)[-1]) {
    m <- names(fits)[j]; y <- log(fits[[m]]$rates_A[ar, 3])
    pts[[length(pts) + 1]] <- data.frame(panel = c("(a)", "(b)")[j - 1], method = m, t = 2, subject = ar, true_loglambda = true2,
                                         loglambda = y, logR = NA_real_, logW = NA_real_)
    st[[paste("loglambda", m)]] <- c(n = length(y), corr = cor(true2, y), sd_ratio = sd(y) / sd(true2), rmse = sqrt(mean((y - true2)^2)))
  }
  for (nm in names(lw)) { x <- lw[[nm]]
    st[[paste("logW", nm)]] <- c(n = length(x), mean = mean(x), sd = sd(x), q99 = unname(quantile(x, 0.99)), max = max(x), min = min(x)) }
  cols <- c("n", "mean", "sd", "q99", "max", "min", "corr", "sd_ratio", "rmse")
  stats <- data.frame(stat = names(st), t(vapply(st, function(v) v[cols], numeric(length(cols)))), row.names = NULL)
  names(stats)[-1] <- cols
  stats$panel <- ifelse(startsWith(stats$stat, "logW"), "not plotted", ifelse(grepl(" 2$", stats$stat), "(c)", ifelse(grepl(" 4$", stats$stat), "(d)",
                        c("(a)", "(b)")[match(sub("^loglambda ", "", stats$stat), names(fits)[-1])])))
  list(points = do.call(rbind, pts), stats = stats)
}

## -----------------------------------------------------------------------------
## 6. One cell of one replicate: data and records once, then each requested method, one
##    result file per method
## -----------------------------------------------------------------------------
## No method draws from the random stream of the data (the IPW fits are deterministic and tvsb_rates()
## restores the stream), so a result depends only on (cell, seed, method), as in the paper's runs. A
## TVSurvBART model that fails is not an error: its file has NA estimates and failed = 1 in tvsb$diag (none
## failed in the paper's runs).
run_cell <- function(seed, cell, methods, files) {
  cl   <- CELLS[[cell]]
  obs  <- gen_data(cl$id, seed, cl$n, cl$assign, cl$effect)
  orc  <- oracle_rates(obs)
  prep <- prep_ph(obs)                                                  # records of PH-, Correct- and TVSurvBART-IPW
  for (m in methods) tryCatch({
    t0 <- proc.time()[[3]]
    res <- list(seed = seed, cell = cell, id = cl$id, assign = cl$assign, effect = cl$effect, loss = cl$loss, n = cl$n,
                method = m, estimator = METHODS[[m]], alpha_C = ALPHA_C[[as.character(cl$id)]],
                cens_realized = mean(obs$delta == 0 & obs$X < TAU),     # realized loss to follow-up P{C < min(T, 5)}
                n_events = sum(obs$delta), n_init = sum(is.finite(obs$U)))
    fit <- switch(m, unweighted = orc, oracle = orc, ph = ph_rates(prep), correct = correct_fit_gated(prep),
                  tvsurvbart = tvsb_rates(prep, seed = seed_data(cl$id, seed)))   # (the unweighted run ignores the rates)
    rt  <- fit[c("rates_A", "rates_C")]
    est <- estimate_strategies(obs, rt$rates_A, rt$rates_C, taus = TAUS, mode = if (m == "unweighted") "unweighted" else "ipw")
    res$psi <- est$psi                                                  # the 12 targets "early@3", ..., "early-late@5"
    if (m == "correct" && !fit$ok) res$psi[] <- NA_real_               # a fit that fails the gate gives NA estimates
    res$unsup <- sum(!vapply(est$fits, function(f) f$supported, logical(1)))   # strategies whose risk set empties before 5
    if (m != "unweighted") {
      ok <- all(is.finite(unlist(rt)))                                  # FALSE when an intensity is not finite
      res[c("rates_A", "rates_C")] <- rt                                # n x 5 intensities: further criteria need no refit
      res$wd <- weight_diag(obs, rt, WLAB[[m]])
      if (ok) res[c("support", "caps")] <- list(support_ds(obs, rt), caps_ds(obs, rt))
      if (m != "correct") res$coxmsm <- coxmsm_columns(obs, setNames(list(rt), WLAB[[m]]), taus = TAUS)
    }
    if (m == "correct") res$correct <- list(diag = fit$diag, coef = fit$fa$coef)
    if (m == "tvsurvbart") {
      ch <- tvsb_chain_psi(obs, fit)                                    # per-chain estimates and their Monte Carlo SE
      res$tvsb <- list(chain_psi = ch$chain, mcse = ch$mcse, diag = fit$diag, conv = fit$conv, conv_subj = fit$conv_subj,
                       flags = if (ok) flag_shares(obs, fit), rates_A_chain = fit$rates_A_chain,
                       rates_C_chain = fit$rates_C_chain, meta = fit$meta)
    }
    res$secs <- proc.time()[[3]] - t0
    tmp <- paste0(files[[m]], ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, files[[m]])
    cat(sprintf("  %s: %.1f min\n", m, res$secs / 60))
  }, error = function(e) cat("  ", m, " FAILED: ", conditionMessage(e), "\n", sep = ""))   # no file: redone at the next run
}

file_of <- function(cell, seed, m) file.path(OUT, sprintf("sim1_%s_seed%03d_%s.rds", cell, seed, m))
n_sel <- 0                                                  # (seed, study, cell) selections
if (!"--summary" %in% args) for (seed in SEEDS) for (study in STUDY) {
  st <- STUDIES[[study]]; if (!seed %in% st$seeds) next
  for (cell in intersect(st$cells, opt("cells") %||% st$cells)) {
    ms <- intersect(st$methods, opt("methods") %||% st$methods)
    if (!length(ms)) next                                    # this study has none of the requested methods
    n_sel <- n_sel + 1
    files <- setNames(lapply(ms, function(m) file_of(cell, seed, m)), ms)
    todo <- ms[!file.exists(unlist(files))]
    if (!length(todo)) next
    cat(sprintf("[%s] seed %d, cell %s: %s\n", format(Sys.time(), "%H:%M"), seed, cell, paste(todo, collapse = ", ")))
    tryCatch(run_cell(seed, cell, todo, files[todo]), error = function(e) cat("  FAILED:", conditionMessage(e), "\n"))   # data generation
  }
}
if (!"--summary" %in% args && !n_sel)
  cat("Nothing to run: no seed, cell or method of the chosen studies (--study) matches the selection\n")

## -----------------------------------------------------------------------------
## 7. Summary over replicates: means, Monte Carlo SEs, differences paired by seed
## -----------------------------------------------------------------------------
summarize <- function() {
  files <- list.files(OUT, "^sim1_.*_seed[0-9]+_.*\\.rds$", full.names = TRUE)
  if (!length(files)) { cat("No result files in ", OUT, "\n", sep = ""); return(invisible(NULL)) }
  slim <- function(f) {                                                 # without the matrices and per-subject vectors
    r <- readRDS(f); if (!is.list(r) || is.null(r[["psi"]])) return(NULL)
    r[c("rates_A", "rates_C")] <- NULL
    if (!is.null(r[["tvsb"]])) r[["tvsb"]][c("conv_subj", "rates_A_chain", "rates_C_chain", "meta")] <- NULL
    r
  }
  R <- Filter(Negate(is.null), lapply(files, slim))
  ## (elements are taken with [[ ]], never with `$`, which also matches partial names)
  ## stack(get): the data.frames get(r) of all result files stacked, keys cell, seed and method in front
  stack <- function(get) {
    L <- lapply(R, get); k <- vapply(L, NROW, 0L); if (!sum(k)) return(NULL)
    data.frame(cell = rep(vapply(R, `[[`, "", "cell"), k), seed = rep(sapply(R, `[[`, "seed"), k),
               method = rep(vapply(R, `[[`, "", "method"), k), do.call(rbind, L[k > 0]), row.names = NULL, check.names = FALSE)
  }
  by_group <- function(D, by, f) {
    g <- lapply(D[by], function(v) addNA(factor(v), ifany = TRUE))   # NA is a group of its own
    out <- do.call(rbind, lapply(split(D, g, drop = TRUE), function(x)
      data.frame(x[1, by, drop = FALSE], n_rep = nrow(x), t(f(x)), check.names = FALSE)))
    rownames(out) <- NULL; out
  }
  written <- character(0)                                               # the CSVs this summary writes
  wr <- function(x, name) { f <- paste0("summary_sim1_", name, ".csv"); write.csv(x, file.path(OUT, f), row.names = FALSE)
    written <<- c(written, f); invisible(x) }
  op <- options(width = 220, digits = 3); on.exit(options(op))
  TGT <- c("early", "late", "never", "early-never", "late-never", "early-late")
  TN  <- as.vector(t(outer(TGT, TAUS, paste, sep = "@")))             # early@3, early@5, late@3, ...
  EO  <- c(unname(METHODS), paste0("CoxMSM-", WLAB[c("oracle", "ph", "tvsurvbart")]))   # display order of the estimators
  co  <- function(x) match(x, names(CELLS))
  CI  <- data.frame(cell = names(CELLS), id = vapply(CELLS, `[[`, 0, "id"), assign = vapply(CELLS, `[[`, "", "assign"),
                    effect = vapply(CELLS, `[[`, "", "effect"), loss = vapply(CELLS, `[[`, 0, "loss"), n = vapply(CELLS, `[[`, 0, "n"))
  info <- function(D) cbind(CI[match(D$cell, CI$cell), ], D[names(D) != "cell"], row.names = NULL)   # design columns
  split_tn <- function(D) cbind(D[seq_len(match("target", names(D)) - 1)], target = sub("@.*$", "", D$target),
                                tau = as.numeric(sub("^.*@", "", D$target)), D[-seq_len(match("target", names(D)))])
  q_ <- function(x, p) if (all(is.na(x))) NA_real_ else unname(quantile(x, p, na.rm = TRUE))
  mean_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  med_na  <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
  max_na  <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  min_na  <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
  TR <- lapply(setNames(nm = unique(vapply(R, `[[`, "", "effect"))), truth_of)   # true RMSTs (section 3)
  truth <- function(cell, tn) { tr <- TR[[CELLS[[cell]]$effect]]; c(tr$psi[[tn]], tr$se[[tn]]) }
  ## bias = mean error, MCSE = SD / sqrt(R), z = bias / sqrt(MCSE^2 + truth SE^2), SD, RMSE and its MCSE
  ## sd(err^2) / (2 RMSE sqrt(R)), over the R = n_ok replicates with an estimate
  stat_row <- function(x, th, th_se) {
    x <- x[!is.na(x)]; R <- length(x); err <- x - th; rmse <- sqrt(mean(err^2)); mc <- sd(x) / sqrt(R)
    c(truth = th, truth_se = th_se, n_ok = R, mean = mean(x), bias = mean(err), mcse = mc, z = mean(err) / sqrt(mc^2 + th_se^2),
      sd = sd(x), rmse = rmse, mcse_rmse = sd(err^2) / (2 * rmse * sqrt(R)))
  }
  gate_ok <- function(r) r[["method"]] != "correct" || isTRUE(r[["correct"]][["diag"]][["gate_ok"]] == 1)

  ## estimates: the method's 12 targets and, for oracle, ph and tvsurvbart, the Cox-MSM with the same weights
  EST <- stack(function(r) {
    cx <- r[["coxmsm"]]; k <- grep("^CoxMSM-", names(cx))
    data.frame(estimator = c(rep(r[["estimator"]], length(r[["psi"]])), sub("[|].*$", "", names(cx)[k])),
               target = c(names(r[["psi"]]), sub("^.*[|]", "", names(cx)[k])), value = c(unname(r[["psi"]]), unname(cx[k])))
  })
  ## point estimation (Web Table W1): every cell, tau, target and estimator, the Cox-MSM with each of the
  ## three weight sets, Correct-IPW in the linear cells; n_rep = replicates run, n_ok = those with an estimate
  ## (n_ok < n_rep where a weighted risk set empties before tau; the Cox-MSM is then still defined)
  pt <- by_group(EST, c("cell", "estimator", "target"), function(x) { tr <- truth(x$cell[1], x$target[1]); stat_row(x$value, tr[1], tr[2]) })
  pt <- split_tn(pt); pt <- wr(info(pt[order(co(pt$cell), pt$tau, match(pt$target, TGT), match(pt$estimator, EO)), ]), "point")
  ## Table 1: cell nonlin_tv15 at tau = 5, Unweighted, Oracle-IPW, PH-IPW, TVSurvBART-IPW and the Cox-MSM with
  ## the TVSurvBART-IPW weights (its rows of Web Table W1)
  T1E <- c("Unweighted", "Oracle-IPW", "PH-IPW", "TVSurvBART-IPW", "CoxMSM-TVSurvBART")
  t1 <- pt[pt$cell == "nonlin_tv15" & pt$tau == 5 & pt$estimator %in% T1E, ]
  t1 <- t1[order(match(t1$target, TGT), match(t1$estimator, T1E)), c("target", "estimator", "truth", "truth_se", "n_ok", "bias", "mcse", "z", "sd", "rmse", "mcse_rmse")]
  t1$estimator[t1$estimator == "CoxMSM-TVSurvBART"] <- "Cox-MSM (TVSurvBART weights)"
  if (nrow(t1)) wr(t1, "table1")
  ## direct estimator against the Cox-MSM with the same weights and clones (Table 3: cell nonlin_tv15,
  ## TVSurvBART-IPW weights, tau = 5; Web Table W2: every cell and weight set): bias, MCSE, SD and RMSE of
  ## both, the paired gap Cox-MSM minus direct (on the replicates with both), its SE and the correlation, and
  ## the RMSE ratio Cox-MSM / direct
  dw <- EST$method %in% c("oracle", "ph", "tvsurvbart"); cox <- startsWith(EST$estimator, "CoxMSM")
  DC <- merge(EST[dw & !cox, c("cell", "seed", "method", "target", "value")], EST[dw & cox, c("cell", "seed", "method", "target", "value")],
              by = c("cell", "seed", "method", "target"), suffixes = c("_direct", "_cox"))
  t3 <- if (nrow(DC)) by_group(DC, c("cell", "method", "target"), function(x) {
    tr <- truth(x$cell[1], x$target[1]); d <- x$value_direct; cx <- x$value_cox; ok <- !is.na(d) & !is.na(cx); g <- cx[ok] - d[ok]
    a <- stat_row(d, tr[1], tr[2])[c("bias", "mcse", "sd", "rmse")]; b <- stat_row(cx, tr[1], tr[2])[c("bias", "mcse", "sd", "rmse")]
    c(truth = tr[[1]], setNames(a, paste0("direct_", names(a))), setNames(b, paste0("coxmsm_", names(b))), gap = mean(g),
      gap_se = sd(g) / sqrt(length(g)), paired_cor = cor(cx[ok], d[ok]), rmse_ratio_coxmsm_direct = b[["rmse"]] / a[["rmse"]],
      direct_n_ok = sum(!is.na(d)), coxmsm_n_ok = sum(!is.na(cx)), gap_n = sum(ok))
  })
  if (!is.null(t3)) {
    t3 <- split_tn(data.frame(t3["cell"], weights = unname(WLAB[t3$method]), t3[-(1:2)], check.names = FALSE))
    t3 <- wr(info(t3[order(co(t3$cell), t3$tau, match(t3$target, TGT), match(t3$weights, WLAB)), ]), "coxmsm")
  }
  ## convergence of the Cox-MSM fits (optim() converged) per cell and weight set, over the replicates: a check
  ## (every fit converged in the paper's runs)
  CC <- stack(function(r) { cx <- r[["coxmsm"]]; k <- grep("^cox_conv:", names(cx))
    if (length(k)) data.frame(weights = sub("^cox_conv:", "", names(cx)[k]), conv = unname(cx[k])) })
  if (!is.null(CC)) {
    cc <- by_group(CC, c("cell", "weights"), function(x) c(converged = sum(x$conv %in% 1), not_converged = sum(x$conv %in% 0),
                                                         na = sum(is.na(x$conv))))
    wr(info(cc[order(co(cc$cell), match(cc$weights, WLAB)), ]), "coxmsm_convergence")
  }
  ## run summary (text: realized loss to follow-up; Web Table W1 notes): per cell the calibrated alpha_C, the
  ## realized loss P{C < min(T, 5)}, events and initiations (means over the replicates), and per method the
  ## result files, the strategies whose weighted risk set empties before 5 (summed over the replicates),
  ## failed TVSurvBART fits and the mean minutes per TVSurvBART fit (on the machines that wrote the files)
  K <- data.frame(cell = vapply(R, `[[`, "", "cell"), seed = sapply(R, `[[`, "seed"), method = vapply(R, `[[`, "", "method"),
                  alpha_C = vapply(R, `[[`, 0, "alpha_C"), cens_realized = vapply(R, `[[`, 0, "cens_realized"),
                  n_events = sapply(R, `[[`, "n_events"), n_init = sapply(R, `[[`, "n_init"), unsup = sapply(R, `[[`, "unsup"),
                  failed = vapply(R, function(r) if (is.null(r[["tvsb"]])) NA_real_ else
                    as.numeric(any(r[["tvsb"]][["diag"]][c("A_failed", "C_failed")] != 0)), 0), minutes = vapply(R, `[[`, 0, "secs") / 60)
  run <- by_group(K[!duplicated(K[c("cell", "seed")]), ], "cell", function(x) c(alpha_C = x$alpha_C[1],
    realized_loss = mean(x$cens_realized), mean_events = mean(x$n_events), mean_initiated = mean(x$n_init)))
  for (m in names(METHODS)) {
    run[[paste0("files_", m)]] <- vapply(run$cell, function(cl) sum(K$method == m & K$cell == cl), 0)
    run[[paste0("unsupported_", m)]] <- vapply(run$cell, function(cl) { u <- K$unsup[K$method == m & K$cell == cl]; if (length(u)) sum(u) else NA_real_ }, 0)
  }
  tv <- K$method == "tvsurvbart"
  run$tvsb_fits_failed <- vapply(run$cell, function(cl) if (any(tv & K$cell == cl)) sum(K$failed[tv & K$cell == cl]) else NA_real_, 0)
  run$tvsb_minutes_mean <- vapply(run$cell, function(cl) mean_na(K$minutes[tv & K$cell == cl]), 0)
  run <- wr(info(run[order(co(run$cell)), ]), "run")
  ## weight diagnostics at t = 2 and 4 (text): means over the replicates of the number at risk with a positive
  ## weight, the Kish ESS, and the 99th percentile and maximum of log W, per cell, weight set and strategy
  WD <- stack(function(r) if (!is.null(r[["wd"]])) { p <- do.call(rbind, strsplit(names(r[["wd"]]), ":", fixed = TRUE))
    data.frame(weights = p[, 2], strategy = p[, 3], t = as.numeric(p[, 4]), stat = p[, 5], value = unname(r[["wd"]])) })
  if (!is.null(WD)) {
    wd <- by_group(WD, c("cell", "weights", "strategy", "t", "stat"), function(x) c(mean = mean(x$value, na.rm = TRUE)))
    wr(wd[order(co(wd$cell), match(wd$weights, WLAB), match(wd$strategy, names(STRATEGIES)), wd$t,
                match(wd$stat, c("n_pos", "ess", "q99logW", "maxlogW"))), ], "weights")
  }
  ## support of the weights (Web Table W3): per cell, weight set, strategy and time t = 2, 4, 5- (5 - 1e-8)
  ## and u_K (the last pooled event time below 5), over the replicates: number of replicates with the
  ## statistic defined, mean, median, 10th percentile, minimum and maximum of the at-risk count, the
  ## positive-weight count n_pos, the Kish ESS, quantiles of W, log W and W / mean(W) and the largest share
  ## max W / sum W; and the number (count) and share (mean) of replicates with ESS < 10, n_pos < 10, either,
  ## or n_pos = 0 (an empty set counts as failing both)
  SF <- stack(function(r) if (gate_ok(r)) r[["support"]][["fixed"]])
  if (!is.null(SF)) {
    SF$weights <- unname(WLAB[SF$method])
    STATS <- c("n_at_risk", "n_pos", "ess", "q50W", "q90W", "q99W", "maxW", "q99logW", "maxlogW", "q99normW", "maxnormW", "max_share")
    sup <- do.call(rbind, lapply(split(SF, SF[c("cell", "weights", "strategy", "time_label")], drop = TRUE), function(x) {
      st <- c(if (x$time_label[1] == "u_K") "time_value", STATS); e0 <- ifelse(is.na(x$ess), 0, x$ess); np <- x$n_pos
      hit <- list(tally_ess_lt_10 = e0 < 10, tally_npos_lt_10 = np < 10, tally_ess_or_npos_lt_10 = e0 < 10 | np < 10, tally_npos_eq_0 = np == 0)
      s <- function(f) vapply(st, function(v) f(x[[v]]), 0); na4 <- rep(NA_real_, length(hit))
      data.frame(x[1, c("cell", "weights", "strategy", "time_label")], stat = c(st, names(hit)), n_rep = nrow(x),
                 n_defined = c(s(function(v) sum(!is.na(v))), rep(nrow(x), length(hit))), mean = c(s(mean_na), vapply(hit, mean, 0)),
                 median = c(s(function(v) q_(v, 0.5)), na4), p10 = c(s(function(v) q_(v, 0.1)), na4), min = c(s(min_na), na4),
                 max = c(s(max_na), na4), count = c(rep(NA_real_, length(st)), vapply(hit, sum, 0)), row.names = NULL)
    }))
    wr(sup[order(co(sup$cell), match(sup$weights, WLAB), match(sup$strategy, names(STRATEGIES)), match(sup$time_label, c("2", "4", "5-", "u_K"))), ], "support")
  }
  ## last supported times (Web Table W3): per cell, weight set and strategy, the last pooled event time
  ## below 5 with a positive weighted risk set (t0; = u_K when the set never empties), the replicates in which
  ## it empties before 5 (seeds, first empty event time t_bad with its mean, minimum and maximum, t0), the
  ## supremum of positive-weight time (median, minimum, mean, 10th percentile, maximum, and its numerical
  ## check), and the illustrative adequate-support rule m/10 (n_pos >= m and ESS >= 10 at every
  ## pooled event time below 5, m = 20 and 10): its last time (mean, median, 10th percentile, minimum), the
  ## replicates where it holds up to u_K or first fails before 3, 4 and 5, and whether n_pos, the ESS or both
  ## fail first
  SR <- stack(function(r) if (gate_ok(r)) r[["support"]][["record"]])
  if (!is.null(SR)) {
    SR$weights <- unname(WLAB[SR$method])
    rec <- do.call(rbind, lapply(split(SR, SR[c("cell", "weights", "strategy")], drop = TRUE), function(x) {
      x <- x[order(x$seed), ]; us <- x$supported == 0
      out <- data.frame(x[1, c("cell", "weights", "strategy")], n_rep = nrow(x), t0_mean = mean(x$t0), t0_median = q_(x$t0, 0.5),
                        t0_p10 = q_(x$t0, 0.1), t0_min = min(x$t0), t0_max = max(x$t0), n_supported_before_5 = sum(!us),
                        n_unsupported_before_5 = sum(us), unsupported_seeds = paste(x$seed[us], collapse = "; "),
                        t_bad_of_unsupported = paste(sprintf("%.6f", x$t_bad[us]), collapse = "; "),
                        t0_of_unsupported = paste(sprintf("%.6f", x$t0[us]), collapse = "; "),
                        t_bad_mean = if (any(us)) mean(x$t_bad[us]) else NA_real_, t_bad_min = if (any(us)) min(x$t_bad[us]) else NA_real_,
                        t_bad_max = if (any(us)) max(x$t_bad[us]) else NA_real_, n_t0_equals_uK = sum(x$t0 == x$uK),
                        uK_median = q_(x$uK, 0.5), uK_min = min(x$uK), sup_median = q_(x$sup_pos_time, 0.5), sup_min = min(x$sup_pos_time),
                        sup_mean = mean(x$sup_pos_time), sup_p10 = q_(x$sup_pos_time, 0.1), sup_max = max(x$sup_pos_time),
                        n_sup_lt_5 = sum(x$sup_pos_time < 5), n_sup_check_failed = sum(x$sup_check_ok != 1), row.names = NULL)
      for (m in c(20, 10)) {
        p <- paste0("adq", m, "_"); last <- x[[paste0(p, "last")]]; ft <- x[[paste0(p, "fail_time")]]; fl <- !is.na(ft)
        fn <- x[[paste0(p, "fail_npos")]] < m; fe <- x[[paste0(p, "fail_ess")]] < 10
        out[paste0(p, c("mean", "median", "p10", "min", "n_holds_lt5", "n_fail_lt3", "n_fail_lt4", "n_fail_lt5", "n_first_fail_npos_only",
                        "n_first_fail_ess_only", "n_first_fail_both"))] <- list(mean(last), q_(last, 0.5), q_(last, 0.1), min(last), sum(!fl),
          sum(fl & ft < 3), sum(fl & ft < 4), sum(fl), sum(fl & fn & !fe), sum(fl & !fn & fe), sum(fl & fn & fe))
      }
      out
    }))
    wr(rec[order(co(rec$cell), match(rec$weights, WLAB), match(rec$strategy, names(STRATEGIES))), ], "support_record")
  }
  ## caps of 10 and 20 on the likelihood ratio R, applied before the censoring factor 1/G (Web Table W4; the
  ## paper shows cells nonlin_const15 and nonlin_tv15): per cell, weight set, target and cap (Inf = uncapped),
  ## the mean, bias against the (uncapped) truth, MCSE, SD and RMSE of the capped estimates, and the change
  ## capped minus uncapped per replicate (mean, SD, extremes, mean, median and 90th percentile of its absolute
  ## value, replicates changed)
  CP <- stack(function(r) if (!is.null(r[["caps"]]) && gate_ok(r)) { P <- r[["caps"]][["psi"]]; u <- r[["psi"]]
    data.frame(cap = rep(c(Inf, as.numeric(rownames(P))), each = length(u)), target = names(u),
               value = unname(c(u, t(P[, names(u), drop = FALSE]))), uncapped = unname(u)) })
  if (!is.null(CP)) {
    CP$weights <- unname(WLAB[CP$method])
    caps <- by_group(CP, c("cell", "weights", "target", "cap"), function(x) {
      tr <- truth(x$cell[1], x$target[1]); v <- x$value; ok <- !is.na(v); ch <- v - x$uncapped
      c(truth_uncapped = tr[[1]], truth_se = tr[[2]], mean = mean(v[ok]), bias_vs_uncapped_truth = mean(v[ok]) - tr[[1]],
        mcse = sd(v[ok]) / sqrt(sum(ok)), sd = sd(v[ok]), rmse = sqrt(mean((v[ok] - tr[[1]])^2)), n_ok = sum(ok),
        change_mean = mean(ch, na.rm = TRUE), change_sd = sd(ch, na.rm = TRUE), change_min = min_na(ch), change_max = max_na(ch),
        change_max_abs = max_na(abs(ch)), change_mean_abs = mean(abs(ch), na.rm = TRUE), change_median_abs = q_(abs(ch), 0.5),
        change_p90_abs = q_(abs(ch), 0.9), share_changed_gt_1e12 = mean(abs(ch[ok]) > 1e-12), n_changed_gt_1e12 = sum(abs(ch[ok]) > 1e-12))
    })
    caps <- split_tn(caps)
    wr(caps[order(co(caps$cell), match(caps$weights, WLAB), caps$tau, match(caps$target, TGT), caps$cap), ], "caps")
  }
  ## fractions affected by the caps (Web Table W4): per cell, weight set, strategy, cap and horizon, at
  ## t = 2, 4, 5- the subjects of the positive-weight risk set (X >= t, 0 < W(t) < Inf, W uncapped) with
  ## R(t-) > cap, as a count (a_) and as uncapped weight mass (b_); pooled over the event times u < tau, the
  ## positive at-risk entries with R > cap (c_), the subjects ever capped (d_) and the weight of the events
  ## capped (e_). pooled_fraction = sum of the numerators / sum of the denominators over the replicates;
  ## mean ... min = the per-replicate share num / den over the n_defined replicates with den > 0;
  ## mean_denominator = mean number of subjects, entries or events behind den
  CF <- stack(function(r) if (!is.null(r[["caps"]]) && gate_ok(r)) r[["caps"]][["frac"]])
  if (!is.null(CF)) {
    CF$weights <- unname(WLAB[CF$method])
    cfs <- by_group(CF, c("cell", "weights", "strategy", "cap", "horizon_type", "horizon", "measure"), function(x) {
      v <- x$num / x$den; d <- !is.na(v)
      c(n_defined = sum(d), pooled_fraction = sum(x$num) / sum(x$den), mean = mean_na(v), median = q_(v, 0.5), p90 = q_(v, 0.9),
        max = max_na(v), min = min_na(v), share_datasets_gt0 = mean(v[d] > 0), mean_denominator = mean(x$n))
    })
    wr(cfs[order(co(cfs$cell), match(cfs$weights, WLAB), match(cfs$strategy, names(STRATEGIES)), cfs$cap,
                 match(cfs$horizon, c("2", "4", "5-", "tau=3", "tau=5")), cfs$measure), ], "caps_fraction")
  }
  ## TVSurvBART convergence and Monte Carlo precision (Web Table W7), per cell: failed fits; the replicates
  ## whose total Lambda(2) and Lambda(4) have R-hat < 1.01 (bulk ESS > 400) in both models; the log-likelihood
  ## criterion R-hat < 1.01 and ESS > 400 per model and its mean R-hat and ESS; the per-subject R-hat of
  ## Lambda_i(2) (mean share above 1.01, maximum); the Monte Carlo SE of the pooled estimate (SD over the 4
  ## chains / 2) against the estimator's SD over the replicates (largest mean and RMS ratio over the 12
  ## targets, share of the fits with all 12 ratios below 0.1, largest variance
  ## inflation 1 + mean(MCSE^2) / variance); minutes of the two models' chains and of the whole method
  TV <- stack(function(r) if (!is.null(r[["tvsb"]])) { tv <- r[["tvsb"]]
    data.frame(t(tv[["diag"]]), t(tv[["conv"]]), t(setNames(tv[["mcse"]], paste0("mcse:", names(tv[["mcse"]])))),
               t(setNames(r[["psi"]], paste0("est:", names(r[["psi"]])))), minutes = r[["secs"]] / 60, check.names = FALSE) })
  if (!is.null(TV)) {
    lt <- function(v, a) !is.na(v) & v < a; gt <- function(v, a) !is.na(v) & v > a
    conv <- by_group(TV, "cell", function(x) {
      failed <- is.na(x$A_failed) | is.na(x$C_failed) | x$A_failed != 0 | x$C_failed != 0
      M <- matrix(vapply(TN, function(tn) x[[paste0("mcse:", tn)]], numeric(nrow(x))), nrow(x))
      E <- matrix(vapply(TN, function(tn) x[[paste0("est:", tn)]], numeric(nrow(x))), nrow(x))
      Rt <- sweep(M, 2, apply(E, 2, sd, na.rm = TRUE), "/"); vif <- 1 + colMeans(M^2, na.rm = TRUE) / apply(E, 2, var, na.rm = TRUE)
      c(chains = mean_na(x$chains), share_failed = mean(failed),
        share_Lam_rhat_lt_1.01_both = mean(!failed & lt(x$A_Lam2_rhat, 1.01) & lt(x$A_Lam4_rhat, 1.01) & lt(x$C_Lam2_rhat, 1.01) & lt(x$C_Lam4_rhat, 1.01)),
        share_Lam_ess_gt_400_both = mean(!failed & gt(x$A_Lam2_ess, 400) & gt(x$A_Lam4_ess, 400) & gt(x$C_Lam2_ess, 400) & gt(x$C_Lam4_ess, 400)),
        share_loglik_ok_A = mean(!failed & lt(x$A_loglik_rhat, 1.01) & gt(x$A_loglik_ess, 400)),
        share_loglik_ok_C = mean(!failed & lt(x$C_loglik_rhat, 1.01) & gt(x$C_loglik_ess, 400)),
        mean_loglik_rhat_A = mean_na(x$A_loglik_rhat), mean_loglik_ess_A = mean_na(x$A_loglik_ess),
        mean_loglik_rhat_C = mean_na(x$C_loglik_rhat), mean_loglik_ess_C = mean_na(x$C_loglik_ess),
        mean_subj_share_rhat_gt_1.01_A = mean_na(x$A_subj_share_gt_1.01), mean_subj_share_rhat_gt_1.01_C = mean_na(x$C_subj_share_gt_1.01),
        max_subj_rhat_A = max_na(x$A_subj_rhat_max), max_subj_rhat_C = max_na(x$C_subj_rhat_max),
        max_mean_mcse_over_sd = max(colMeans(Rt, na.rm = TRUE)), max_rms_mcse_over_sd = max(sqrt(colMeans(Rt^2, na.rm = TRUE))),
        share_fits_all12_lt_0.10 = if (all(is.na(Rt))) NA_real_ else
          mean(!failed & apply(Rt < 0.10, 1, function(v) any(!is.na(v)) && all(v, na.rm = TRUE))),
        max_vif = max(vif),
        mean_minutes_tvsb = mean_na(x$A_sec + x$C_sec) / 60, mean_minutes = mean(x$minutes), max_minutes = max(x$minutes))
    })
    wr(conv[order(co(conv$cell)), ], "convergence")
    ## per target: mean and maximum Monte Carlo SE, the estimator's SD over the replicates and their ratio
    mc <- do.call(rbind, lapply(split(TV, TV$cell), function(x) do.call(rbind, lapply(TN, function(tn) {
      m <- x[[paste0("mcse:", tn)]]; e <- x[[paste0("est:", tn)]]; s <- if (sum(!is.na(e)) > 1) sd(e, na.rm = TRUE) else NA_real_
      data.frame(cell = x$cell[1], target = tn, n_rep = nrow(x), mean_mcse = mean_na(m), max_mcse = max_na(m), sd_estimator = s,
                 mean_mcse_over_sd = mean_na(m) / s, n_ok = sum(!is.na(m)))
    }))))
    mc <- split_tn(mc); wr(mc[order(co(mc$cell), mc$tau, match(mc$target, TGT)), ], "convergence_mcse")
    ## per-subject R-hat and bulk ESS of Lambda_i(t), per cell, model and t = 2, 4: medians over the fits of
    ## the per-fit summaries over the subjects with exposure in [0, t] (all_) and those whose records cover
    ## [0, t] (cov_), the share of fits whose cov subjects all have R-hat < 1.01 and ESS > 400, and the R-hat
    ## and ESS of the cov means of Lambda_i(t) and exp(Lambda_i(t)) (extremes over the fits, share of fits
    ## meeting both criteria)
    sj <- do.call(rbind, lapply(split(TV, TV$cell), function(x) do.call(rbind, lapply(c("A", "C"), function(m) do.call(rbind, lapply(c(2, 4), function(t) {
      v <- function(s) x[[sprintf("%s_t%d_%s", m, t, s)]]
      rw <- v("wmeanLam_rhat"); ew <- v("wmeanLam_ess"); re <- v("wmeanExpLam_rhat"); ee <- v("wmeanExpLam_ess")
      data.frame(cell = x$cell[1], model = m, t = t, n_rep = nrow(x), reps_with_conv = sum(!is.na(v("all_n"))),
                 all_n = med_na(v("all_n")), cov_n = med_na(v("cov_n")), all_rhat_med = med_na(v("all_rhat_med")),
                 all_rhat_p90 = med_na(v("all_rhat_p90")), all_rhat_max = med_na(v("all_rhat_max")),
                 all_share_rhat_gt_1.01 = med_na(v("all_rhat_share_gt_1.01")), all_ess_med = med_na(v("all_ess_med")),
                 all_ess_p10 = med_na(v("all_ess_p10")), all_ess_min = med_na(v("all_ess_min")),
                 all_share_ess_lt_400 = med_na(v("all_ess_share_lt_400")), cov_rhat_max = med_na(v("cov_rhat_max")),
                 cov_share_rhat_gt_1.01 = med_na(v("cov_rhat_share_gt_1.01")), cov_ess_min = med_na(v("cov_ess_min")),
                 cov_share_ess_lt_400 = med_na(v("cov_ess_share_lt_400")),
                 share_reps_subject_criterion = mean(lt(v("cov_rhat_max"), 1.01) & gt(v("cov_ess_min"), 400)),
                 wmeanLam_rhat_max = max_na(rw), wmeanLam_ess_min = min_na(ew), wmeanExpLam_rhat_max = max_na(re),
                 wmeanExpLam_ess_min = min_na(ee), share_reps_weight_criterion = mean(lt(rw, 1.01) & gt(ew, 400) & lt(re, 1.01) & gt(ee, 400)))
    }))))))
    wr(sj[order(co(sj$cell), sj$model, sj$t), ], "convergence_subject")
  }
  ## the same per-subject R-hat and ESS pooled over the subjects and fits (Web Table W7), per cell, model, t
  ## and set: percentiles and the shares with R-hat > 1.01, ESS < 400, either, or missing (read again from the
  ## result files)
  tf <- files[endsWith(files, "_tvsurvbart.rds")]
  pool <- do.call(rbind, lapply(split(tf, sub("^sim1_(.*)_seed[0-9]+_tvsurvbart[.]rds$", "\\1", basename(tf))), function(fs) {
    S <- Filter(function(s) !is.null(s[["A"]]), lapply(fs, function(f) readRDS(f)[["tvsb"]][["conv_subj"]]))   # fits that did not fail
    do.call(rbind, lapply(c("A", "C"), function(m) do.call(rbind, lapply(c(2, 4), function(t) {
      E <- lapply(S, function(s) s[[m]][[as.character(t)]])
      rh <- unlist(lapply(E, `[[`, "rhat")); es <- unlist(lapply(E, `[[`, "ess")); cv <- unlist(lapply(E, `[[`, "cover"))
      do.call(rbind, lapply(c("all", "cov"), function(set) {
        k <- if (set == "all") rep(TRUE, length(rh)) else cv %in% TRUE; q <- function(x, p) q_(x[k], p)
        data.frame(cell = sub("^sim1_(.*)_seed.*$", "\\1", basename(fs[1])), model = m, t = t, set = set, fits = length(S),
                   values = sum(k), rhat_p10 = q(rh, 0.1), rhat_p50 = q(rh, 0.5), rhat_p90 = q(rh, 0.9), ess_p10 = q(es, 0.1),
                   ess_p50 = q(es, 0.5), ess_p90 = q(es, 0.9), share_rhat_gt_1.01 = mean(rh[k] > 1.01, na.rm = TRUE),
                   share_ess_lt_400 = mean(es[k] < 400, na.rm = TRUE), share_either = mean((rh[k] > 1.01 | es[k] < 400) %in% TRUE),
                   share_na = mean(is.na(rh[k]) | is.na(es[k])))
      }))
    }))))
  }))
  if (!is.null(pool)) wr(pool[order(co(pool$cell), pool$model, pool$t, pool$set), ], "convergence_subject_pooled")
  ## influence of the poorly mixing subjects (Web Table W7): a subject is flagged at d = 2 or 4 when its
  ## Lambda_i(d) has R-hat > 1.01 or ESS < 400 in model A or C; per cell, strategy and t = 2, 4, 5- (and the
  ## weighted events before 5), means over the replicates with a non-empty positive-weight risk set of the
  ## flagged share of the subjects and of the weight mass (also by model), of the 10 largest normalized
  ## weights and their mass, and of the largest weight
  FL <- stack(function(r) r[["tvsb"]][["flags"]])
  if (!is.null(FL)) {
    fl <- do.call(rbind, lapply(split(FL, FL[c("cell", "strategy", "t")], drop = TRUE), function(d0) { d <- d0[d0$n_pos > 0, ]
      data.frame(cell = d0$cell[1], strategy = d0$strategy[1], t = d0$t[1], n_rep = nrow(d0), n_rep_no_support = sum(d0$n_pos == 0),
                 mean_n_pos = mean(d$n_pos), mean_share_subjects = mean(d$share_subjects), mean_share_mass = mean(d$share_mass),
                 median_share_mass = median(d$share_mass), p90_share_mass = q_(d$share_mass, 0.9), max_share_mass = if (nrow(d)) max(d$share_mass) else NA_real_,
                 mean_mass_minus_subjects = mean(d$share_mass - d$share_subjects), share_ds_mass_gt_subjects = mean(d$share_mass > d$share_subjects),
                 mean_share_mass_A = mean(d$share_mass_A), mean_share_mass_C = mean(d$share_mass_C),
                 mean_top10_share_flagged = mean(d$top10_share_flagged), mean_top10_mass_share_flagged = mean(d$top10_mass_share_flagged),
                 share_ds_max_flagged = mean(d$max_flagged), mean_max_norm_weight = mean(d$max_norm_weight))
    }))
    wr(fl[order(co(fl$cell), match(fl$strategy, names(STRATEGIES)), match(fl$t, c("2", "4", "5-", "events<5"))), ], "convergence_flags")
  }
  ## Figure 1: cell nonlin_const15, seed 1, with the Oracle-, PH- and TVSurvBART-IPW intensities of its result
  ## files (the data set is regenerated): the points of panels (a)-(d) and the statistics of the panels
  ff <- file_of("nonlin_const15", 1, c("oracle", "ph", "tvsurvbart"))
  fi <- if (all(file.exists(ff))) setNames(lapply(ff, function(f) readRDS(f)[c("rates_A", "rates_C")]), c("Oracle", "PH-IPW", "TVSurvBART-IPW"))
  if (!is.null(fi) && all(is.finite(unlist(fi)))) {                     # (not after a failed fit)
    cl <- CELLS[["nonlin_const15"]]
    fd <- figure1_data(gen_data(cl$id, 1, cl$n, cl$assign, cl$effect), fi)
    wr(fd$points, "figure1"); wr(fd$stats, "figure1_stats")
  }
  ## paired excess over Oracle-IPW (text): per cell, target and estimator, the mean over the replicates of the
  ## estimate minus the Oracle-IPW estimate of the same data set, its SE and z
  O <- EST[EST$estimator == "Oracle-IPW", c("cell", "seed", "target", "value")]
  X <- merge(EST[EST$estimator %in% METHODS[c("unweighted", "ph", "correct", "tvsurvbart")], c("cell", "seed", "estimator", "target", "value")],
             O, by = c("cell", "seed", "target"), suffixes = c("", "_oracle"))
  if (nrow(X)) {
    ex <- by_group(X, c("cell", "estimator", "target"), function(x) { y <- x$value - x$value_oracle; y <- y[!is.na(y)]
      c(excess_over_oracle = mean(y), se = sd(y) / sqrt(length(y)), z = mean(y) / (sd(y) / sqrt(length(y))), R = length(y)) })
    ex <- split_tn(ex); wr(ex[order(co(ex$cell), ex$tau, match(ex$target, TGT), match(ex$estimator, EO)), ], "excess")
  }
  ## share of the PH-IPW excess over Oracle-IPW removed by TVSurvBART-IPW (text), per group of cells (those
  ## with estimates) and target: 1 - excess(TVSurvBART-IPW) / excess(PH-IPW), the excesses averaged over the
  ## cells, reported when the PH excess has |z| > 3, with a 95% percentile interval from 4,000 paired
  ## resamples of the replicates within each cell (set.seed(20261020)); the paper's computation also resampled
  ## a second set of estimates (an earlier run with shorter chains) after each group and target: those draws
  ## are drawn and discarded here, so that the intervals are the paper's
  GROUPS <- list("nonlinear n=1000 (1-4)" = c("nonlin_const15", "nonlin_const40", "nonlin_tv15", "nonlin_tv40"),
                 "nonlinear constant n=1000 (1-2)" = c("nonlin_const15", "nonlin_const40"),
                 "nonlinear timevarying (3-4)" = c("nonlin_tv15", "nonlin_tv40"), "n=2000 (9)" = "nonlin_const15_n2000")
  ES <- split(EST[c("seed", "value")], paste(EST$cell, EST$estimator, EST$target))
  pair <- function(cl, tn) {                                            # (TVSurvBART - Oracle, PH - Oracle) by seed
    v <- lapply(c("Oracle-IPW", "TVSurvBART-IPW", "PH-IPW"), function(e) ES[[paste(cl, e, tn)]])
    if (any(vapply(v, is.null, TRUE))) return(NULL)
    s <- sort(Reduce(intersect, lapply(v, `[[`, "seed"))); x <- lapply(v, function(d) d$value[match(s, d$seed)])
    a <- x[[2]] - x[[1]]; b <- x[[3]] - x[[1]]; ok <- !is.na(a) & !is.na(b)
    if (!any(ok)) return(NULL)                                          # no replicate with all three estimates
    list(a = a[ok], b = b[ok])
  }
  NB <- 4000; set.seed(20261020)
  fr <- do.call(rbind, lapply(names(GROUPS), function(g) do.call(rbind, lapply(TN, function(tn) {
    P <- lapply(setNames(nm = GROUPS[[g]]), pair, tn = tn); P <- P[!vapply(P, is.null, TRUE)]; if (!length(P)) return(NULL)
    num <- 0; den <- 0; bn <- 0; bd <- 0
    for (p in P) { Rr <- length(p$a); I <- matrix(sample.int(Rr, Rr * NB, TRUE), Rr)
      num <- num + mean(p$a); den <- den + mean(p$b); bn <- bn + colMeans(matrix(p$a[I], Rr)); bd <- bd + colMeans(matrix(p$b[I], Rr)) }
    for (p in P) sample.int(length(p$a), length(p$a) * NB, TRUE)       # drawn and discarded (see above)
    k <- length(P); f <- 1 - bn / bd; z <- (den / k) / sd(bd / k); ci <- unname(quantile(f, c(0.025, 0.975), na.rm = TRUE))
    data.frame(group = g, cells = paste(names(P), collapse = ", "),
               target = sub("@.*$", "", tn), tau = as.numeric(sub("^.*@", "", tn)), tvsb_excess = num / k, ph_excess = den / k,
               z_ph_excess = z, frac_removed = if (isTRUE(abs(z) > 3)) 1 - num / den else NA_real_,
               lo = if (isTRUE(abs(z) > 3)) ci[1] else NA_real_, hi = if (isTRUE(abs(z) > 3)) ci[2] else NA_real_)
  }))))
  if (!is.null(fr)) wr(fr, "fraction_removed")
  ## RMSE of TVSurvBART-IPW relative to PH-IPW (text), per cell: geometric mean of the ratio over the 12
  ## targets and over the 6 at tau = 5, and its range at tau = 5
  rm_ <- function(cl, e) pt$rmse[match(paste(cl, e, TN), paste(pt$cell, pt$estimator, paste0(pt$target, "@", pt$tau)))]
  rr <- do.call(rbind, lapply(unique(pt$cell), function(cl) {
    q <- rm_(cl, "TVSurvBART-IPW") / rm_(cl, "PH-IPW"); t5 <- endsWith(TN, "@5"); gm <- function(v) exp(mean(log(v)))
    if (all(is.na(q))) NULL else data.frame(cell = cl, gm_rmse_ratio_tvsb_ph_all = gm(q), gm_tau5 = gm(q[t5]), min_tau5 = min(q[t5]), max_tau5 = max(q[t5]))
  }))
  if (!is.null(rr)) wr(rr[order(co(rr$cell)), ], "rmse_ratio")
  if (nrow(t1)) { cat("\nTable 1 (cell nonlin_tv15, tau = 5; late - never is the note row):\n"); print(t1, row.names = FALSE) }
  if (!is.null(t3) && any(k <- t3$cell == "nonlin_tv15" & t3$weights == "TVSurvBART" & t3$tau == 5 & t3$target != "late-never")) {
    cat("\nTable 3 (cell nonlin_tv15, TVSurvBART-IPW weights, tau = 5): direct estimator and Cox-MSM\n")
    print(t3[k, c("target", "truth", "direct_bias", "direct_sd", "direct_rmse", "coxmsm_bias", "coxmsm_sd", "coxmsm_rmse", "gap", "gap_se",
                  "rmse_ratio_coxmsm_direct", "direct_n_ok", "coxmsm_n_ok")], row.names = FALSE)
  }
  cat("\nReplicates, realized loss to follow-up and unsupported strategies:\n")
  pr <- run[, c("cell", "n_rep", "alpha_C", "realized_loss", paste0("files_", names(METHODS)), paste0("unsupported_", names(METHODS)),
                "tvsb_fits_failed")]
  pr$alpha_C <- sprintf("%.4f", pr$alpha_C); print(pr, row.names = FALSE)
  cat("\nWritten to ", OUT, ": ", paste(sort(written), collapse = ", "), "\n", sep = "")
}
summarize()
