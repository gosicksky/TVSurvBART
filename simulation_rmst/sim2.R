## =============================================================================
## sim2.R -- Simulation study of the paper: interval calibration
##
## Interval calibration of the Bayesian bootstrap for the RMST marginal structural
## models, on the data-generating process of sim1.R (five unit visit
## intervals, six time-varying covariates, a softplus initiation intensity, a
## constant loss-to-follow-up rate) with a constant treatment effect and 15% loss
## to follow-up: nonlinear and linear assignment, 200 replicates of n = 1,000
## subjects, B = 200 draws per data set. Methods: Oracle-IPW (the true
## intensities), PH-IPW, Correct-IPW (the generator's own model; linear assignment
## only) and TVSurvBART-IPW; the true RMSTs are the reference. Draw b reweights the
## subjects of a data set by one Dirichlet vector D_b, shared by all methods, and
## treats the nuisance intensities by one of three schemes:
##   coupled      refitted with subject weights n D_b (TVSurvBART: the mean of four
##                one-chain refits warm-started from the point fit);
##   fixed        held at the point fit;
##   independent  drawn independently of D_b (PH- and Correct-IPW: the normal
##                approximation of the MLE; TVSurvBART: a stored posterior draw).
## Oracle-IPW varies D_b only. Intervals: 2.5% and 97.5% percentiles of the draws.
## Studies (--study):
##   main      both cells: Oracle-, PH- and TVSurvBART-IPW (default);
##   correct   linear assignment: Correct-IPW;
##   endpoint  both cells, seeds 1-10: B = 1,000 (Oracle-IPW 5,000), the endpoint
##             stability of the B = 200 intervals;
##   nscale    linear assignment, all four methods: B = 1,000 (n = 1,000) and
##             n = 2,000 and 4,000 (B = 200).
## Output: the paper's Table 2 and Web Table W5 and the late - never contrast at
## tau = 3 (Web Appendix); checks of the refit Monte Carlo noise and of the endpoint
## stability; the calibration of the linear cell at n = 2,000 and 4,000 and at
## B = 1,000.
##
## Usage:  Rscript sim2.R [first_seed] [last_seed]
##                        [--study main,correct,endpoint,nscale]
##                        [--cells c1,c2] [--methods m1,m2] [--quick] [--summary]
##   Default seeds 1..200 (endpoint: 1..10). One result file per (cell, seed,
##   method) is written to results/ (results/quick/ with --quick). Existing files
##   are skipped, so runs can be resumed and several processes with different seed
##   ranges can run in parallel. Cells: nonlin_const15, lin_const15,
##   nonlin_const15_B1000, lin_const15_B1000, lin_const15_n2000, lin_const15_n4000.
##   Methods: oracle, ph, correct, tvsurvbart. --quick shortens the TVSurvBART
##   chains, B and B_ORACLE (at most 20 draws) and the truth simulation (for
##   testing only). --summary only summarizes the existing result files.
## Run time: per data set (n = 1,000, B = 200) the TVSurvBART point fit (4 chains
##   of 5,000 burn-in + 2,000 x 50 sweeps per model) took a mean of 1.7 h and the
##   four coupled refits (200 + 300 sweeps each) 37 s per draw, about 4 h in all, on
##   one core of the cluster used for the paper (B = 1,000: 13 h; n = 2,000: 9 h;
##   n = 4,000: 17 h, at most 21.5 h); a recent desktop CPU needs about 2.5 h
##   (extrapolated from short chains). The other methods take about a minute per
##   seed and cell at n = 1,000 and B = 200. --quick: about 1.5 minutes per seed and
##   cell at n = 1,000 (10 minutes at n = 4,000). Peak memory about 3 GB per process
##   at n = 1,000, 5 GB at n = 2,000 and about 10 GB at n = 4,000 (extrapolated); the
##   summary of all result files needs about 4 GB.
## Packages: TVSurvBART (>= 0.0.5; TVSurvBART-IPW only), MASS, posterior,
##   matrixStats.
## =============================================================================

## TVSurvBART, MASS, posterior and matrixStats are called with ::, so no package is attached
`%||%` <- function(a, b) if (is.null(a)) b else a

## -----------------------------------------------------------------------------
## 1. Settings
## -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt  <- function(name) { i <- match(paste0("--", name), args); if (is.na(i)) NULL else strsplit(args[i + 1], ",")[[1]] }
vals <- match(c("--study", "--cells", "--methods"), args) + 1
pos  <- args[!startsWith(args, "--") & !seq_along(args) %in% vals]   # positional arguments: the seeds
num  <- suppressWarnings(as.integer(pos))
usage <- "usage: Rscript sim2.R [first_seed] [last_seed] [--study main,correct,endpoint,nscale] [--cells c1,c2] [--methods m1,m2] [--quick] [--summary]"
flags <- args[startsWith(args, "--") & !seq_along(args) %in% vals]
if (anyNA(num) || length(num) > 2 || !all(grepl("^[0-9]+$", pos)) ||
    !all(flags %in% c("--study", "--cells", "--methods", "--quick", "--summary")))
  stop(usage, call. = FALSE)                # an unknown --flag (a typo such as --quik) or a seed that is not a whole number
QUICK <- "--quick" %in% args
SEEDS <- if (length(num)) num[1]:num[length(num)] else 1:200
OUT   <- if (QUICK) file.path("results", "quick") else "results"

## cells: data set r of a cell is drawn after set.seed(BASE_SEED + 1e5 id + r) (section 2), so cells with the
## same id share their data sets and the first B columns of their Dirichlet matrices (drawn right after the
## data, column by column, with max(B, B_ORACLE) columns); loss = target share lost to follow-up before 5
## (alpha_C, section 2); B = draws per data set of every scheme, B_ORACLE = draws of Oracle-IPW; ids 52 and 54:
## the linear cell at n = 2,000 and 4,000
CELLS <- list(
  nonlin_const15       = list(id = 1,  assign = "nonlinear", effect = "constant", loss = 0.15, n = 1000, B = 200,  B_ORACLE = 200),
  lin_const15          = list(id = 5,  assign = "linear",    effect = "constant", loss = 0.15, n = 1000, B = 200,  B_ORACLE = 200),
  nonlin_const15_B1000 = list(id = 1,  assign = "nonlinear", effect = "constant", loss = 0.15, n = 1000, B = 1000, B_ORACLE = 5000),
  lin_const15_B1000    = list(id = 5,  assign = "linear",    effect = "constant", loss = 0.15, n = 1000, B = 1000, B_ORACLE = 5000),
  lin_const15_n2000    = list(id = 52, assign = "linear",    effect = "constant", loss = 0.15, n = 2000, B = 200,  B_ORACLE = 200),
  lin_const15_n4000    = list(id = 54, assign = "linear",    effect = "constant", loss = 0.15, n = 4000, B = 200,  B_ORACLE = 200))
if (QUICK) CELLS <- lapply(CELLS, function(cl) { cl$B <- min(cl$B, 20); cl$B_ORACLE <- min(cl$B_ORACLE, 20); cl })   # test runs
STUDIES <- list(main     = list(cells = c("nonlin_const15", "lin_const15"), methods = c("oracle", "ph", "tvsurvbart"), seeds = 1:200),
                correct  = list(cells = "lin_const15", methods = "correct", seeds = 1:200),
                endpoint = list(cells = c("nonlin_const15_B1000", "lin_const15_B1000"), methods = c("oracle", "ph", "tvsurvbart"),
                                seeds = 1:10),
                nscale   = list(cells = c("lin_const15_B1000", "lin_const15_n2000", "lin_const15_n4000"),
                                methods = c("oracle", "ph", "correct", "tvsurvbart"), seeds = 1:200))
STUDY <- opt("study") %||% "main"
if (!all(STUDY %in% names(STUDIES)) || !all(opt("cells") %in% names(CELLS)) ||
    !all(opt("methods") %in% unlist(lapply(STUDIES, `[[`, "methods")))) stop(usage, call. = FALSE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")   # R's default generators (R >= 3.6.0), whatever a profile sets
ENDPOINT_TOL  <- 0.05                       # endpoint stability: tolerance as a share of the B = 1,000 width
ENDPOINT_NSUB <- 200                        # endpoint stability: random subsets of its Monte Carlo reference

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

## (f) the independent scheme (this script only): the effective number of independent draws among its B picks
##     of the stored TVSurvBART draws, posterior::ess_bulk() of a series over the picks, with the point-fit
##     chains as columns when the picks are balanced over the chains (else one series); NA for a constant or
##     all-NA series
ess_picks <- function(x, ch) {
  if (all(is.na(x)) || isTRUE(diff(range(x, na.rm = TRUE)) == 0)) return(NA_real_)
  tb <- table(ch)
  as.numeric(if (length(tb) > 1 && length(unique(tb)) == 1) posterior::ess_bulk(matrix(x[order(ch)], ncol = length(tb)))
             else posterior::ess_bulk(x))
}

## -----------------------------------------------------------------------------
## 6. One cell of one replicate: data and Dirichlet multipliers once, then each requested
##    method, one result file per method
## -----------------------------------------------------------------------------
## the 12 targets in the order of the paper's runs: early, late and never at tau = 3, 5, then the contrasts at
## 3 and at 5
TARGETS <- names(add_contrasts(setNames(numeric(3 * length(TAUS)), paste0(rep(names(STRATEGIES), each = length(TAUS)), "@", TAUS)),
                               names(STRATEGIES), TAUS))
## The random numbers of every method are those of the paper's runs, whichever other methods run in the same
## process: the data set, then the Dirichlet matrix (max(B, B_ORACLE) columns); every method starts from the
## random stream right after it (PH-IPW's independent draws continue it), Correct-IPW's independent draws reseed
## with seed_indep() once per data set, and tvsb_rates() restores the stream it found. A result holds the 12
## point estimates (point), the B x 12 draws of every scheme (draws; Oracle-IPW: B_ORACLE x 12, scheme
## dirichlet), wstats() of the late and never point weights at t = 2, 3 (support), the nuisance fit (ph_fit:
## coefficients and vcov; correct_fit: gate diagnostics, coefficients, vcov, the variance of the log loss
## rate, refit diagnostics and the independent parameter draws; tvsb: per-chain point estimates and their
## MCSE, the per-refit and leave-one-refit-out coupled draws (B x 12 x K), refit failures and seconds, the
## independent picks with D = 1/n and their ESS, diag, conv and the chain settings), for TVSurvBART-IPW the
## posterior-mean intensities (rates), and secs. A TVSurvBART or Correct-IPW fit that fails gives NA
## estimates, as in the paper's runs, and its file is written; an error writes no file.
run_cell <- function(seed, cell, methods, files) {
  cl <- CELLS[[cell]]; B <- cl$B
  obs <- gen_data(cl$id, seed, cl$n, cl$assign, cl$effect)
  n <- obs$n; times <- event_times(obs); D0 <- rep(1 / n, n)
  orc <- oracle_rates(obs); prep <- prep_ph(obs); base <- ph_rates(prep)       # no random numbers
  D_all <- replicate(max(B, cl$B_ORACLE), dirichlet_draw(n))                   # D_b = column b, for every method
  rng <- get(".Random.seed", envir = globalenv())                               # the stream after the Dirichlet draws
  draw_mat <- function(f, nb = B) {
    m <- matrix(NA_real_, nb, length(TARGETS), dimnames = list(NULL, TARGETS))
    for (b in seq_len(nb)) m[b, ] <- f(b)
    m
  }
  psi_of <- function(rA, rC, D) psi_from_W(wl(obs, rA, rC, times), D, obs, times)
  for (m in methods) tryCatch({
    t0 <- proc.time()[[3]]
    assign(".Random.seed", rng, envir = globalenv())
    res <- list(seed = seed, cell = cell, id = cl$id, n = n, B = B, B_ORACLE = cl$B_ORACLE,
                alpha_C = ALPHA_C[[as.character(cl$id)]], method = m)
    if (m == "oracle") {
      W <- wl(obs, orc$rates_A, orc$rates_C, times)
      res$point <- psi_from_W(W, D0, obs, times)
      res$draws <- list(dirichlet = draw_mat(function(b) psi_from_W(W, D_all[, b], obs, times), cl$B_ORACLE))
      rates <- orc
    } else if (m == "ph") {
      W <- wl(obs, base$rates_A, base$rates_C, times)
      res$point <- psi_from_W(W, D0, obs, times)
      fixed <- draw_mat(function(b) psi_from_W(W, D_all[, b], obs, times))
      coupled <- draw_mat(function(b) { nu <- ph_rates(prep, subj_w = n * D_all[, b]); psi_of(nu$rates_A, nu$rates_C, D_all[, b]) })
      cA <- coef(base$fa$fit); VA <- vcov(base$fa$fit); cC <- coef(base$fc$fit); VC <- vcov(base$fc$fit)
      independent <- draw_mat(function(b) {                                   # model A before C, as in the paper's runs
        rA <- rates_from_coef(MASS::mvrnorm(1, cA, VA), prep); rC <- rates_from_coef(MASS::mvrnorm(1, cC, VC), prep)
        psi_of(rA, rC, D_all[, b])
      })
      res$draws <- list(coupled = coupled, fixed = fixed, independent = independent)
      res$ph_fit <- list(coef_A = cA, vcov_A = VA, coef_C = cC, vcov_C = VC)
      rates <- base
    } else if (m == "correct") {
      cf <- correct_fit_gated(prep)
      W <- if (cf$ok) wl(obs, cf$rates_A, cf$rates_C, times)
      res$point <- if (cf$ok) psi_from_W(W, D0, obs, times) else setNames(rep(NA_real_, length(TARGETS)), TARGETS)
      fixed <- draw_mat(function(b) if (cf$ok) psi_from_W(W, D_all[, b], obs, times) else NA_real_)
      rd <- matrix(NA_real_, B, length(cf$diag), dimnames = list(NULL, names(cf$diag)))
      coupled <- draw_mat(function(b) {
        nu <- correct_fit_gated(prep, subj_w = n * D_all[, b]); rd[b, ] <<- nu$diag
        if (nu$ok) psi_of(nu$rates_A, nu$rates_C, D_all[, b]) else NA_real_
      })
      set.seed(seed_indep(cl$id, seed))                                         # own stream, set once per data set
      ip <- matrix(NA_real_, B, length(cf$fa$coef) + 1, dimnames = list(NULL, c(names(cf$fa$coef), "log_rateC")))
      independent <- draw_mat(function(b) {
        if (!cf$ok) return(NA_real_)
        pd <- draw_correct_params(cf); ip[b, ] <<- c(pd$bA, pd$lc)
        rr <- correct_rates_from(pd$bA, exp(pd$lc), prep)
        psi_of(rr$rates_A, rr$rates_C, D_all[, b])
      })
      res$draws <- list(coupled = coupled, fixed = fixed, independent = independent)
      res$correct_fit <- list(diag = cf$diag, coef = cf$fa$coef, vcov = cf$fa$vcov, rateC_var_log = cf$fc$var_log,
                              refit_diag = rd, indep_params = ip)
      rates <- if (cf$ok) cf else list(rates_A = matrix(NA_real_, n, J), rates_C = matrix(NA_real_, n, J))
    } else if (m == "tvsurvbart") {
      tv <- tvsb_rates(prep, seed = seed_data(cl$id, seed), keep_draws = TRUE)  # = the sim1.R fit (ids 1 and 5)
      ok <- tv$diag[["A_failed"]] == 0 && tv$diag[["C_failed"]] == 0
      W <- wl(obs, tv$rates_A, tv$rates_C, times)
      res$point <- psi_from_W(W, D0, obs, times)
      cp <- tvsb_chain_psi(obs, tv, times)
      fixed <- draw_mat(function(b) psi_from_W(W, D_all[, b], obs, times))
      K <- TVSB$refit_chains
      chn <- array(NA_real_, c(B, length(TARGETS), K), dimnames = list(NULL, TARGETS, NULL)); loo <- chn
      fail <- sec <- rep(NA_real_, B)
      coupled <- draw_mat(function(b) {
        if (!ok) return(NA_real_)
        D <- D_all[, b]; tb <- proc.time()[[3]]
        nus <- tvsb_refits(prep, tv, D, cl$id, seed, b)
        sec[b] <<- proc.time()[[3]] - tb
        okk <- vapply(nus, function(nu) nu$diag[["A_failed"]] == 0 && nu$diag[["C_failed"]] == 0, logical(1))
        fail[b] <<- as.numeric(!all(okk))                                      # a draw fails if any of its refits fails
        for (k in which(okk)) chn[b, , k] <<- psi_of(nus[[k]]$rates_A, nus[[k]]$rates_C, D)
        if (all(okk)) for (k in seq_len(K)) { lo <- tvsb_refit_mean(nus, drop = k); loo[b, , k] <<- psi_of(lo$rates_A, lo$rates_C, D) }
        mu <- tvsb_refit_mean(nus)
        psi_of(mu$rates_A, mu$rates_C, D)
      })
      it <- if (ok && tv$n_keep > 0) round(seq(1, tv$n_keep, length.out = B)) else rep(NA_integer_, B)
      p0 <- matrix(NA_real_, B, length(TARGETS), dimnames = list(NULL, TARGETS))   # the picks with D = 1/n
      independent <- draw_mat(function(b) {
        if (!ok || is.na(it[b])) return(NA_real_)
        nu <- tvsb_draw_rates(tv, it[b]); Wb <- wl(obs, nu$rates_A, nu$rates_C, times)
        p0[b, ] <<- psi_from_W(Wb, D0, obs, times)
        psi_from_W(Wb, D_all[, b], obs, times)
      })
      ## ESS of the picks: the 12 targets with D = 1/n, and the 5% and 50% quantiles over the record intensities
      ess <- setNames(rep(NA_real_, length(TARGETS) + 4), c(TARGETS, "recA_q05", "recA_median", "recC_q05", "recC_median"))
      if (ok && tv$n_keep > 0) {
        ch <- tv$meta$draw_src$chain[it]
        eA <- apply(tv$draws_A[it, , drop = FALSE], 2, ess_picks, ch = ch); eC <- apply(tv$draws_C[it, , drop = FALSE], 2, ess_picks, ch = ch)
        ess[] <- c(apply(p0, 2, ess_picks, ch = ch), quantile(eA, c(0.05, 0.5), na.rm = TRUE), quantile(eC, c(0.05, 0.5), na.rm = TRUE))
      }
      res$draws <- list(coupled = coupled, fixed = fixed, independent = independent)
      res$tvsb <- list(chain_point = cp$chain, mcse = cp$mcse, coupled_chain = chn, coupled_loo = loo, refit_failed = fail,
                       refit_sec = sec, indep_iter = it, indep_D0 = p0, indep_ess = ess, diag = tv$diag, conv = tv$conv,
                       meta = tv$meta[c("engine_version", "seed", "settings", "sub_seeds", "gate")])
      rates <- res$rates <- tv[c("rates_A", "rates_C")]
      rm(tv)
    }
    res$support <- do.call(rbind, lapply(c("late", "never"), function(sn) do.call(rbind, lapply(c(2, 3), function(tt)
      data.frame(strategy = sn, t = tt, t(wstats(compute_W(STRATEGIES[[sn]], obs$U, rates$rates_A, rates$rates_C, tt)[, 1],
                                                obs$X >= tt)))))))
    res$secs <- proc.time()[[3]] - t0
    tmp <- paste0(files[[m]], ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, files[[m]])
    cat(sprintf("  %s: %.1f min\n", m, res$secs / 60))
  }, error = function(e) cat("  ", m, " FAILED: ", conditionMessage(e), "\n", sep = ""))   # no file: redone at the next run
}

file_of <- function(cell, seed, m) file.path(OUT, sprintf("sim2_%s_seed%03d_%s.rds", cell, seed, m))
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
## 7. Summary over replicates: coverage, width, SD ratio and their Monte Carlo SEs,
##    endpoint stability, the n-scale study
## -----------------------------------------------------------------------------
summarize <- function() {
  files <- list.files(OUT, "^sim2_.*_seed[0-9]+_.*\\.rds$", full.names = TRUE)
  R <- Filter(function(r) is.list(r) && !is.null(r[["draws"]]), lapply(files, readRDS))
  if (!length(R)) { cat("No result files in ", OUT, "\n", sep = ""); return(invisible(NULL)) }
  ix <- data.frame(cell = vapply(R, `[[`, "", "cell"), seed = vapply(R, `[[`, 0, "seed"), method = vapply(R, `[[`, "", "method"),
                   stringsAsFactors = FALSE)
  of <- function(cell, m, seeds = NULL) {                     # the results of a cell and method, in seed order
    i <- which(ix$cell == cell & ix$method == m & (if (is.null(seeds)) TRUE else ix$seed %in% seeds))
    R[i[order(ix$seed[i])]]
  }
  TR <- lapply(setNames(nm = unique(vapply(CELLS, `[[`, "", "effect"))), truth_of)   # (before the set.seed() below)
  mo <- c("oracle", "ph", "correct", "tvsurvbart"); so <- c("dirichlet", "coupled", "fixed", "independent")
  TORD <- c("early", "late", "never", "early-never", "late-never", "early-late")
  main <- STUDIES$main$cells
  na_q <- function(x, p) if (all(is.na(x))) NA_real_ else unname(quantile(x, p, na.rm = TRUE))
  srt <- function(D) D[order(match(D$cell, names(CELLS)), D$tau, match(D$target, TORD), match(D$method, mo), match(D$scheme, so)), ]
  written <- character(0)                                               # the CSVs this summary writes
  wr <- function(x, name) { rownames(x) <- NULL; f <- paste0("summary_sim2_", name, ".csv")
    write.csv(x, file.path(OUT, f), row.names = FALSE); written <<- c(written, f); invisible(x) }
  op <- options(width = 220, digits = 3); on.exit(options(op))
  T2 <- ln <- sm <- ns <- NULL

  ## calibration of one cell and method, every scheme and target, from the B draws of each data set (the
  ## formulas of the paper's runs): the percentile interval (R's quantile type 7), its coverage of
  ## the truth (closed interval) and width; bootstrap SD = SD of a data set's draws, root-mean-square over the
  ## data sets (boot_sd_rms); its ratio to the empirical SD of the point estimates (ratio_boot_emp; the
  ## Oracle-IPW ratio beside it); bias; centering (mean of the draws - point estimate) / bootstrap SD (shift_*).
  ## Monte Carlo SEs (mcse_*): bias SD / sqrt(R), empirical SD SD / sqrt(2 (R - 1)), RMS bootstrap SD and ratio
  ## by the delta method (the two SDs taken as independent), coverage sqrt(c (1 - c) / R), width and shift
  ## SD / sqrt(R). nb: the first nb draws only
  calib <- function(cell, m, nb = NULL) {
    rs <- of(cell, m); if (!length(rs)) return(NULL)
    tr <- TR[[CELLS[[cell]]$effect]]
    P <- do.call(rbind, lapply(rs, function(r) r[["point"]][TARGETS]))
    do.call(rbind, lapply(names(rs[[1]][["draws"]]), function(s) do.call(rbind, lapply(TARGETS, function(t) {
      D <- do.call(rbind, lapply(rs, function(r) { x <- r[["draws"]][[s]][, t]; if (is.null(nb)) x else x[seq_len(nb)] }))
      pt <- P[, t]; nd <- rowSums(!is.na(D))
      bsd <- ifelse(nd >= 2, apply(D, 1, sd, na.rm = TRUE), NA_real_)
      bmean <- ifelse(nd >= 1, rowMeans(D, na.rm = TRUE), NA_real_)
      q <- apply(D, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE); lo <- q[1, ]; hi <- q[2, ]
      th <- unname(tr$psi[t]); th_se <- if (is.null(tr$se)) NA_real_ else unname(tr$se[t])
      okp <- !is.na(pt); oki <- !is.na(lo) & !is.na(hi); okb <- okp & !is.na(bsd) & bsd > 0
      Rp <- sum(okp); Ri <- sum(oki); Rb <- sum(okb)
      emp <- if (Rp > 1) sd(pt[okp]) else NA_real_
      mse_emp <- if (Rp > 1) emp / sqrt(2 * (Rp - 1)) else NA_real_
      bs2 <- bsd[okb]^2
      brms <- if (Rb > 0) sqrt(mean(bs2)) else NA_real_
      mse_brms <- if (Rb > 1) sd(bs2) / sqrt(Rb) / (2 * brms) else NA_real_
      ratio <- brms / emp
      cw <- cover_width(lo[oki], hi[oki], th); cov <- if (Ri > 0) mean(cw$cover) else NA_real_
      sh <- ((bmean - pt) / bsd)[okb]
      data.frame(cell = cell, method = m, scheme = s, target = sub("@.*", "", t), tau = as.numeric(sub(".*@", "", t)),
                 n_rep = nrow(P), n_point = Rp, n_interval = Ri, mean_draws = mean(nd), truth = th, truth_mcse = th_se,
                 mean_point = if (Rp) mean(pt[okp]) else NA_real_, bias = if (Rp) mean(pt[okp]) - th else NA_real_,
                 mcse_bias = if (Rp > 1) emp / sqrt(Rp) else NA_real_, emp_sd = emp, mcse_emp_sd = mse_emp,
                 boot_sd_rms = brms, mcse_boot_sd_rms = mse_brms,
                 ratio_boot_emp = ratio, mcse_ratio = ratio * sqrt((mse_brms / brms)^2 + (mse_emp / emp)^2),
                 coverage = cov, mcse_coverage = if (Ri) sqrt(cov * (1 - cov) / Ri) else NA_real_,
                 mean_width = if (Ri) mean(cw$width) else NA_real_, mcse_width = if (Ri > 1) sd(cw$width) / sqrt(Ri) else NA_real_,
                 shift_mean = if (Rb) mean(sh) else NA_real_, mcse_shift_mean = if (Rb > 1) sd(sh) / sqrt(Rb) else NA_real_,
                 abs_shift_median = na_q(abs(sh), 0.5), abs_shift_p90 = na_q(abs(sh), 0.9),
                 abs_shift_max = if (Rb) max(abs(sh)) else NA_real_, stringsAsFactors = FALSE)
    }))))
  }
  finish <- function(D) {                                     # the Oracle-IPW ratio beside every row; row and column order
    if (is.null(D)) return(NULL)
    o <- D[D$method == "oracle", c("cell", "target", "tau", "ratio_boot_emp")]; names(o)[4] <- "oracle_ratio_boot_emp"
    D <- srt(merge(D, o, by = c("cell", "target", "tau"), all.x = TRUE, sort = FALSE))
    lead <- c("cell", "method", "scheme", "target", "tau"); D[, c(lead, setdiff(names(D), lead))]
  }

  ## calibration of every method and scheme in both cells, all 12 targets (Web Table W5; Correct-IPW from study
  ## correct), and Table 2: tau = 5, never and early - never, coverage (cov), mean width and SD ratio per method
  ## and scheme (the Correct-IPW rows marked in column note)
  cal <- finish(do.call(rbind, lapply(main, function(cl) do.call(rbind, lapply(mo, function(m) calib(cl, m))))))
  if (!is.null(cal)) {
    wr(cal, "calibration")
    t2 <- cal[cal$tau == 5 & cal$target %in% c("never", "early-never"), ]
    T2 <- unique(t2[, c("cell", "method", "scheme", "n_rep")])
    for (tg in c("never", "early-never")) {
      x <- t2[t2$target == tg, ]; i <- match(paste(T2$cell, T2$method, T2$scheme), paste(x$cell, x$method, x$scheme))
      T2[paste0(sub("-", "_", tg, fixed = TRUE), c("_cov", "_width", "_ratio"))] <- x[i, c("coverage", "mean_width", "ratio_boot_emp")]
    }
    T2$note <- ifelse(T2$method == "correct", "Correct-IPW: study correct, linear assignment only", "")
    T2 <- wr(T2, "table2")
  }

  ## late - never at tau = 3 (Web Appendix; the exception among the calibration results): the distribution of
  ## the point estimates per cell and method, with the coverage, width and SDs of every scheme; and the support
  ## of the late and never point weights behind it at t = 2, 3 (at risk X >= t, positive weights n_pos, Kish
  ## ESS, log W)
  if (!is.null(cal)) {
    tgt <- "late-never@3"
    ln <- do.call(rbind, lapply(main, function(cl) do.call(rbind, lapply(mo, function(m) {
      rs <- of(cl, m); if (!length(rs)) return(NULL)
      tr <- TR[[CELLS[[cl]]$effect]]; pt <- vapply(rs, function(r) r[["point"]][[tgt]], 0); pt <- pt[!is.na(pt)]
      data.frame(cell = cl, method = m, n = length(pt), truth = unname(tr$psi[tgt]), truth_mcse = unname(tr$se[tgt]), truth_N = tr$N,
                 mean = mean(pt), sd = sd(pt), q00 = na_q(pt, 0), q025 = na_q(pt, 0.025), q10 = na_q(pt, 0.1), q25 = na_q(pt, 0.25),
                 q50 = na_q(pt, 0.5), q75 = na_q(pt, 0.75), q90 = na_q(pt, 0.9), q975 = na_q(pt, 0.975), q100 = na_q(pt, 1),
                 share_below_zero = mean(pt < 0), stringsAsFactors = FALSE)
    }))))
    cv <- cal[cal$target == "late-never" & cal$tau == 3, c("cell", "method", "scheme", "coverage", "mcse_coverage", "mean_width",
                                                            "boot_sd_rms", "emp_sd")]
    ln <- merge(ln, cv, by = c("cell", "method"), all.x = TRUE, sort = FALSE)
    ln <- wr(ln[order(match(ln$cell, names(CELLS)), match(ln$method, mo), match(ln$scheme, so)), ], "late_never")
  }
  SP <- do.call(rbind, lapply(R, function(r) if (r[["cell"]] %in% main && !is.null(r[["support"]]))
    data.frame(cell = r[["cell"]], seed = r[["seed"]], method = r[["method"]], r[["support"]], stringsAsFactors = FALSE)))
  if (!is.null(SP)) {
    key <- c("cell", "method", "strategy", "t")
    sp <- do.call(rbind, lapply(split(SP, SP[, key], drop = TRUE), function(d) data.frame(
      d[1, key], n_rep = nrow(d), n_fit_failed = sum(is.na(d$n_pos)), n_at_risk_mean = mean(d$n_at_risk),
      n_pos_mean = mean(d$n_pos, na.rm = TRUE), n_pos_min = suppressWarnings(min(d$n_pos, na.rm = TRUE)),
      ess_mean = mean(d$ess, na.rm = TRUE), ess_q10 = na_q(d$ess, 0.1), ess_min = suppressWarnings(min(d$ess, na.rm = TRUE)),
      q99logW_median = na_q(d$q99logW, 0.5), maxlogW_median = na_q(d$maxlogW, 0.5),
      maxlogW_max = suppressWarnings(max(d$maxlogW, na.rm = TRUE)), n_nonfinite_total = sum(d$n_nonfinite))))
    wr(sp[order(match(sp$cell, names(CELLS)), sp$t, match(sp$strategy, c("late", "never")), match(sp$method, mo)), ], "late_never_support")
  }

  ## refit Monte Carlo noise of the coupled TVSurvBART draws (a check), from the leave-one-refit-out draws
  ## L[b, k] (the RMSTs of the mean intensities of the other K - 1 refits): per data set and target, the
  ## draw x refit interaction mean square of the B x K matrix L times (K - 1)^2 / K is the jackknife noise
  ## variance of a draw; ratio = sqrt(mean noise / mean (across-draw variance - noise)) over the data sets
  ## (ratio_draw_specific), with the bootstrap SD inflation sqrt(1 + ratio^2); also with the persistent effect
  ## of the start chain (incl_chain_effect), the SD of that start shift relative to the bootstrap SD, and per
  ## data set (Inf when the noise exceeds the variance)
  rf <- do.call(rbind, lapply(names(CELLS), function(cl) {
    rs <- of(cl, "tvsurvbart"); if (!length(rs)) return(NULL)
    K <- dim(rs[[1]][["tvsb"]][["coupled_loo"]])[3]; fac <- (K - 1)^2 / K
    do.call(rbind, lapply(TARGETS, function(t) {
      per <- t(vapply(rs, function(r) {
        C <- matrix(r[["tvsb"]][["coupled_loo"]][, t, ], ncol = K); dc <- r[["draws"]][["coupled"]][, t]
        okb <- rowSums(is.na(C)) == 0 & !is.na(dc)
        if (sum(okb) < 3) return(c(mc_int = NA_real_, mc_all = NA_real_, tot = NA_real_, shift = NA_real_, n = sum(okb)))
        Cb <- C[okb, , drop = FALSE]; nb <- nrow(Cb)
        res <- Cb - rowMeans(Cb) - rep(colMeans(Cb), each = nb) + mean(Cb)
        ms_int <- sum(res^2) / ((nb - 1) * (K - 1))                  # draw x refit interaction mean square
        c(mc_int = fac * ms_int, mc_all = fac * mean(apply(Cb, 1, var)), tot = var(dc[okb]),
          shift = fac * max(var(colMeans(Cb)) - ms_int / nb, 0), n = nb)
      }, c(mc_int = 0, mc_all = 0, tot = 0, shift = 0, n = 0)))
      ok <- !is.na(per[, "mc_int"])
      rr <- function(mc) { den <- mean(per[ok, "tot"] - mc[ok]); if (any(ok) && den > 0) sqrt(mean(mc[ok]) / den) else NA_real_ }
      r_int <- rr(per[, "mc_int"]); r_all <- rr(per[, "mc_all"])
      r_rep <- ifelse(!ok, NA_real_, ifelse(per[, "tot"] > per[, "mc_int"],
                                            sqrt(pmax(per[, "mc_int"] / (per[, "tot"] - per[, "mc_int"]), 0)), Inf))
      data.frame(cell = cl, target = sub("@.*", "", t), tau = as.numeric(sub(".*@", "", t)), refit_chains = K, n_rep = sum(ok),
                 n_rep_noise_ge_total = sum(is.infinite(r_rep)), ratio_draw_specific = r_int, inflation_draw_specific = sqrt(1 + r_int^2),
                 ratio_draw_specific_single_chain = sqrt(K) * r_int, ratio_incl_chain_effect = r_all,
                 inflation_incl_chain_effect = sqrt(1 + r_all^2),
                 start_shift_sd_over_boot_sd = if (any(ok)) sqrt(mean(per[ok, "shift"]) / mean(per[ok, "tot"] - per[ok, "mc_int"])) else NA_real_,
                 ratio_rep_median = na_q(r_rep, 0.5), ratio_rep_p90 = na_q(r_rep, 0.9),
                 ratio_rep_max = if (any(ok)) max(r_rep[ok]) else NA_real_, stringsAsFactors = FALSE)
    }))
  }))
  if (!is.null(rf)) wr(rf[order(match(rf$cell, names(CELLS)), rf$tau, match(rf$target, TORD)), ], "refit")

  ## endpoint stability (a check): seeds 1-10 of each cell with B = 200 (study main) against B = 1,000
  ## (study endpoint; the Oracle-IPW reference uses all its 5,000 draws). A unit (data set, method, scheme,
  ## target) passes if both endpoints of the B = 200 interval lie within ENDPOINT_TOL x width of the B = 1,000
  ## endpoints; the aggregate rule asks the same of the mean of |difference| / width over the data sets and both
  ## endpoints. Monte Carlo reference of the nested series (Oracle-IPW, coupled and fixed: their B = 1,000 draws
  ## contain the B = 200 draws; the independent schemes are not nested): pass rate and mean relative difference
  ## of ENDPOINT_NSUB random subsets of 200 of the B = 1,000 (Oracle-IPW: 5,000) draws, from set.seed(20261027)
  ## in the order of the paper's runs (cell, seed, series, target), which they reproduce when all result files
  ## of both studies are present. Nesting: the first 200 of the B = 1,000 draws against the B = 200 draws.
  EPC <- c(nonlin_const15 = "nonlin_const15_B1000", lin_const15 = "lin_const15_B1000")
  SER <- list(c("oracle", "dirichlet"), c("ph", "coupled"), c("ph", "independent"), c("ph", "fixed"),
              c("tvsurvbart", "coupled"), c("tvsurvbart", "independent"), c("tvsurvbart", "fixed"))
  NEST <- c("oracle|dirichlet", "ph|coupled", "ph|fixed", "tvsurvbart|coupled", "tvsurvbart|fixed")
  em <- unique(vapply(SER, `[`, "", 1)); bd <- list(); nest <- list(); incomplete <- character(0)
  set.seed(20261027)
  for (cm in names(EPC)) for (s in STUDIES$endpoint$seeds) {
    a <- lapply(setNames(nm = em), function(m) of(cm, m, s)); e <- lapply(setNames(nm = em), function(m) of(EPC[[cm]], m, s))
    if (!any(lengths(e) > 0)) next                              # the endpoint study did not run this data set
    if (!all(lengths(a) == 1 & lengths(e) == 1)) { incomplete <- c(incomplete, sprintf("%s seed %d", cm, s)); next }
    th <- TR[[CELLS[[cm]]$effect]]$psi
    for (sr in SER) {
      dm <- a[[sr[1]]][[1]][["draws"]][[sr[2]]]; dr <- e[[sr[1]]][[1]][["draws"]][[sr[2]]]; nm <- nrow(dm)
      nested <- paste(sr, collapse = "|") %in% NEST
      for (t in TARGETS) {
        qm <- quantile(dm[, t], c(0.025, 0.975), na.rm = TRUE); qe <- quantile(dr[, t], c(0.025, 0.975), na.rm = TRUE)
        lm <- qm[[1]]; hm <- qm[[2]]; le <- qe[[1]]; he <- qe[[2]]; w <- he - le; de <- dr[, t]
        ref <- if (nested && is.finite(w) && w > 0 && sum(!is.na(de)) > nm) {
          rd <- replicate(ENDPOINT_NSUB, { q <- quantile(de[sample(length(de), nm)], c(0.025, 0.975), na.rm = TRUE)
                                           c(abs(q[[1]] - le), abs(q[[2]] - he)) / w })
          c(pass = mean(rd[1, ] <= ENDPOINT_TOL & rd[2, ] <= ENDPOINT_TOL), mean_rel = mean(rd))
        } else c(pass = NA_real_, mean_rel = NA_real_)
        bd[[length(bd) + 1]] <- data.frame(cell = cm, seed = s, method = sr[1], scheme = sr[2], target = sub("@.*", "", t),
          tau = as.numeric(sub(".*@", "", t)), in_criterion = sr[2] != "independent", nested = nested, B_main = nm,
          B_rerun = nrow(dr), lo_main = lm, hi_main = hm, lo_rerun = le, hi_rerun = he, width_rerun = w,
          rel_diff_lo = abs(lm - le) / w, rel_diff_hi = abs(hm - he) / w,
          pass = abs(lm - le) <= ENDPOINT_TOL * w & abs(hm - he) <= ENDPOINT_TOL * w,
          ref_pass_prob = ref[["pass"]], ref_mean_rel_diff = ref[["mean_rel"]], cover_main = lm <= th[[t]] & th[[t]] <= hm,
          cover_rerun = le <= th[[t]] & th[[t]] <= he, stringsAsFactors = FALSE)
      }
      if (nested) {
        d1 <- dr[seq_len(nm), colnames(dm), drop = FALSE]; d <- abs(dm - d1)
        nest[[length(nest) + 1]] <- data.frame(cell = cm, seed = s, method = sr[1], scheme = sr[2], B_main = nm, B_rerun = nrow(dr),
          identical_first_B = identical(unname(dm), unname(d1)), max_abs_diff = if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE),
          stringsAsFactors = FALSE)
      }
    }
  }
  if (length(bd)) {
    bd <- do.call(rbind, bd); bd$cover_agree <- bd$cover_main == bd$cover_rerun
    key <- c("cell", "method", "scheme", "target", "tau", "in_criterion", "nested")
    sm <- do.call(rbind, lapply(split(bd, bd[, key], drop = TRUE), function(d) data.frame(
      d[1, key], n = nrow(d), n_pass = sum(d$pass, na.rm = TRUE), share_pass = mean(d$pass, na.rm = TRUE),
      share_pass_mc_reference = mean(d$ref_pass_prob, na.rm = TRUE),
      mean_rel_diff = mean(c(d$rel_diff_lo, d$rel_diff_hi), na.rm = TRUE),
      rms_rel_diff = sqrt(mean(c(d$rel_diff_lo, d$rel_diff_hi)^2, na.rm = TRUE)),
      mean_rel_diff_mc_reference = mean(d$ref_mean_rel_diff, na.rm = TRUE),
      aggregate_pass = mean(c(d$rel_diff_lo, d$rel_diff_hi), na.rm = TRUE) <= ENDPOINT_TOL,
      max_rel_diff = suppressWarnings(max(pmax(d$rel_diff_lo, d$rel_diff_hi), na.rm = TRUE)),
      n_cover_agree = sum(d$cover_agree, na.rm = TRUE), cover_main = sum(d$cover_main, na.rm = TRUE),
      cover_rerun = sum(d$cover_rerun, na.rm = TRUE), stringsAsFactors = FALSE)))
    sm <- wr(srt(sm), "endpoint")
    wr(bd[order(match(bd$cell, names(CELLS)), bd$seed, bd$tau, match(bd$target, TORD), match(bd$method, mo), match(bd$scheme, so)), ],
       "endpoint_by_dataset")
    if (length(nest)) wr(do.call(rbind, nest), "endpoint_nesting")
  }

  ## the n-scale study of the linear cell (lin_const15, lin_const15_B1000, lin_const15_n2000 and _n4000;
  ## written once the n-scale study has results: an _n2000 or _n4000 file, or a lin_const15_B1000 file that
  ## the endpoint study does not write): the calibration statistics above for late - never, late and never at
  ## tau = 3 and the Table 2 targets; at B = 1,000 the Oracle-IPW interval and SD use its first 1,000 draws,
  ## as the n-scale study did. Further analyses of the n-scale study are not part of this script.
  NSC <- c("lin_const15", "lin_const15_B1000", "lin_const15_n2000", "lin_const15_n4000")
  ns_ran <- ix$cell %in% NSC[3:4] | (ix$cell == NSC[2] & (ix$method == "correct" | !ix$seed %in% STUDIES$endpoint$seeds))
  if (any(ns_ran)) ns <- finish(do.call(rbind, lapply(NSC, function(cl) do.call(rbind, lapply(mo, function(m)
    calib(cl, m, if (m == "oracle") CELLS[[cl]]$B))))))
  if (!is.null(ns)) {
    ns <- ns[paste0(ns$target, "@", ns$tau) %in% c("late-never@3", "late@3", "never@3", "never@5", "early-never@5"), ]
    ns <- wr(data.frame(ns[1], n = vapply(ns$cell, function(cl) CELLS[[cl]]$n, 0), B = vapply(ns$cell, function(cl) CELLS[[cl]]$B, 0),
                        ns[-1], stringsAsFactors = FALSE), "nscale")
  }

  if (!is.null(T2)) { cat("\nTable 2 (tau = 5):\n"); print(T2, row.names = FALSE) }
  if (!is.null(ln)) {
    cat("\nlate - never at tau = 3:\n")
    print(ln[, c("cell", "method", "scheme", "n", "truth", "mean", "sd", "share_below_zero", "coverage", "mean_width")], row.names = FALSE)
  }
  if (!is.null(sm)) {
    cr <- bd[bd$in_criterion, ]; sc <- sm[sm$in_criterion, ]
    cat(sprintf(paste0("\nEndpoint stability (B = %s vs %s, tolerance %.3g x width, data sets: %d): per unit %d of %d pass (%.3f;",
                       " Monte Carlo reference %s); aggregate rule %d of %d pass; coverage indicator agrees in %d of %d units\n"),
                paste(sort(unique(bd$B_main)), collapse = "/"), paste(sort(unique(bd$B_rerun)), collapse = "/"),
                ENDPOINT_TOL, nrow(unique(bd[, c("cell", "seed")])), sum(cr$pass, na.rm = TRUE), nrow(cr), mean(cr$pass, na.rm = TRUE),
                if (any(!is.na(cr$ref_pass_prob))) sprintf("%.3f", mean(cr$ref_pass_prob, na.rm = TRUE)) else "not available",
                sum(sc$aggregate_pass, na.rm = TRUE), nrow(sc), sum(cr$cover_agree, na.rm = TRUE), nrow(cr)))
  }
  if (length(incomplete)) cat("Endpoint stability not compared for ", paste(incomplete, collapse = "; "),
                              ": it needs the oracle, ph and tvsurvbart result files of both studies, main and endpoint\n", sep = "")
  if (!is.null(ns)) {
    cat("\nLinear cell at larger n and B, late - never at tau = 3:\n")
    print(ns[ns$target == "late-never" & ns$tau == 3, c("cell", "n", "B", "method", "scheme", "n_rep", "coverage", "mcse_coverage",
                                                        "mean_width", "ratio_boot_emp", "bias")], row.names = FALSE)
  }
  cat("\nWritten to ", OUT, ": ", paste(sort(written), collapse = ", "), "\n", sep = "")
}
summarize()
