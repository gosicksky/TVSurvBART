## =============================================================================
## sim2.R -- Simulation II of the paper
##
## Time-dependent confounding (adapted from Wen et al., 2021): binary covariates
## L1-L3, continuous L4-L6 and a binary predictor A evolve over yearly visits and
## feed back on each other; the event hazard is constant within each year, with
## nonlinear covariate effects and a U-shaped baseline. No frailty in the data.
## 20% and 40% total censoring, 200 replicates of 1200 training and 300 test
## subjects. Methods: TVSurvBART with a random intercept and slope, CoxPH, the
## adapted frailty Cox model and a random survival forest (RSF); the true model is
## the reference. Every method predicts the survival of the test subjects along
## three paths:
##   landmark  the history up to s with the visit at s carried forward beyond s:
##             conditional survival to t = s + 1, s = 1, 2, 3 (the primary criteria);
##   complete  the complete generated covariate path (population summaries, coverage);
##   carried   the observed history carried forward beyond the exit time (LOCF).
## Studies (--study):
##   main      20% and 40% censoring, all methods (default);
##   ablation  20%: TVSurvBART with a random intercept only and without random effects.
## Output: the paper's Figures 1 and 3, Figure S1 and Tables S3, S5, S6, S10, S11,
## S13, S15 and S16, and the Sigma_b posterior summaries of Appendix E.7.
##
## Usage:  Rscript sim2.R [first_seed] [last_seed] [--study main,ablation]
##                        [--cells c1,c2] [--methods m1,m2] [--quick] [--summary]
##   Default seeds 1..200. One result file per (cell, seed, method) is written to
##   results/ (results/quick/ with --quick). Existing files are skipped, so runs can
##   be resumed and several processes with different seed ranges can run in
##   parallel. Cells: cens20, cens40. Methods: true, cox, fcox, rsf, tvsurvbart,
##   tvsurvbart_ri, tvsurvbart_0. --quick shortens the MCMC chains and the RSF (for
##   testing only). --summary only summarizes the existing result files.
## Run time: one TVSurvBART fit (20,000 burn-in + 2,000 x 50 sweeps) took a median of
##   8.8 h on one core of the cluster used for the paper; on a recent desktop CPU the
##   fit and its predictions take about 50 minutes. The other methods take under a
##   minute per cell. --quick: under a minute per seed and cell. Peak memory about
##   2.5 GB.
## Packages: TVSurvBART (>= 0.0.4), survival, coxme, timeROC, LTRCforests, statmod.
## =============================================================================

suppressPackageStartupMessages({
  library(TVSurvBART); library(survival); library(statmod)
})  # coxme, timeROC and LTRCforests are called with :: (attaching LTRCforests masks print)
`%||%` <- function(a, b) if (is.null(a)) b else a

## -----------------------------------------------------------------------------
## 1. Settings
## -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt  <- function(name) { i <- match(paste0("--", name), args); if (is.na(i)) NULL else strsplit(args[i + 1], ",")[[1]] }
vals <- match(c("--study", "--cells", "--methods"), args) + 1
num  <- suppressWarnings(as.integer(args[!startsWith(args, "--") & !seq_along(args) %in% vals]))
usage <- "usage: Rscript sim2.R [first_seed] [last_seed] [--study main,ablation] [--cells c1,c2] [--methods m1,m2] [--quick] [--summary]"
if (anyNA(num) || length(num) > 2) stop(usage, call. = FALSE)
QUICK <- "--quick" %in% args
SEEDS <- if (length(num)) num[1]:num[length(num)] else 1:200
OUT   <- if (QUICK) file.path("results", "quick") else "results"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

N <- 1500; N_TRAIN <- 1200                  # subjects per replicate: 1200 train / 300 test
TAU <- 5                                    # end of follow-up = administrative censoring time
J <- 5                                      # yearly intervals (j - 1, j], visits at 0, ..., 4
GRID <- seq(0, TAU, by = 0.1)               # prediction and evaluation grid
gi <- function(x) match(round(x, 8), round(GRID, 8))   # grid index of a time
AUC_TIMES <- 1:5                            # horizons of the tables (AUC, coverage of S_i(t))
LANDMARKS <- list(c(1, 2), c(2, 3), c(3, 4))   # (s, t): landmark time and horizon t = s + 1
N_POP <- if (QUICK) 2e4 else 1e5            # population sample for the AUC reference
CELLS <- list(cens20 = list(cens = 0.20), cens40 = list(cens = 0.40))
STUDIES <- list(main = list(cells = names(CELLS), methods = c("true", "cox", "fcox", "rsf", "tvsurvbart"), seeds = 1:200),
                ablation = list(cells = "cens20", methods = c("tvsurvbart_ri", "tvsurvbart_0"), seeds = 1:200))
STUDY <- opt("study") %||% "main"
if (!all(STUDY %in% names(STUDIES)) || !all(opt("cells") %in% names(CELLS)) ||
    !all(opt("methods") %in% unlist(lapply(STUDIES, `[[`, "methods")))) stop(usage, call. = FALSE)
COV <- c("L4", "L5", "L6", "L1", "L2", "L3", "A")   # L4-L6 continuous, L1-L3 and A binary, all time-varying
FACTORS <- list(L1 = 0:1, L2 = 0:1, L3 = 0:1, A = 0:1)   # entered as factors in CoxPH, frailty Cox and RSF

## -----------------------------------------------------------------------------
## 2. Data-generating process
## -----------------------------------------------------------------------------
## event probability in interval j: p_ij = expit(phi_j + g(A, L) at visit j-1), with
## g = -2A + L4/3 - L5/3 + L1 + 0.5 (L4 - L6)^2 + 0.5 (L5 - 3)^2; constant hazard -log(1 - p_ij)
## within the interval. U-shaped intercepts phi_j = level + 0.4 (j - 3)^2 - 0.8; the level is
## calibrated (50,000 paths, seed 12345) so that P(T < TAU) = 0.85: phi = (-2.32, -3.52, -3.92, -3.52, -2.32).
U <- 0.4 * ((1:J) - 3)^2
BETA0 <- -3.1229938267594139 + (U - mean(U))
g_lp <- function(A, L1, L4, L5, L6) -2 * A + (L4/3 - L5/3 + L1 + 0.5 * (L4 - L6)^2 + 0.5 * (L5 - 3)^2)
hazards <- function(X) sapply(1:J, function(j)       # n x J interval hazards from the visit matrices
  -log1p(-plogis(BETA0[j] + g_lp(X$A[, j], X$L1[, j], X$L4[, j], X$L5[, j], X$L6[, j]))))

## covariate paths (visits 0..TAU, generated for every subject even after the event; the covariates at
## t = TAU never act) and latent event times, subject by subject (Appendix D.3)
gen_paths <- function(n) {
  Lb <- Lc <- array(NA_real_, c(n, J + 1, 3)); A <- matrix(NA_real_, n, J + 1)
  T <- rep(TAU + 1e-6, n); ev <- integer(n)               # no event by TAU: T = TAU + 1e-6
  for (i in 1:n) {
    xb <- rbinom(3, 1, 0.5); xc <- rnorm(3, 2, 1)         # visit 0: L1-L3 ~ Bern(0.5), L4-L6 ~ N(2, 1)
    a <- rbinom(1, 1, plogis(-1 + mean(xb) - 0.25 * mean(xc)))
    Lb[i, 1, ] <- xb; Lc[i, 1, ] <- xc; A[i, 1] <- a; alive <- TRUE
    for (j in 1:J) {
      if (alive) {                                        # event in (j-1, j]: exponential with the interval hazard
        E <- rexp(1, -log1p(-plogis(BETA0[j] + g_lp(a, xb[1], xc[1], xc[2], xc[3]))))
        if (E <= 1) { T[i] <- j - 1 + max(E, 1e-9); ev[i] <- 1L; alive <- FALSE }
      }
      ## transition to visit j: binaries and A are absorbing at 1
      xbn <- xb; for (k in 1:3) if (xb[k] == 0) xbn[k] <- rbinom(1, 1, plogis(-2 - 2 * a - 0.5 * xc[k]))
      xcn <- numeric(3); for (k in 1:3) xcn[k] <- rnorm(1, 2 + a - xb[k] + 0.5 * xc[k], 1)
      an <- if (a == 1) 1 else rbinom(1, 1, plogis(-1 + mean(xbn) - 0.25 * mean(xcn)))
      Lb[i, j + 1, ] <- xb <- xbn; Lc[i, j + 1, ] <- xc <- xcn; A[i, j + 1] <- a <- an
    }
  }
  list(X = list(L4 = Lc[, , 1], L5 = Lc[, , 2], L6 = Lc[, , 3], L1 = Lb[, , 1], L2 = Lb[, , 2], L3 = Lb[, , 3], A = A),
       T = T, ev = ev)
}

gen_data <- function(seed, cens) {
  set.seed(seed)
  p <- gen_paths(N)
  ## exponential censoring; its rate makes the expected TOTAL censored fraction
  ## (random + administrative at TAU) equal to cens
  stopifnot(cens > mean(p$ev == 0) + 1e-9)
  Tcap <- pmin(p$T, TAU)
  a <- uniroot(function(a) mean(ifelse(p$ev == 1, 1 - exp(log1p(-plogis(a)) * Tcap), 1)) - cens,
               c(-15, 6), tol = 1e-10, extendInt = "yes")$root
  C <- rexp(N, -log1p(-plogis(a)))
  obs <- p$ev == 1 & p$T <= pmin(C, TAU)
  list(V = matrix(0:(J - 1), N, J, byrow = TRUE), X = p$X, T = p$T, ev = p$ev,
       Y = ifelse(obs, p$T, pmin(C, TAU)), delta = as.integer(obs))
}

split_ids <- function(seed) {
  set.seed(seed + 1000); tr <- sort(sample(1:N, N_TRAIN))
  list(train = tr, test = setdiff(1:N, tr))
}

## -----------------------------------------------------------------------------
## 3. Covariate paths and true survival
## -----------------------------------------------------------------------------
## Rows of a path: one per visit of the subjects ids before `upto` (at or before it with strict = FALSE),
## then a final row at `end` that repeats the last of these visits. Each row's covariates act until the
## next row, and after the final row they are carried forward.
##   carried:  upto = end = the exit time Y (the observed data; `event` adds the event indicator)
##   complete: upto = end = TAU (every visit)
##   landmark: upto = s, end = t (the history up to s, frozen at the visit at s)
path_rows <- function(d, ids, upto, end, strict = TRUE, event = NULL) {
  V <- d$V[ids, , drop = FALSE]
  keep <- if (strict) V < upto else V <= upto + 1e-9
  nk <- rowSums(keep); r <- rep(seq_along(ids), nk + 1L); k <- sequence(nk + 1L)
  last <- k == nk[r] + 1L; k[last] <- nk[r[last]]
  rows <- data.frame(ID = ids[r], time = ifelse(last, rep_len(end, length(ids))[r], V[cbind(r, k)]))
  if (!is.null(event)) rows$indicator <- ifelse(last, event[ids][r], 0L)
  for (v in COV) rows[[v]] <- d$X[[v]][ids, , drop = FALSE][cbind(r, k)]
  rows
}

## exact true survival at `times` of the subjects ids (piecewise-constant hazard) along a path whose
## covariates are frozen after the visit with index nv (one per subject; NULL: the complete path)
S_true <- function(d, ids, times, nv = NULL) {
  X <- lapply(d$X, function(M) { M <- M[ids, , drop = FALSE]
    if (is.null(nv)) M else matrix(M[cbind(c(row(M)), pmin(c(col(M)), nv))], nrow(M)) })
  h <- hazards(X); cH <- cbind(0, t(apply(h, 1, cumsum)))
  sapply(times, function(t) {
    j0 <- floor(t); H <- cH[, j0 + 1]
    if (j0 < J && t > j0) H <- H + (t - j0) * h[, j0 + 1]   # skipped at integer t (h may be Inf later)
    exp(-H)
  })
}
## the carried-forward path freezes the covariates at the last visit before the exit time Y, the landmark
## path at the visit at s
nv_carried <- function(d, ids) pmax(1L, rowSums(d$V[ids, , drop = FALSE] < d$Y[ids]))

## population reference (seed 12345, N_POP subjects, complete paths, no censoring): AUC of the marker
## 1 - true survival at every grid time; computed by the summary and cached in OUT
pop_truth <- function() {
  f <- file.path(OUT, "population_sim2.rds")
  if (file.exists(f)) return(readRDS(f))
  cat("Computing the population reference ...\n")
  set.seed(12345); p <- gen_paths(N_POP)
  S <- S_true(list(X = p$X), seq_len(N_POP), GRID)
  out <- list(reference = sapply(seq_along(GRID), function(j) if (GRID[j] == 0) NA else
    timeROC::timeROC(T = p$T, delta = p$ev, marker = 1 - S[, j], cause = 1, times = GRID[j], iid = FALSE)$AUC[[2]]),
    event_rate = mean(p$ev))
  saveRDS(out, f)
  out
}

## -----------------------------------------------------------------------------
## 4. Methods
## -----------------------------------------------------------------------------
## TVSurvBART as in the paper: 100 trees with the leaf prior c = m / s_F^2 + 1/2, d = m / s_F^2,
## s_F = kappa / sqrt(2), kappa = log(1000) / qnorm(0.975); natural cubic spline baseline with knots
## 0:5 (block MALA); random intercept + slope z(t) = (1, t/TAU) with a Huang-Wand prior (nu = 2, A = 5)
## and 3 non-centred moves per sweep; one chain of 20,000 burn-in sweeps and 2,000 draws kept every
## 50th sweep. The trees get the covariates only (no time input). Variants: random intercept only
## (_ri) and no random effects (_0, random.effects = FALSE). Chain seeds are those of the paper's runs
## (k = 1 for _0, 2 for _ri, 3 for the full model).
VARIANTS <- list(tvsurvbart = list(k = 3, re = "ris"), tvsurvbart_ri = list(k = 2, re = "ri"), tvsurvbart_0 = list(k = 1, re = "none"))
bart_args <- function(v) {
  kappa <- log(1000) / qnorm(0.975)
  a <- list(ntree = 100L, c = 100 / (kappa^2 / 2) + 0.5, d = 100 / (kappa^2 / 2),
            nskip = 20000L, ndpost = 2000L, keepevery = 50L,
            baseline.type = "spline", ns.knot = 0:5, nsCoefMean = 0, nsCoefVar = 1,
            ns.block = TRUE, ns.block.M = "secant")
  if (QUICK) a[c("nskip", "ndpost", "keepevery")] <- list(400L, 50L, 1L)   # short test chains (ns.block needs nskip >= 400)
  re <- switch(v$re,
    ris  = list(re.max.power = 1, re.time.scale = TAU, reCoefMean = c(0, 0), reHW.nu = 2, reHW.A = 5,
                reCoefVarInit = diag(c(0.5, 0.5)^2), re.ncp = 3L),   # initial Sigma_b (also the spread of the initial b_i)
    ri   = list(re.max.power = 0, reCoefMean = 0, reHW.nu = 2, reHW.A = 5, reCoefVarInit = matrix(0.5^2), re.ncp = 3L),
    none = list(random.effects = FALSE))
  c(a, re)
}
N_GH <- 16L                                 # Gauss-Hermite nodes per random effect for new subjects
RSF_NTREE <- if (QUICK) 50L else 200L

fit_tvsurvbart <- function(train, seed, method) {
  v <- VARIANTS[[method]]
  set.seed(1000003 * seed + 7919 + 104729 * v$k)            # chain seed of the paper's runs
  invisible(capture.output(fit <- do.call(wbart, c(list(train), bart_args(v)))))
  fit
}
## per-draw survival exp(-H) along the paths in rows (draws x subjects x times, subjects in ID order); the
## random effect of a new subject is integrated out by Gauss-Hermite quadrature within every draw.
## tvsb_grid() returns the posterior mean on GRID and the draws at the times `keep` (blocks of 8 times
## cap the memory).
tvsb_at <- function(fit, rows, times) {
  invisible(capture.output(ch <- pwbart_grid(times, rows[, names(rows) != "indicator"], fit, n.gh = N_GH)$cumHazard.test))
  exp(-ch)
}
tvsb_grid <- function(fit, rows, keep = NULL) {
  m <- NULL; dr <- NULL
  for (idx in split(seq_along(GRID), ceiling(seq_along(GRID) / 8))) {
    S <- tvsb_at(fit, rows, GRID[idx])
    if (is.null(m)) { m <- matrix(NA_real_, dim(S)[2], length(GRID)); dr <- array(NA_real_, c(dim(S)[1:2], length(keep))) }
    m[, idx] <- colMeans(S, dims = 1)
    for (k in seq_along(keep)) if (gi(keep[k]) %in% idx) dr[, , k] <- S[, , match(gi(keep[k]), idx)]
  }
  list(mean = m, draws = dr)
}

## counting-process (start, end] frame for CoxPH, frailty Cox and RSF: covariates measured at the interval start
cp_frame <- function(rows) {
  first <- !duplicated(rows$ID); prev <- which(!first) - 1L
  cx <- rows[!first, ]; cx$start <- rows$time[prev]; cx$end <- cx$time
  if (is.null(cx$indicator)) cx$indicator <- 0L
  for (v in COV) cx[[v]] <- rows[[v]][prev]
  for (v in names(FACTORS)) cx[[v]] <- factor(cx[[v]], levels = FACTORS[[v]])
  cx
}
cox_formula <- function(extra = NULL)       # environment = caller (LTRCforests evaluates data there)
  reformulate(c(COV, extra), "Surv(start, end, indicator)", env = parent.frame())
lin_pred <- function(d, beta) drop(model.matrix(reformulate(COV), d)[, names(beta), drop = FALSE] %*% beta)

## cumulative hazard on GRID from a step baseline H0 and the relative risk of each interval;
## after the last interval its risk is carried forward
cum_haz <- function(cx, risk, H0) {
  last <- !duplicated(cx$ID, fromLast = TRUE); key <- as.character(unique(cx$ID))
  sapply(GRID, function(t) {
    inside <- tapply(ifelse(cx$start < t, risk * pmax(0, H0(pmin(t, cx$end)) - H0(cx$start)), 0), cx$ID, sum)
    tail <- setNames(risk[last] * pmax(0, H0(t) - H0(cx$end[last])), cx$ID[last])
    unname(inside[key] + tail[key])
  })
}

## Each comparator's fit returns a function that maps the rows of prediction paths to the
## n x length(GRID) matrix of predicted survival (subjects in ID order).
## CoxPH with time-varying covariates, Breslow baseline
fit_cox <- function(tr) {
  f <- coxph(cox_formula(), data = tr)
  bh <- basehaz(f, centered = FALSE); H0 <- stepfun(bh$time, c(0, bh$hazard), right = FALSE)
  function(rows) { cx <- cp_frame(rows); exp(-cum_haz(cx, exp(lin_pred(cx, coef(f))), H0)) }
}

## adapted frailty Cox: coxme with a random intercept; Breslow baseline with posterior-mean (Laplace)
## risk sets; new subjects integrate the frailty out (41-node Gauss-Hermite)
fit_fcox <- function(tr) {
  f <- coxme::coxme(cox_formula("(1 | ID)"), data = tr)
  beta <- coxme::fixef(f); m <- coxme::ranef(f)$ID[as.character(tr$ID)]
  s2b <- as.numeric(coxme::VarCorr(f)$ID)[1]; if (!is.finite(s2b) || s2b < 0) s2b <- 0
  tj <- sort(unique(tr$end[tr$indicator == 1]))
  breslow <- function(w) stepfun(tj, c(0, cumsum(vapply(tj, function(t)
    sum(tr$indicator == 1 & tr$end == t) / sum(w[tr$start < t & tr$end >= t]), 0))), right = FALSE)
  lp <- lin_pred(tr, beta)
  H0m <- breslow(exp(lp + m))                                          # mode plug-in
  Lam <- tapply(exp(lp + m) * pmax(0, H0m(tr$end) - H0m(tr$start)), tr$ID, sum)
  s2 <- 1 / (1 / max(s2b, 1e-8) + Lam)                                 # Laplace posterior variance of b_i
  H0 <- breslow(exp(lp + m + 0.5 * s2[as.character(tr$ID)]))          # posterior-mean risk sets
  gh <- if (s2b > 1e-8) gauss.quad.prob(41, "normal", sigma = sqrt(s2b)) else list(nodes = 0, weights = 1)
  function(rows) {
    cx <- cp_frame(rows); H <- cum_haz(cx, exp(lin_pred(cx, beta)), H0)
    Reduce(`+`, lapply(seq_along(gh$nodes), function(g) gh$weights[g] * exp(-H * exp(gh$nodes[g]))))
  }
}

## random survival forest for left-truncated right-censored data (LTRCforests defaults otherwise); a
## subject's curve chains the forest's conditional survival across its records
fit_rsf <- function(tr) {
  fit <- LTRCforests::ltrcrrf(cox_formula(), data = tr, id = ID, ntree = RSF_NTREE,
                              mtry = max(2L, ceiling(sqrt(length(COV)))), trace = FALSE)
  function(rows) {
    cx <- cp_frame(rows); ids <- unique(cx$ID)
    pr <- LTRCforests::predictProb(fit, newdata = cx, newdata.id = ID, time.eval = GRID, time.tau = rep(TAU, length(ids)))
    t(pr$survival.probs)[match(ids, unique(pr$survival.id)), , drop = FALSE]
  }
}

## -----------------------------------------------------------------------------
## 5. Metrics
## -----------------------------------------------------------------------------
## (a) one predicted survival matrix S (test subjects x GRID) along the complete or the carried-forward
##     paths; o: observed (Tstar, delta) and latent (aT, ad) test outcomes; Strue: true S along the complete path
evaluate <- function(S, o, Strue) {
  nG <- length(GRID)
  ## cumulative/dynamic AUC on the latent event times (non-events at TAU + 1e-6)
  auc <- sapply(seq_along(GRID), function(j) {
    mk <- 1 - S[, j]
    if (GRID[j] == 0 || length(unique(mk)) < 2) return(NA_real_)
    tryCatch(timeROC::timeROC(T = o$aT, delta = o$ad, marker = mk, cause = 1, times = GRID[j], iid = FALSE)$AUC[[2]],
             error = function(e) NA_real_)
  })
  ## IPCW Brier score on the observed outcomes; IBS = trapezoid over [0, TAU - 0.1] / (TAU - 0.1)
  G <- survfit(Surv(o$Tstar, 1 - o$delta) ~ 1); Gf <- stepfun(G$time, c(1, G$surv), right = FALSE)
  GT <- pmax(Gf(o$Tstar - 1e-8), 1e-4)
  BS <- sapply(seq_along(GRID), function(k) mean(ifelse(o$Tstar <= GRID[k] & o$delta == 1, S[, k]^2 / GT,
                 ifelse(o$Tstar > GRID[k], (1 - S[, k])^2 / max(Gf(GRID[k]), 1e-4), 0))))
  trap <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
  ib <- GRID < TAU
  ## average curve (S(0) = 1): RMST(TAU/2) by the trapezoid rule; median = first crossing of 0.5
  Sb <- colMeans(S); Sb[1] <- 1
  h <- GRID <= TAU / 2 + 1e-9
  mo <- cummin(Sb); k <- which(mo <= 0.5)[1]
  med <- if (is.na(k)) NA else if (k == 1) 0 else
    GRID[k - 1] + (0.5 - mo[k - 1]) * (GRID[k] - GRID[k - 1]) / (mo[k] - mo[k - 1])
  ## test log score (Appendix A.3), summed over the subjects: an event contributes the log predicted probability
  ## of the grid cell containing Tstar, per unit time; a censored subject the log predicted survival at Tstar
  ## (linear within the cell). The 0.1 cells are fixed in advance and the same for every method: a curve that is
  ## flat over the cell of an observed event gives it probability zero, and the score is -Inf
  i <- seq_along(o$Tstar)
  k1 <- pmin(pmax(findInterval(o$Tstar, GRID, left.open = TRUE) + 1L, 2L), nG); k0 <- k1 - 1L   # cell (GRID[k0], GRID[k1]]
  S0 <- S[cbind(i, k0)]; S1 <- S[cbind(i, k1)]; len <- GRID[k1] - GRID[k0]
  w <- pmin(pmax((GRID[k1] - o$Tstar) / len, 0), 1)
  lpd <- log(ifelse(o$delta == 1, pmax(S0 - S1, 0) / len, w * S0 + (1 - w) * S1))
  c(ibs = trap(GRID[ib], BS[ib]) / max(GRID[ib]), rmse_s = sqrt(mean((S - Strue)^2)),
    rmst_half = trap(GRID[h], Sb[h]), median = med, logscore = sum(lpd), setNames(auc, paste0("auc_", GRID)))
}

## (b) landmark criteria in the at-risk set, time measured from s, at the horizon h = t - s minus 1e-6:
##     cumulative/dynamic AUC and Brier score with censoring weights from the at-risk set's product-limit
##     estimate, the Brier score of the product-limit estimate of survival, the index of prediction
##     accuracy and calibration in the large
lm_metrics <- function(cs, T_l, d, h) {
  te <- h - 1e-6; n_case <- sum(T_l <= te & d == 1); n_ctrl <- sum(T_l > te)
  auc <- if (n_case > 0 && n_ctrl > 0)
    tryCatch(unname(timeROC::timeROC(T = T_l, delta = d, marker = 1 - cs, cause = 1, weighting = "marginal",
                                     times = te, iid = FALSE)$AUC[2]), error = function(e) NA_real_) else NA_real_
  G <- survfit(Surv(T_l, 1 - d) ~ 1); Gf <- stepfun(G$time, c(1, G$surv), right = FALSE)
  GTm <- pmax(Gf(T_l - 1e-8), 1e-4); Gt <- max(Gf(te), 1e-4)
  bs_of <- function(p) mean(ifelse(T_l <= te & d == 1, p^2 / GTm, ifelse(T_l > te, (1 - p)^2 / Gt, 0)))
  K <- survfit(Surv(T_l, d) ~ 1); km <- stepfun(K$time, c(1, K$surv), right = FALSE)(te)
  bs <- bs_of(cs); bs0 <- bs_of(rep(km, length(cs)))
  c(auc = auc, brier = bs, brier_km = bs0, ipa = if (n_case == 0 || n_ctrl == 0 || bs0 < 1e-12) NA else 1 - bs / bs0,
    calib = mean(cs) - km, n_event = sum(T_l <= h & d == 1))
}

## (c) TVSurvBART conditional survival S(t)/S(s) from the draws Ss, St (draws x subjects): point = ratio
##     of the posterior means; 95% interval = quantiles of the draw ratios weighted by S_d(s)
wq <- function(x, w, p) { o <- order(x); x <- x[o]; cw <- cumsum(w[o]) / sum(w); vapply(p, function(pp) x[which(cw >= pp - 1e-12)[1]], 0) }
cond_post <- function(Ss, St) {
  R <- St / Ss
  q <- vapply(seq_len(ncol(R)), function(i) wq(R[, i], Ss[, i], c(0.025, 0.975)), numeric(2))
  list(point = colMeans(St) / colMeans(Ss), lo = q[1, ], hi = q[2, ])
}
qlab <- function(v) 1L + findInterval(v, quantile(v, c(.25, .5, .75), names = FALSE), left.open = TRUE)

## (d) posterior of the random-effect covariance: SDs sigma0, sigma1 and correlation rho (median, 95% interval)
re_summary <- function(fit) {
  cm <- fit$reCoefCovDraws; q <- ncol(cm); if (!q) return(NULL)
  i0 <- seq(1, nrow(cm), by = q); s0 <- sqrt(pmax(cm[i0, 1], 0)); p <- list(sigma0 = s0)
  if (q >= 2) { s1 <- sqrt(pmax(cm[i0 + 1, 2], 0)); p$sigma1 <- s1; p$rho <- cm[i0, 2] / pmax(s0 * s1, 1e-12) }
  data.frame(par = names(p), median = sapply(p, quantile, .5, names = FALSE),
             lo = sapply(p, quantile, .025, names = FALSE), hi = sapply(p, quantile, .975, names = FALSE), row.names = NULL)
}

## -----------------------------------------------------------------------------
## 6. One cell (censoring level) of one replicate: data, paths and truths once, then each requested
##    method, one result file per method
## -----------------------------------------------------------------------------
run_cell <- function(seed, cell, methods, files) {
  d <- gen_data(seed, CELLS[[cell]]$cens)
  sp <- split_ids(seed); te <- sp$test
  train <- path_rows(d, sp$train, d$Y[sp$train], d$Y[sp$train], event = d$delta)
  paths <- list(carried = path_rows(d, te, d$Y[te], d$Y[te]), complete = path_rows(d, te, TAU, TAU))
  o <- list(Tstar = d$Y[te], delta = d$delta[te], aT = d$T[te], ad = d$ev[te])
  S_full <- S_true(d, te, GRID)                                        # true survival along the complete paths
  lms <- lapply(LANDMARKS, function(L) {
    r <- te[d$Y[te] > L[1]]                                            # at risk at s: observed exit time > s
    Sf <- S_true(d, r, L, nv = rep(L[1] + 1, length(r))); i <- match(r, te)
    list(s = L[1], t = L[2], ids = r, rows = path_rows(d, r, L[1], L[2], strict = FALSE), T_l = d$Y[r] - L[1],
         d = d$delta[r], truth = Sf[, 2] / Sf[, 1], truth_complete = S_full[i, gi(L[2])] / S_full[i, gi(L[1])])
  })
  ref <- c(rmst_half = mean(pmin(d$T[te], TAU / 2)), median = median(d$T[te]))   # test-sample latent references
  lm_rows <- function(L, cs, path, iv = NULL) data.frame(s = L$s, t = L$t, path = path, n_risk = length(L$ids),
    t(lm_metrics(cs, L$T_l, L$d, L$t - L$s)), bias = mean(cs - L$truth), rmse = sqrt(mean((cs - L$truth)^2)),
    cover = if (is.null(iv)) NA else mean(iv$lo <= L$truth & L$truth <= iv$hi),
    width = if (is.null(iv)) NA else mean(iv$hi - iv$lo))
  ## RSF first: its random stream then continues from the split, as in the paper's runs
  for (m in methods[order(methods != "rsf")]) tryCatch({
    t0 <- proc.time()[[3]]
    res <- list(seed = seed, cell = cell, cens = CELLS[[cell]]$cens, method = m,
                cens_realized = mean(d$delta == 0), ref = ref, coverage = NULL, re = NULL)
    if (m == "true") {
      S <- list(carried = S_true(d, te, GRID, nv_carried(d, te)), complete = S_full)
      res$landmark <- do.call(rbind, lapply(lms, function(L)
        rbind(lm_rows(L, L$truth, "frozen"), lm_rows(L, L$truth_complete, "complete"))))
    } else if (m %in% names(VARIANTS)) {
      fit <- fit_tvsurvbart(train, seed, m)
      cp <- tvsb_grid(fit, paths$complete, keep = AUC_TIMES)            # complete paths: mean and draws at 1, ..., 5
      S <- list(carried = tvsb_grid(fit, paths$carried)$mean, complete = cp$mean)
      res$landmark <- do.call(rbind, lapply(lms, function(L) {
        Sl <- tvsb_at(fit, L$rows, c(L$s, L$t)); iv <- cond_post(Sl[, , 1], Sl[, , 2])
        lm_rows(L, iv$point, "frozen", iv)
      }))
      ## coverage along the complete paths: S_i(t) at t = 1, ..., 5, and the landmark conditional survival
      ## of every test subject (overall, at risk at s, and by within-replicate quartile of the truth)
      cov_fixed <- lapply(seq_along(AUC_TIMES), function(k) { tru <- S_full[, gi(AUC_TIMES[k])]
        q <- apply(cp$draws[, , k], 2, quantile, probs = c(0.025, 0.975), names = FALSE)
        data.frame(type = "fixed", s = NA, t = AUC_TIMES[k], cover = mean(q[1, ] <= tru & tru <= q[2, ]),
                   width = mean(q[2, ] - q[1, ]), cover_at_risk = NA, n_at_risk = NA, cover_q1 = NA, cover_q2 = NA, cover_q3 = NA, cover_q4 = NA) })
      cov_lm <- lapply(lms, function(L) {
        ks <- match(L$s, AUC_TIMES); kt <- match(L$t, AUC_TIMES); iv <- cond_post(cp$draws[, , ks], cp$draws[, , kt])
        tru <- S_full[, gi(L$t)] / S_full[, gi(L$s)]; ok <- iv$lo <= tru & tru <= iv$hi; ar <- d$Y[te] > L$s
        data.frame(type = "landmark", s = L$s, t = L$t, cover = mean(ok), width = mean(iv$hi - iv$lo),
                   cover_at_risk = mean(ok[ar]), n_at_risk = sum(ar), t(setNames(c(tapply(ok, factor(qlab(tru), 1:4), mean)), paste0("cover_q", 1:4))))
      })
      res$coverage <- do.call(rbind, c(cov_fixed, cov_lm))
      res$re <- re_summary(fit)
      rm(fit, cp)
    } else {
      pred <- switch(m, cox = fit_cox(cp_frame(train)), fcox = fit_fcox(cp_frame(train)), rsf = fit_rsf(cp_frame(train)))
      S <- lapply(paths, pred)
      res$landmark <- do.call(rbind, lapply(lms, function(L) { P <- pred(L$rows); lm_rows(L, P[, gi(L$t)] / P[, gi(L$s)], "frozen") }))
    }
    ev <- lapply(S, evaluate, o = o, Strue = S_full)
    res$fixed <- data.frame(path = names(ev), do.call(rbind, ev), row.names = NULL)
    res$S <- S                                     # predicted survival (test subjects in ID order x GRID), both paths
    res$secs <- proc.time()[[3]] - t0
    tmp <- paste0(files[[m]], ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, files[[m]])
    cat(sprintf("  %s: %.1f min\n", m, res$secs / 60))
  }, error = function(e) cat("  ", m, " FAILED: ", conditionMessage(e), "\n", sep = ""))   # no file: redone at the next run
}

file_of <- function(cell, seed, m) file.path(OUT, sprintf("sim2_%s_seed%03d_%s.rds", cell, seed, m))
if (!"--summary" %in% args) for (seed in SEEDS) for (study in STUDY) {
  st <- STUDIES[[study]]; if (!seed %in% st$seeds) next
  for (cell in intersect(st$cells, opt("cells") %||% st$cells)) {
    ms <- intersect(st$methods, opt("methods") %||% st$methods)
    files <- setNames(lapply(ms, function(m) file_of(cell, seed, m)), ms)
    todo <- ms[!file.exists(unlist(files))]
    if (!length(todo)) next
    cat(sprintf("[%s] seed %d, cell %s: %s\n", format(Sys.time(), "%H:%M"), seed, cell, paste(todo, collapse = ", ")))
    tryCatch(run_cell(seed, cell, todo, files[todo]), error = function(e) cat("  FAILED:", conditionMessage(e), "\n"))   # data generation
  }
}

## -----------------------------------------------------------------------------
## 7. Summary over replicates: means, Monte Carlo SEs, differences paired by seed
## -----------------------------------------------------------------------------
summarize <- function() {
  files <- list.files(OUT, "^sim2_.*_seed[0-9]+_.*\\.rds$", full.names = TRUE)
  if (!length(files)) { cat("No result files in ", OUT, "\n", sep = ""); return(invisible(NULL)) }
  R <- Filter(function(r) is.list(r) && !is.null(r[["fixed"]]), lapply(files, readRDS))   # (skips files of the earlier scripts)
  ## (elements are taken with [[ ]]: `$` would match r$re to r$ref when a fit has no random effects)
  key <- function(r, x) if (is.null(x)) NULL else data.frame(cell = r[["cell"]], seed = r[["seed"]], method = r[["method"]], x)
  FX <- do.call(rbind, lapply(R, function(r) key(r, cbind(r[["fixed"]], rmst_ref = r[["ref"]][["rmst_half"]], median_ref = r[["ref"]][["median"]]))))
  LM <- do.call(rbind, lapply(R, function(r) key(r, r[["landmark"]])))
  CV <- do.call(rbind, lapply(R, function(r) key(r, r[["coverage"]])))
  RE <- do.call(rbind, lapply(R, function(r) key(r, r[["re"]])))
  mo <- c("true", names(VARIANTS), "cox", "fcox", "rsf", "reference")
  ord <- function(D) D[order(match(D$cell, names(CELLS)), match(D$method, mo)), ]
  mse <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(c(mean = NA, se = NA)); c(mean = mean(x), se = sd(x) / sqrt(length(x))) }
  by_group <- function(D, by, f) {
    g <- lapply(D[by], function(v) addNA(factor(v), ifany = TRUE))   # NA (e.g. s of a fixed horizon) is a group
    out <- do.call(rbind, lapply(split(D, g, drop = TRUE), function(x)
      data.frame(x[1, by, drop = FALSE], n_rep = nrow(x), t(f(x)), check.names = FALSE)))
    rownames(out) <- NULL; out
  }
  common <- function(D, cell, ms) Reduce(intersect, lapply(ms, function(m) D$seed[D$cell == cell & D$method == m]))
  wr <- function(x, name) { write.csv(x, file.path(OUT, paste0("summary_sim2_", name, ".csv")), row.names = FALSE); invisible(x) }
  op <- options(width = 220, digits = 3); on.exit(options(op))

  ## landmark predictions (Figure 1, Figure S1, Table S3): every method along the frozen path, and
  ## the true model (frozen and complete paths coincide here); bias, RMSE and interval coverage against
  ## the true conditional survival
  lm_s <- wr(ord(by_group(LM, c("cell", "s", "t", "method", "path"), function(x) c(
    n_risk = mean(x$n_risk), n_event = mean(x$n_event), auc = mse(x$auc), brier = mse(x$brier), ipa = mse(x$ipa),
    calib = mse(x$calib), bias = mean(x$bias), rmse = mean(x$rmse), cover = mse(x$cover), width = mean(x$width)))), "landmark")
  ## paired landmark differences from TVSurvBART (method minus TVSurvBART)
  pd <- do.call(rbind, lapply(split(LM[LM$path == "frozen", ], LM[LM$path == "frozen", c("cell", "s")], drop = TRUE), function(x) {
    ref <- x[x$method == "tvsurvbart", ]
    do.call(rbind, lapply(setdiff(unique(x$method), "tvsurvbart"), function(m) {
      a <- merge(x[x$method == m, ], ref, by = "seed"); if (!nrow(a)) return(NULL)
      data.frame(cell = x$cell[1], s = x$s[1], method = m, n_rep = nrow(a), d_auc = t(mse(a$auc.x - a$auc.y)),
                 d_brier = t(mse(a$brier.x - a$brier.y)), d_ipa = t(mse(a$ipa.x - a$ipa.y)))
    }))
  }))
  if (!is.null(pd)) wr(ord(pd), "landmark_paired")
  ## population summaries and AUC along the complete and the carried-forward paths (Tables S5, S6, S10, S11):
  ## RMST(TAU/2) and median against the test subjects' latent event times, IBS, RMSE_S, AUC(t), and the number
  ## of replicates in which the test log score is -Inf
  fx <- wr(ord(by_group(FX, c("cell", "path", "method"), function(x) {
    e1 <- x$rmst_half - x$rmst_ref; e2 <- x$median - x$median_ref
    c(rmst_bias = mse(e1), rmst_rmse = sqrt(mean(e1^2)), median_bias = mse(e2), median_rmse = sqrt(mean(e2^2, na.rm = TRUE)),
      ibs = mean(x$ibs), rmse_s = mean(x$rmse_s), setNames(colMeans(x[paste0("auc_", AUC_TIMES)], na.rm = TRUE), paste0("auc_t", AUC_TIMES)),
      rmst_ref = mean(x$rmst_ref), median_ref = mean(x$median_ref), n_logscore_inf = sum(x$logscore == -Inf, na.rm = TRUE))
  })), "fixed")
  ## AUC(t) on the whole grid (the curves of Figure 3, Tables S6 and S11), with the population reference
  ac <- paste0("auc_", GRID)
  auc <- by_group(FX, c("cell", "path", "method"), function(x) c(colMeans(x[ac], na.rm = TRUE), se_max = suppressWarnings(max(apply(x[ac], 2, function(v) mse(v)[["se"]]), na.rm = TRUE))))
  auc <- reshape(auc, direction = "long", varying = ac, v.names = "auc", timevar = "t", times = GRID, idvar = c("cell", "path", "method"))
  p <- pop_truth()
  for (cl in unique(FX$cell)) auc <- rbind(auc, data.frame(cell = cl, path = "population", method = "reference", n_rep = NA, se_max = NA, t = GRID, auc = p$reference))
  auc <- wr(ord(auc[order(auc$t), ]), "auc")
  ## coverage of the TVSurvBART 95% intervals along the complete paths (Table S13)
  if (!is.null(CV)) wr(ord(by_group(CV, c("cell", "method", "type", "s", "t"), function(x) c(
    cover = mse(x$cover), width = mean(x$width), cover_at_risk = sum(x$cover_at_risk * x$n_at_risk) / sum(x$n_at_risk),
    colMeans(x[paste0("cover_q", 1:4)])))), "coverage")
  ## paired test log scores along the carried-forward paths (Table S15, log-score rows of Table S16):
  ## first minus second method, over the replicates in which both scores are finite (n_finite of n_rep). RSF is
  ## not compared: in most replicates its step curves give the cell of an observed event probability zero
  ls <- FX[FX$path == "carried", ]
  pairs <- list(c("tvsurvbart", "cox"), c("tvsurvbart", "fcox"), c("fcox", "cox"),
                c("tvsurvbart_ri", "tvsurvbart"), c("tvsurvbart_0", "tvsurvbart"))
  lsd <- do.call(rbind, lapply(unique(ls$cell), function(cl) do.call(rbind, lapply(pairs, function(p) {
    s <- common(ls, cl, p); if (!length(s)) return(NULL)
    v <- lapply(p, function(m) { x <- ls[ls$cell == cl & ls$method == m, ]; x$logscore[match(s, x$seed)] })
    ok <- is.finite(v[[1]]) & is.finite(v[[2]])
    data.frame(cell = cl, pair = paste(p, collapse = " - "), n_rep = length(s), n_finite = sum(ok), t(mse((v[[1]] - v[[2]])[ok])))
  }))))
  if (!is.null(lsd)) wr(lsd, "logscore")
  ## posterior of Sigma_b (Appendix E.7; no frailty in the data): mean posterior median (MC SE),
  ## mean 95% limits and width
  if (!is.null(RE)) re <- wr(ord(by_group(RE, c("cell", "method", "par"), function(x) c(median = mse(x$median),
    lo = mean(x$lo), hi = mean(x$hi), width = mean(x$hi - x$lo)))), "re")
  ## random-effect ablation (Table S16): 20% censoring, on the seeds that the three TVSurvBART fits share
  ms <- c("tvsurvbart", "tvsurvbart_ri", "tvsurvbart_0"); s <- common(FX, "cens20", ms)
  if (length(s)) {
    keep <- function(D) D[D$cell == "cens20" & D$seed %in% s & D$method %in% c(ms, "cox", "fcox", "rsf"), ]
    a <- by_group(keep(FX)[keep(FX)$path == "carried", ], "method", function(x)
      c(ibs = mean(x$ibs), rmse_s = mean(x$rmse_s), auc_tau = mean(x[[paste0("auc_", TAU)]])))
    l <- by_group(keep(LM)[keep(LM)$path == "frozen", ], c("method", "s"), function(x) c(auc = mean(x$auc), brier = mean(x$brier), cover = mean(x$cover)))
    a <- merge(a, reshape(l[names(l) != "n_rep"], direction = "wide", idvar = "method", timevar = "s"), by = "method", all = TRUE)
    cat(sprintf("\nablation, 20%% (%d seeds common to %s; log-score differences in summary_sim2_logscore.csv):\n", length(s), paste(ms, collapse = ", ")))
    print(wr(a[order(match(a$method, mo)), ], "ablation"), row.names = FALSE)
  }
  cat("\nLandmark predictions (frozen paths):\n")
  print(lm_s[, c("cell", "s", "method", "path", "n_rep", "n_risk", "n_event", "auc.mean", "brier.mean", "ipa.mean", "calib.mean", "cover.mean")], row.names = FALSE)
  cat("\nComplete and carried-forward paths (RMST(TAU/2) and median against the latent event times of the test subjects):\n")
  print(fx[, c("cell", "path", "method", "n_rep", "rmst_bias.mean", "rmst_rmse", "median_bias.mean", "median_rmse", "ibs", "rmse_s", paste0("auc_t", AUC_TIMES))], row.names = FALSE)
  if (!is.null(RE)) { cat("\nSigma_b posterior:\n"); print(re, row.names = FALSE) }
  cat("\nWritten to ", OUT, ": ", paste(list.files(OUT, "^summary_sim2_.*\\.csv$"), collapse = ", "), "\n", sep = "")
}
summarize()
