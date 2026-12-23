\name{wbart}
\alias{wbart}
\title{Fit TVSurvBART by MCMC}
\description{
Fits the TVSurvBART survival model to longitudinal data. The hazard is the product of a baseline hazard (natural cubic spline on the log scale, or piecewise constant), a BART ensemble of the covariates, and subject-level random effects \eqn{\exp\{b_i^\top z(t)\}} with \eqn{z(t) = ((t/\tau)^{p_1}, \dots, (t/\tau)^{p_q})} and a Huang-Wand prior on \eqn{\Sigma_b}. With \code{random.effects = FALSE} the random effects are left out and the hazard is the baseline hazard times the tree factor.
}
\usage{
wbart(data, test.data = NULL, start.stop = FALSE,
      ns.degree = 1, ns.knot = c(0, 1, 2),
      baseline.type = "spline", pw.shape = 0.1, pw.rate = 0.1,
      re.max.power = 1, re.powers = NULL, re.time.scale = 1,
      c = 1, d = 1,
      nsCoefMean = 0, nsCoefVar = 1,
      reCoefMean = c(0, 0), reCoefVarInit = NULL,
      reHW.nu = 2, reHW.A = NULL, re.ncp = 1L, random.effects = TRUE,
      ns.block = NULL, ns.block.M = NULL,
      sparse = FALSE, theta = 1, omega = 1, a = 0.5, b = 1, augment = FALSE, rho = NULL,
      xinfo = matrix(0, 0, 0), usequants = FALSE, cont = FALSE, rm.const = TRUE,
      sigest = NA, sigdf = 3, sigquant = 0.9, k = 2,
      power = 2, base = 0.95, sigmaf = NA, lambda = 1,
      ntree = 200L, numcut = 100L,
      ndpost = 1000L, nskip = 100L, keepevery = 1L,
      nkeeptrain = ndpost, nkeeptest = ndpost, nkeeptestmean = ndpost,
      nkeeptreedraws = ndpost, printevery = 100L, transposed = FALSE,
      verbose = TRUE, subj.w = NULL, init = NULL, eval.only = FALSE)
}
\arguments{
\item{data}{Data frame or matrix, read by column position (names are ignored). With \code{start.stop = TRUE}: \code{id, start, stop, death, covariates...}, one row per interval \eqn{(start, stop]} with constant covariates. With \code{start.stop = FALSE}: \code{id, time, event, covariates...}, one row per measurement time with \code{event = 0}, then a final row per subject at its exit time with \code{event} 0/1 that repeats the previous row's covariates. Ids must be integer-valued; rows of the long format must be sorted by id and time. At least two non-constant covariate columns (numeric or factor) are needed.}
\item{test.data}{Not used.}
\item{start.stop}{Logical. \code{TRUE} converts counting-process data with \code{\link{convert_start_stop}}; rows are sorted for you, but gaps between a subject's intervals are not kept (exposure runs continuously).}
\item{ns.degree}{Not used: the spline baseline is always a natural cubic spline.}
\item{ns.knot}{On the time scale of the data. For the spline baseline: increasing knots, the first and last being the boundary knots (the spline is linear beyond them); \eqn{K} knots give \eqn{K} coefficients including the intercept. For the piecewise baseline: cutpoints (sorted and de-duplicated); \eqn{K} cutpoints give \eqn{K - 1} bins, the first bin extending down to \eqn{-\infty} and the last up to \eqn{+\infty}. Choose them to span follow-up.}
\item{baseline.type}{\code{"spline"} (natural cubic spline on the log baseline hazard) or \code{"piecewise"} (piecewise-constant baseline hazard).}
\item{pw.shape, pw.rate}{Gamma(shape, rate) prior on each piecewise baseline height; both positive. Piecewise baseline only.}
\item{re.max.power}{If \code{re.powers} is \code{NULL}, the random-effect powers are \code{0:re.max.power}. The default 1 gives a random intercept and slope; use 0 (with \code{reCoefMean = 0}) for a random intercept only.}
\item{re.powers}{Optional vector of distinct non-negative integer powers of \eqn{t/\tau}; overrides \code{re.max.power}.}
\item{re.time.scale}{\eqn{\tau} in \eqn{z(t) = (t/\tau)^p}; a positive number. The paper uses the maximum follow-up time.}
\item{c, d}{Leaf prior: each leaf value \eqn{\theta} is \eqn{W} or \eqn{1/W} with probability 1/2, \eqn{W \sim} Gamma(shape \code{c}, rate \code{d}). The defaults give a very diffuse prior; use \code{c = ntree/sF^2 + 0.5}, \code{d = ntree/sF^2}, which makes the prior SD of the log tree factor about \code{sF} (the paper uses \code{sF = log(1000)/(qnorm(0.975)*sqrt(2))}).}
\item{nsCoefMean, nsCoefVar}{Normal prior (mean, variance) on every spline coefficient, the intercept included. Spline baseline only.}
\item{reCoefMean}{Prior mean of \eqn{b_i}; its length must equal the number of random-effect powers. Keep it at 0: prediction for new subjects assumes a zero mean.}
\item{reCoefVarInit}{Starting value of \eqn{\Sigma_b} (a \eqn{q \times q} matrix); the initial \eqn{b_i} are drawn from a normal distribution with mean \code{reCoefMean} and covariance \code{reCoefVarInit}. \code{NULL} means the identity.}
\item{reHW.nu}{Huang-Wand degrees of freedom \eqn{\nu > 0}; \eqn{\nu = 2} gives uniform marginal correlations.}
\item{reHW.A}{Half-t scales \eqn{A_k} of the random-effect standard deviations, on the log-hazard scale; length 1 or \eqn{q}. \code{NULL} means \code{1e5} (nearly flat); the paper uses 5.}
\item{re.ncp}{Number of joint non-centred Metropolis proposals on \eqn{(\Sigma_b, b)} per sweep (an integer in 0..1000; 0 turns the move off). The paper uses 3.}
\item{random.effects}{\code{TRUE} (the default) or \code{FALSE} (1 or 0 also work). \code{FALSE} fits the hazard \eqn{\lambda_0(t) f(x)} without subject-level random effects: the sampler skips every random-effect update, and \code{re.max.power}, \code{re.powers}, \code{re.time.scale}, \code{reCoefMean}, \code{reCoefVarInit}, \code{reHW.nu}, \code{reHW.A} and \code{re.ncp} are ignored and not checked (one message lists those that were supplied).}
\item{ns.block}{\code{TRUE}: update the spline coefficients by one preconditioned block-MALA step per sweep instead of coordinatewise MALA. \code{NULL} reads the environment variable \code{TVSB_NSBLOCK} (default \code{FALSE}). Ignored for the piecewise baseline. Needs \code{nskip >= 400} (\code{>= 1500} for the full adaptation schedule).}
\item{ns.block.M}{Preconditioner of the block-MALA step: \code{"secant"} (inverse secant curvature, the default) or \code{"draws"} (empirical covariance of the draws). \code{NULL} reads \code{TVSB_NSBLOCK_M}.}
\item{sparse, theta, omega, a, b, rho}{Not used (DART arguments inherited from the BART package).}
\item{augment}{Logical. \code{TRUE} draws the split variable of a birth proposal only among the variables that can still split the node.}
\item{xinfo}{Optional cutpoints that replace the computed ones: a matrix with one row of increasing cutpoints per covariate column (one row per factor level), padded with \code{NA}. Do not pass a list: an element shorter than the computed set is silently merged with it.}
\item{usequants}{Logical. \code{TRUE} uses quantiles of each covariate as cutpoints instead of an equally spaced grid.}
\item{cont}{Logical. \code{TRUE} always uses \code{numcut} equally spaced cutpoints, even for covariates with few distinct values.}
\item{rm.const}{Logical. Drop covariates that are constant in \code{data}. Drop them from prediction data too.}
\item{sigest, sigdf, sigquant, k, sigmaf, lambda}{Not used (Gaussian-BART arguments inherited from the BART package).}
\item{power, base}{Tree prior: a node at depth \eqn{r} splits with probability \code{base * (1 + r)^(-power)}.}
\item{ntree}{Number of trees.}
\item{numcut}{Maximum number of cutpoints per covariate (covariates with fewer distinct values use the midpoints between them).}
\item{ndpost}{Number of stored posterior draws.}
\item{nskip}{Number of burn-in sweeps. Most step sizes adapt only at every 500th burn-in sweep, so use \code{nskip >= 500}.}
\item{keepevery}{Thinning: the chain runs \code{nskip + ndpost * keepevery} sweeps and stores every \code{keepevery}-th post-burn-in state.}
\item{nkeeptrain}{Number of stored rows of \code{yhat.train} (0 or a divisor of \code{ndpost}).}
\item{nkeeptest, nkeeptestmean}{Refer to an internal placeholder; leave at the default.}
\item{nkeeptreedraws}{Number of stored tree draws; must equal \code{ndpost} for prediction.}
\item{printevery}{With \code{verbose = TRUE}, print a progress line every \code{printevery} sweeps.}
\item{transposed}{Internal; leave at \code{FALSE}.}
\item{verbose}{Logical. \code{TRUE} (the default) prints the settings, progress and timing of the sampler; \code{FALSE} prints nothing. Messages and warnings are issued either way.}
\item{subj.w}{Optional per-subject likelihood weights (\code{random.effects = FALSE} and \code{baseline.type = "piecewise"} only): one finite weight \eqn{r_i \ge 0}{r_i >= 0} per subject with a positive sum, either unnamed in \code{sort(unique(id))} order or named by subject id (names of subjects that are not in the data are ignored). \eqn{r_i} multiplies the event indicators and the exposure integrals of all of subject \eqn{i}'s records in the likelihood, i.e. in the leaf statistics of the trees and in the update of the piecewise baseline. The priors, the level shift and the minimum leaf size of a birth proposal (5 rows of the internal long data per child, counted unweighted) are unchanged, and subjects with \eqn{r_i = 0} stay in the data. \code{NULL} (the default) fits without weights.}
\item{init}{Optional warm start (\code{random.effects = FALSE} and \code{baseline.type = "piecewise"} only): a fit of version 0.0.5 or later, or its \code{finalState}. The fit uses the covariate cutpoints of \code{init}, starts from its trees, baseline log heights and level-shift proposal step, and then runs \code{nskip + ndpost * keepevery} sweeps. \code{init} must have the same number of trees, the same number of covariates (after constant columns are dropped) and the same \code{ns.knot}, and \code{xinfo} cannot be given as well. \code{init} is not modified.}
\item{eval.only}{\code{TRUE} (needs \code{init}): run no sweep and draw no random number, and return the likelihood quantities of the sampler at the state of \code{init} (see Value) instead of a fit.}
}
\details{
Each sweep updates the baseline (MALA for the spline coefficients, conjugate Gibbs for the piecewise heights), the trees (birth/death proposals with the leaf values integrated out, then a draw of all leaves), a level shift between the trees and the baseline, and the random effects (MALA for each \eqn{b_i}, Huang-Wand Gibbs for \eqn{\Sigma_b}, the non-centred proposals and a group move). Call \code{set.seed()} before \code{wbart()} to reproduce a chain.

With \code{random.effects = FALSE} each sweep updates only the baseline, the trees and the level shift. Such a fit skips the initial draw of the \eqn{b_i}, so it starts from a different random-number state than a fit with random effects and the same seed. With \code{random.effects = TRUE} the fit and its predictions are those of version 0.0.3.1 bit for bit.

The trees use only the covariate columns. For covariate effects that change over time, add a column equal to each interval's start time divided by \eqn{\tau}.

\code{subj.w}, \code{init} and \code{eval.only} give weighted refits that start from the final state of an earlier fit (such as the Bayesian-bootstrap refits of the weight models of a marginal structural model) and the likelihood quantities at a stored state; they need \code{random.effects = FALSE} and \code{baseline.type = "piecewise"}, and with \code{subj.w} or \code{init} the records must be grouped by subject with the subjects sorted by id (\code{start.stop = TRUE} sorts them). Without \code{subj.w} and \code{init} every component of a version 0.0.4 fit other than \code{engineVersion} is reproduced bit for bit, as is the random-number state afterwards.
}
\value{
A list (without a class). The main components, with \eqn{D} = \code{ndpost}, \eqn{n} = rows of the internal long data (one per interval start plus one final row per subject) and \eqn{N} = subjects:
\item{cumHazard}{\eqn{D \times n}: cumulative hazard at each row's time given that draw's \eqn{b_i} (0 at a subject's first row).}
\item{randomEffects}{\code{TRUE} or \code{FALSE}: whether the fit has random effects.}
\item{engineVersion}{Version of the package that produced the fit. A fit with \code{randomEffects = FALSE} must be predicted with version 0.0.4 or later.}
\item{yhat.train}{\code{nkeeptrain} \eqn{\times n}: tree factor \eqn{f(x)} (hazard-ratio scale) at each row. \code{yhat.train.mean} averages it over all post-burn-in sweeps.}
\item{nsDraws, nsMean}{\eqn{D \times K} (spline) or \eqn{D \times (K-1)} (piecewise) baseline coefficients (spline: coefficients of the centred basis; piecewise: log heights) and the centring constants of the spline basis.}
\item{reCoefDraws}{\eqn{(D N) \times q}: \eqn{b_i}; block \eqn{d} holds the \eqn{N} subjects of draw \eqn{d} in \code{trainId} order. Without random effects \eqn{q = 0}: this matrix, \code{reCoefCovDraws}, \code{reCovAuxDraws} and \code{splineYDraws} have no columns, \code{rePowers} is \code{integer(0)} and \code{reNcpAccept} is \code{NA}.}
\item{reCoefCovDraws}{\eqn{(D q) \times q}: \eqn{\Sigma_b}, one \eqn{q \times q} block per draw.}
\item{reCovAuxDraws}{\eqn{D \times q}: Huang-Wand auxiliary variables.}
\item{reNcpAccept, reNcpProposalCov}{Acceptance rate and proposal covariance of the non-centred move (\code{NA} and \code{NULL} without random effects).}
\item{varcount, varprob}{Number of splits on each covariate per draw, and the split probabilities (always uniform).}
\item{treedraws}{Cutpoints and trees, used by the prediction functions.}
\item{trainId, NsKnot, rePowers, reTimeScale, reHWnu, reHWA, baselineType, baselineTypeInt, pwShape, pwRate}{Training subject ids and the settings used.}
\item{BartMeanDraws, splineYDraws}{Internal diagnostics: the level shift accepted in that sweep (0 if rejected), and the baseline log hazard at each subject's exit time before that sweep's group move (so it does not match \code{nsDraws}).}
\item{yhat.test, yhat.test.mean}{Internal placeholder; ignore.}
\item{finalState}{The state after the last sweep, for warm starts (\code{init}): \code{trees} (the \code{ntree} trees as text, with 17 significant digits so that every leaf value is restored exactly), \code{nsCoef} (baseline coefficients; log heights for the piecewise baseline), \code{cfStep} (proposal step of the level shift), \code{m}, \code{p}, \code{cutpoints}, \code{version} (the format version of the state, \code{"0.0.5"}) and \code{nsKnot}.}
\item{subjId, subjW}{The subject of each subject slot of the sampler, and the subject weights used (all 1 without \code{subj.w}).}
With \code{ns.block = TRUE} the list also has the block-MALA diagnostics \code{nsBlock*}.

With \code{eval.only = TRUE} the value is instead \code{list(loglik, dk, Ek, leaf, allfit, subjId, subjW)}: the (weighted) log-likelihood at the state of \code{init}; the (weighted) events \code{dk} and hazard-weighted exposures \code{Ek} per baseline bin, as the baseline update forms them; a data frame \code{leaf} with columns \code{tree}, \code{leaf}, \code{rhk}, \code{shk} and \code{n_rows}, the sufficient statistics of every leaf of every tree as the leaf update forms them and the unweighted number of rows of the internal long data in the leaf; \code{allfit}, the tree factor at every row of the internal long data; and \code{subjId}, \code{subjW} as above.
}
\seealso{
\code{\link{pwbart}}, \code{\link{pwbart_grid}}, \code{\link{predict.wbart}}, \code{\link{convert_start_stop}}
}
\examples{
set.seed(1)
sim_subject <- function(id) {
  v  <- seq(0, 2.5, by = 0.5)
  x1 <- rnorm(1) + 0.3 * v; x2 <- rbinom(1, 1, 0.5)
  Tev <- rexp(1, 0.3 * exp(0.5 * x1[1] + 0.5 * x2)); Y <- min(Tev, runif(1, 1, 4), 3)
  k <- sum(v < Y)
  data.frame(id = id, start = v[1:k], stop = c(v[1:k], Y)[-1],
             death = c(rep(0, k - 1), as.numeric(Tev <= Y)), x1 = x1[1:k], x2 = x2)
}
dat <- do.call(rbind, lapply(1:30, sim_subject))
## a short chain keeps the example fast; real analyses need nskip >= 500
fit <- wbart(dat, start.stop = TRUE, ntree = 20, c = 20 / 2.49^2 + 0.5, d = 20 / 2.49^2,
             ns.knot = 0:3, re.time.scale = 3, reHW.A = 5, nskip = 50, ndpost = 50,
             verbose = FALSE)
dim(fit$cumHazard)

## survival of a new subject on a time grid
new <- data.frame(id = 999, time = c(0, 1, 2), x1 = c(0, 0.3, 0.6), x2 = 1)
pred <- pwbart_grid(c(1, 2, 3), new, fit, verbose = FALSE)
colMeans(exp(-pred$cumHazard.test[, 1, ]))

## the same model without random effects
fit0 <- wbart(dat, start.stop = TRUE, random.effects = FALSE, ntree = 20,
              c = 20 / 2.49^2 + 0.5, d = 20 / 2.49^2, ns.knot = 0:3, nskip = 50, ndpost = 50,
              verbose = FALSE)
fit0$randomEffects
pred0 <- pwbart_grid(c(1, 2, 3), new, fit0, verbose = FALSE)
colMeans(exp(-pred0$cumHazard.test[, 1, ]))

## subject weights and a warm start (piecewise baseline without random effects)
args <- list(dat, start.stop = TRUE, random.effects = FALSE, baseline.type = "piecewise",
             ns.knot = 0:3, ntree = 20, c = 20 / 2.49^2 + 0.5, d = 20 / 2.49^2)
fitp <- do.call(wbart, c(args, nskip = 100, ndpost = 50, verbose = FALSE))
w <- rexp(length(unique(dat$id)))
refit <- do.call(wbart, c(args, list(subj.w = w, init = fitp), nskip = 20, ndpost = 50,
                          verbose = FALSE))
dim(refit$yhat.train)
ev <- do.call(wbart, c(args, list(subj.w = w, init = refit, eval.only = TRUE)))
ev$loglik
}
