\name{pwbart}
\alias{pwbart}
\title{Posterior predictive cumulative hazard at one time per subject}
\description{
Computes posterior draws of the cumulative hazard and the hazard of each subject in \code{data} at its own target time, from a \code{\link{wbart}} fit.
}
\usage{
pwbart(target_time, data, object, mc.cores = 1L, transposed = FALSE,
       dodraws = TRUE, n.gh = 16L, nice = 19L, verbose = TRUE)
}
\arguments{
\item{target_time}{Numeric vector with one target time per subject, in ascending order of subject id. It is not recycled and its length is not checked.}
\item{data}{Prediction data, read by column position: \code{id, time, covariates...} (no event column), with the covariates in the same order as in training. One row per covariate measurement, sorted by id and time, with distinct times within a subject (not checked). The cumulative hazard is accumulated from each subject's first row, and after the last row its covariates are carried forward.}
\item{object}{A fit returned by \code{\link{wbart}}.}
\item{mc.cores}{No effect: the package is built without OpenMP.}
\item{transposed}{Internal; leave at \code{FALSE}.}
\item{dodraws, nice}{Not used.}
\item{n.gh}{Number of Gauss-Hermite nodes per random-effect dimension used to integrate out \eqn{b} for subjects not seen in training. Deterministic Gauss-Hermite quadrature is used for a single random-effect term or the (intercept, slope) design; other designs use \code{n.gh^2} Monte Carlo draws. \code{n.gh <= 1} uses a single Monte Carlo draw of \eqn{b} per posterior draw. Ignored for a fit without random effects.}
\item{verbose}{Logical. \code{FALSE} discards what the prediction engine prints. Messages and warnings are issued either way.}
}
\details{
Subjects are matched to the training data by id, after conversion to integer, so use integer-valued numeric ids. A subject seen in training uses its posterior \eqn{b_i}, draw by draw. For a new subject (an id not used in training), \eqn{b} is integrated out against \eqn{N(0, \Sigma_b)}, and \code{cumHazard.test} holds \eqn{-\log \bar S(t)}, where \eqn{\bar S} is the survival averaged over \eqn{b}. Monte Carlo paths use R's random numbers, so call \code{set.seed()} to reproduce them.

For a fit with \code{random.effects = FALSE} (see \code{\link{wbart}}) every subject, seen in training or new, is predicted from the baseline and the trees alone: \code{n.gh} is ignored and no random numbers are used.
}
\value{
A list with
\item{cumHazard.test}{Draws \eqn{\times} subjects: cumulative hazard at \code{target_time}. Per-draw survival is \code{exp(-cumHazard.test)}.}
\item{hazard.test}{Draws \eqn{\times} subjects: hazard at \code{target_time}; for a new subject, the hazard of \eqn{\bar S}.}
\item{yhat.test}{Draws \eqn{\times} rows of \code{data}: tree factor \eqn{f(x)} of each row.}
}
\seealso{\code{\link{wbart}}, \code{\link{pwbart_grid}}, \code{\link{predict.wbart}}}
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

## two new subjects, each evaluated at its own target time
new <- data.frame(id = rep(c(998, 999), each = 3), time = rep(c(0, 1, 2), 2),
                  x1 = rep(c(0, 0.3, 0.6), 2), x2 = rep(0:1, each = 3))
pred <- pwbart(c(2, 2.5), new, fit, verbose = FALSE)
colMeans(exp(-pred$cumHazard.test))   # posterior mean survival
}
