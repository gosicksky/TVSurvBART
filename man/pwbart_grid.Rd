\name{pwbart_grid}
\alias{pwbart_grid}
\title{Posterior predictive cumulative hazard on a time grid}
\description{
Like \code{\link{pwbart}}, but evaluates every subject at all times of a shared grid in one call.
}
\usage{
pwbart_grid(time_grid, data, object, n.gh = 16L, want.hazard = FALSE,
            transposed = FALSE, verbose = TRUE)
}
\arguments{
\item{time_grid}{Numeric vector of target times shared by all subjects.}
\item{data}{Prediction data, as in \code{\link{pwbart}}.}
\item{object}{A fit returned by \code{\link{wbart}}.}
\item{n.gh}{Number of Gauss-Hermite nodes per random-effect dimension for subjects not seen in training. New subjects need \code{n.gh > 1} and a single random-effect term or the (intercept, slope) design; otherwise the call stops (use \code{\link{pwbart}}). Ignored for a fit with \code{random.effects = FALSE}, which accepts new subjects and predicts every subject from the baseline and the trees.}
\item{want.hazard}{Logical. Also return the hazard.}
\item{transposed}{Internal; leave at \code{FALSE}.}
\item{verbose}{Logical. \code{FALSE} discards what the prediction engine prints. Messages and warnings are issued either way.}
}
\value{
A list with
\item{cumHazard.test}{Array draws \eqn{\times} subjects \eqn{\times} \code{length(time_grid)}. Slice \code{[, , k]} equals \code{pwbart(rep(time_grid[k], n), data, object, n.gh = n.gh)$cumHazard.test}, where \code{n} is the number of subjects.}
\item{hazard.test}{Same dimensions; only with \code{want.hazard = TRUE}.}
}
\seealso{\code{\link{wbart}}, \code{\link{pwbart}}}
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

## posterior mean survival of a new subject at t = 1, 2, 3
new <- data.frame(id = 999, time = c(0, 1, 2), x1 = c(0, 0.3, 0.6), x2 = 1)
pred <- pwbart_grid(c(1, 2, 3), new, fit, verbose = FALSE)
colMeans(exp(-pred$cumHazard.test[, 1, ]))
}
