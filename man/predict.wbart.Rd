\name{predict.wbart}
\alias{predict.wbart}
\title{Predict from a TVSurvBART fit}
\description{
A wrapper around \code{\link{pwbart}}. The fit returned by \code{\link{wbart}} has no class, so call this function by its full name; \code{predict(fit, ...)} does not dispatch to it.
}
\usage{
predict.wbart(object, target_time, newdata, mc.cores = 1,
              openmp = (mc.cores.openmp() > 0), ...)
}
\arguments{
\item{object}{A fit returned by \code{\link{wbart}}.}
\item{target_time}{One target time per subject, as in \code{\link{pwbart}}.}
\item{newdata}{Prediction data, as \code{data} in \code{\link{pwbart}}.}
\item{mc.cores}{No effect: the package is built without OpenMP.}
\item{openmp}{Not used.}
\item{...}{Passed to \code{\link{pwbart}}, e.g. \code{n.gh} or \code{verbose}.}
}
\value{The value of \code{\link{pwbart}}.}
\seealso{\code{\link{pwbart}}}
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

## posterior mean survival of a new subject at t = 2
new <- data.frame(id = 999, time = c(0, 1, 2), x1 = c(0, 0.3, 0.6), x2 = 1)
pred <- predict.wbart(fit, 2, new, verbose = FALSE)
mean(exp(-pred$cumHazard.test))
}
