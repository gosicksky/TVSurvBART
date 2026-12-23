# TVSurvBART 0.0.6 (2026-12-22)

TVSurvBART 0.0.4 has been on [CRAN](https://CRAN.R-project.org/package=TVSurvBART) since 2026-12-20. Version 0.0.6 combines that release with the additions of 0.0.5.

## Package

* The changes listed under "CRAN release" for 0.0.4 now also apply to the version in this repository; its versions 0.0.4 and 0.0.5 did not have them. In particular, `wbart()`, `pwbart()` and `pwbart_grid()` have the argument `verbose`, only the five documented functions are exported, and the quadrature cache is also compiled with BH 1.90, the version now on CRAN.
* `verbose = FALSE` also works with `subj.w`, `init` and `eval.only`. In `wbart()` these three arguments now come after `verbose`, which keeps the argument order of the CRAN release.
* Fits, predictions and the random-number state afterwards are the same bit for bit as in the CRAN release and in 0.0.5 (checked for spline and piecewise baselines, with and without random effects, with a time input to the trees, and for weighted, warm-started and `eval.only` calls).

## Simulation code

* `simulation/sim1.R` and `simulation/sim2.R`: the test log score follows Appendix A.3 of the paper. Every method is scored on the same fixed grid cells, and a survival curve that is flat over the cell of an observed event scores -Inf. Before, such a cell was widened for that method until its probability was positive. `summary_sim*_logscore.csv` averages the paired differences (first minus second method, as in the paper's tables) over the replicates in which both scores are finite (`n_finite` of `n_rep`) and no longer compares the random survival forest. `summary_sim*_fixed.csv` counts the replicates with a score of -Inf (`n_logscore_inf`). The other criteria are unchanged.
* Result files written by the earlier scripts hold the old score of CoxPH, the frailty Cox model and the forest. Existing files are skipped, so delete the files of these methods and run them again.
* Tables, figures and appendices are numbered as in the current version of the paper.

# TVSurvBART 0.0.5 (2026-12-01)

## Subject weights, warm starts and evaluation at a stored state

* `wbart()` has three new arguments, `subj.w`, `init` and `eval.only`. They need `random.effects = FALSE` and `baseline.type = "piecewise"`; any other combination stops with an error. With `subj.w` or `init` the records must also be grouped by subject with the subjects sorted by id (`start.stop = TRUE` sorts them).
* `subj.w`: per-subject likelihood weights, one finite $r_i \ge 0$ per subject with a positive sum, either unnamed in `sort(unique(id))` order or named by subject id (names of subjects that are not in the data are ignored). $r_i$ multiplies the event indicators and the exposure integrals of all of subject $i$'s records in the likelihood: in the leaf statistics of the trees (birth/death proposals and leaf draws) and in the conjugate update of the piecewise baseline. The priors, the level shift between the trees and the baseline, and the minimum leaf size of a birth proposal (5 rows of the internal long data per child, counted unweighted) are unchanged. Subjects with $r_i = 0$ stay in the data, so the cutpoints and the subject order do not depend on the weights. The per-row outputs (`yhat.train`, `cumHazard`, the tree draws) are not weighted.
* `init`: a warm start from a fit of version 0.0.5 or later, or from its `$finalState`. The fit uses the covariate cutpoints of `init`, loads its trees, baseline log heights and level-shift proposal step, recomputes the tree factor from the loaded trees, and then runs the usual `nskip + ndpost * keepevery` sweeps. `init` must have the same number of trees, the same number of covariates (after constant columns are dropped) and the same `ns.knot`, and `xinfo` cannot be given as well. `init` is only read, so one fit can seed any number of refits.
* `eval.only = TRUE` (with `init`) runs no sweep and draws no random number. It returns the likelihood quantities of the sampler at the state of `init`, `list(loglik, dk, Ek, leaf, allfit, subjId, subjW)`: the (weighted) log-likelihood, the (weighted) events and hazard-weighted exposures per baseline bin, the sufficient statistics and the row count of every leaf of every tree, and the tree factor at every row of the internal long data. If `.Random.seed` did not exist before the call, none exists after it.
* Every fit also returns `$finalState`, the state after the last sweep (`trees`, written with 17 significant digits so that every leaf value is restored exactly, `nsCoef`, `cfStep`, `m`, `p`, `cutpoints`, `version`, the format version of the state ("0.0.5"), and `nsKnot`), `$subjId` (the subject of each subject slot of the sampler) and `$subjW` (the weights used; all 1 without `subj.w`). The stored tree draws keep their 10 significant digits.
* These additions are those of CoxBARTserver 0.0.5, the engine of the coupled Bayesian-bootstrap refits in a simulation study of marginal structural models for the restricted mean survival time (RMST), and they give the same results: with the same data, arguments and seed, point fits, weighted and warm-started refits, `eval.only` values, predictions and the random-number state afterwards are identical bit for bit (checked with named and unnamed weights, zero weights, `keepevery = 2`, and warm starts from a fit of either package).
* Calls without `subj.w` and `init` give the fits and predictions of 0.0.4 bit for bit, including the random-number state afterwards; apart from `$engineVersion`, a fit only gains `$finalState`, `$subjId` and `$subjW` (checked for the piecewise baseline without random effects with `keepevery` 1 and 3, the piecewise baseline with random effects, the spline baseline without and with random effects, block MALA with a random intercept, and the default baseline and random-effect settings). All-ones weights give the same draws as no weights, and 0.0.4 predicts 0.0.5 fits, weighted and warm-started ones included, with identical output.
* Internal: the compiled `cwbart()` takes three more arguments (59 in all); `Rcpp::compileAttributes()` regenerated `RcppExports`.

## Robustness

* The tree reader rejects malformed tree text: a node count of 0, a first node that is not the root, a node that comes before its parent or has no parent, a repeated node id, or a node with only one child. It no longer allocates the stated node count in advance. A warm start or `eval.only` then stops with `init: cannot read tree j of the last draw (truncated or malformed tree text)`, and `pwbart()` and `pwbart_grid()` stop with `cannot read the tree draws (truncated or malformed tree text)`. With such text in `$treedraws$trees`, `pwbart()` and `pwbart_grid()` of 0.0.4 crashed R with a segmentation fault, and they used truncated text without notice. Tree text written by the package is read as before.

# TVSurvBART 0.0.4 (2026-11-18)

## Fits without random effects

* `wbart(..., random.effects = FALSE)` fits the hazard $\lambda_0(t) f(x)$ without subject-level random effects ($q = 0$). The sampler skips the MALA updates of the $b_i$, the Huang-Wand update of $\Sigma_b$, the non-centred moves and the group move; the trees, the baseline (spline or piecewise) and the level shift between the trees and the baseline are updated as before. This is the model "TVSurvBART without random effects" of the paper's random-effect ablation.
* The random-effect arguments `re.max.power`, `re.powers`, `re.time.scale`, `reCoefMean`, `reCoefVarInit`, `reHW.nu`, `reHW.A` and `re.ncp` are then ignored and not checked; if any of them was supplied, one message lists them. `random.effects` must be `TRUE` or `FALSE` (1 or 0 also work).
* The fit records `$randomEffects` and `$engineVersion`. Without random effects `$rePowers` is `integer(0)`, `reCoefDraws`, `reCoefCovDraws`, `reCovAuxDraws` and `splineYDraws` have no columns and `$reNcpAccept` is `NA`, so code that reads columns of these matrices must check `$randomEffects` first.
* `pwbart()`, `pwbart_grid()` and `predict.wbart()` predict every subject of such a fit, seen in training or new, from the baseline and the trees alone: `n.gh` is ignored, no random numbers are used, and `pwbart_grid()` accepts new subjects. A fit without random effects needs version 0.0.4 or later for prediction.
* A fit without random effects skips the initial draw of the $b_i$, so it starts from a different random-number state than a fit with random effects and the same seed.
* With `random.effects = TRUE` (the default) fits and predictions are unchanged: they equal those of 0.0.3.1 bit for bit, including the random-number state afterwards (checked for spline and piecewise baselines, one to three random-effect terms, block MALA, `keepevery = 2`, `re.ncp = 0`, and the seen, new-subject Gauss-Hermite and Monte Carlo prediction paths).
* The sampler and the predictors are those of the engine that fitted the paper's random-effect ablation (CoxBARTserver 0.0.4, there with timing hooks that do not change the draws): with the same data and seed both give the same fits and predictions (checked on 16 configurations with and without random effects).

## Robustness

* `pwbart_inputs()` checks that `rePowers` matches the columns of `reCoefDraws` and `reCoefCovDraws` before the compiled code reads them, and derives a missing `rePowers` as `seq_len(ncol(reCoefDraws)) - 1`.
* The compiled code takes pointers into possibly empty random-effect vectors with `begin()`, so the empty design is well defined.

## CRAN release

* `wbart()`, `pwbart()` and `pwbart_grid()` gain `verbose` (default `TRUE`): `verbose = FALSE` discards everything the compiled code prints, and `predict.wbart()` passes it on to `pwbart()`. The notes of `wbart()` on adjusted `nkeep*` arguments are now messages.
* Only `wbart()`, `pwbart()`, `pwbart_grid()`, `predict.wbart()` and `convert_start_stop()` are exported; the internal helpers (`cwbart()`, `cpwbart()`, `cpwbart_grid()`, `pwbart_inputs()`, `bartModelMatrix()`, `mc.cores.openmp()`) no longer are.
* Floating-point contraction is switched off by `#pragma clang fp contract(off)` at the top of each source file instead of `-ffp-contract=off` in `src/Makevars`, a flag CRAN does not accept. With clang the fits, the predictions and the random-number state afterwards are unchanged bit for bit (checked with Apple clang on arm64). GCC does not fuse multiply-adds on x86-64 without `-mfma`; a build that does fuse is detected at run time, and `pwbart_grid()` then makes one engine call per grid time.
* Compiler warnings reported by the CRAN checks are fixed without changing any computation: constructor initialisers follow the declaration order, one comparison uses `&&` with parentheses, two one-line loops have braces, and printouts of `size_t` values use `%zu` or `int` arguments. Fits, predictions and the random-number state afterwards are unchanged bit for bit (checked with and without the quadrature cache). `pwbart()`, `pwbart_grid()` and `predict.wbart()` have runnable examples; all examples use 30 subjects and a short chain, so they run in a few seconds.
* The quadrature cache (exact, see 0.0.2) is also compiled with Boost 1.90 (BH 1.90.0-1, the BH on CRAN since December 2025), whose `gauss_kronrod.hpp` and `gauss.hpp` are byte-identical to those of Boost 1.87. Builds against BH 1.90 previously used the uncached quadrature: the results were the same, but spline fits with random effects ran about 6 to 8 times slower. Fits and predictions with BH 1.90 equal those with BH 1.87 bit for bit, with and without the cache.
* The simulation code of the paper (`simulation/sim1.R`, `simulation/sim2.R`) is not part of the package; it is in the GitHub repository.

## Simulation code

* `simulation/sim1.R` and `simulation/sim2.R` follow the simulation studies of the paper as submitted: the non-PH design with irregular visits (Simulation I), the landmark predictions (the primary criteria), the predictions along complete and carried-forward paths with RMST and median survival scored against the test subjects' latent event times, the coverage of TVSurvBART's intervals, the posterior of $\Sigma_b$, the random-effect ablation (random intercept only, no random effects) and, in Simulation I, the prior sensitivity analysis. One result file is written per cell, seed and method, and the options `--study`, `--cells` and `--methods` replace `--no-rsf` / `--rsf-only`.

# TVSurvBART 0.0.3.1 (2026-10-14)

## Package renamed from CoxBARTserver to TVSurvBART

* The package is now called `TVSurvBART`: load it with `library(TVSurvBART)`. The sampler and the prediction code are those of the CoxBARTserver 0.0.3.1 engine: with the same call and seed, fits and predictions are identical bit for bit.
* The compiled routines are registered as `_TVSurvBART_cwbart`, `_TVSurvBART_cpwbart` and `_TVSurvBART_cpwbart_grid` (`Rcpp::compileAttributes()` regenerated `RcppExports`).
* `dplyr`, `mvtnorm` and `nnet` are declared in `Imports`, and the `dplyr` / `nnet` functions that `wbart()` and `pwbart()` use are imported in `NAMESPACE`. Users no longer need to attach any package before calling `wbart()`, and factor covariates no longer fail with `could not find function "class.ind"`.
* `BH` is declared in `LinkingTo`: the sampler includes Boost headers (special functions and Gauss-Kronrod quadrature), which were previously found only through a local include path. The package needs R >= 4.1 (C++14 or later).
* DESCRIPTION and the package help page carry the real title, authors and URLs; the unused `rcpp_hello_world` help page from the package skeleton was removed.
* License changed from GPL (>= 2) to GPL (>= 3), which the GPL (>= 2) code of the BART package allows; the full text is in `LICENSE.md`.
* Removed bundled code the package never used (the MCMC, BaseMatrixOps and GSL headers and the unused lambda, rtgamma and rtnorm sources) and the tibble dependency. `wbart()` no longer prints its R-side progress lines and no longer evaluates the unused Gaussian-BART and DART arguments (`sigest`, `sigdf`, `sigquant`, `k`, `sigmaf`, `lambda`, `rho`), so `lambda = NA` no longer stops with an error; the sampler's start-up printout shows fixed placeholder values for them. Fits and predictions are unchanged bit for bit.
* New help pages for `wbart()`, `pwbart()`, `pwbart_grid()`, `predict.wbart()` and `convert_start_stop()` document every argument and the returned components.

## Tree-proposal fix (CoxBARTserver 0.0.3.1, 2026-10-04)

# CoxBARTserver 0.0.3 (2026-09-30)

* Consistent thinning: with `keepevery > 1`, every per-draw output (tree draws, baseline, random-effect and covariance draws, cumulative hazards) is stored at the same sweeps, so prediction pairs each tree draw with the parameters of the same sweep. `pwbart()` refuses fits whose draw counts do not pair. Fits with `keepevery = 1` are unchanged.
* `ns.block = TRUE`: optional preconditioned block MALA update of the spline baseline coefficients (off by default; the environment variable `TVSB_NSBLOCK` also switches it on).

# CoxBARTserver 0.0.2 (2026-09-27)

* `re.ncp` (default `1L`): an exact joint non-centred Metropolis move on (Sigma_b, b) in log-Cholesky coordinates, run after the Huang-Wand Gibbs update. It replaces the approximate collapsed move of `re.marginal`; `re.marginal`, `re.marginal.gh` and `re.marginal.burnin` were removed.
* The unused residual-variance draw (`$sigma`) was removed, which changes the random-number stream; same-seed draws therefore differ from 0.0.1.
* Compiled with `-ffp-contract=off` (no fused multiply-add), so draws do not depend on whether the compiler contracts floating-point operations; exact speed-ups (Gauss-Kronrod node cache, leaf cache) that do not change the draws; new `pwbart_grid()` for prediction on a shared time grid.
