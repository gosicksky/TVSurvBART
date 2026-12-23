# Simulation studies

This folder contains the code of the two simulation studies in the paper. Each study is one self-contained R script that reads from top to bottom: settings, data-generating process, covariate paths and true survival, methods, metrics, the loop over replicates, and the summary tables.

| Script | Paper | Designs |
|---|---|---|
| `sim1.R` | Simulation I | Nonlinear Cox-type hazards with a random intercept and slope: PH and non-PH with regular visits (20% and 40% total censoring), and non-PH with irregular visits (20%) |
| `sim2.R` | Simulation II | Time-dependent confounding adapted from Wen et al. (2021), no frailty (20% and 40% total censoring) |

Every setting has 200 replicates of 1500 subjects (1200 for training, 300 for testing). The scripts compare TVSurvBART (random intercept and slope) with CoxPH, the adapted frailty Cox model and a random survival forest for left-truncated right-censored data (RSF); the true model is the reference. Every method predicts the test subjects' survival along three covariate paths:

- **landmark** (primary criteria): for the subjects at risk at the landmark time s, the history up to s with the last visit carried forward beyond s, and the conditional survival to t = s + 1 (s = 1, 2 in Simulation I and 1, 2, 3 in Simulation II), scored by the IPCW AUC, Brier score, index of prediction accuracy and calibration in the large;
- **complete**: the complete generated covariate path, for RMST(τ/2) and median survival against the test subjects' latent event times, IBS, survival-curve RMSE, AUC(t) and the coverage of TVSurvBART's 95% intervals;
- **carried**: the observed history carried forward beyond the exit time (LOCF), for the same summaries and the test log score.

Besides the main analysis (`--study main`), `sim1.R` runs the random-effect ablation (`--study ablation`: TVSurvBART with a random intercept only and without random effects, PH 20%) and the prior sensitivity analysis (`--study prior`: half-t scales A = 2 and A = 1, ensemble scale s_F = 1.661; PH 20%, seeds 1–100); `sim2.R` runs the ablation at 20% censoring. For a given seed the scripts regenerate the paper's datasets and train/test splits, and TVSurvBART uses the paper's chain seeds.

## Requirements

- R (tested with 4.4.2) and the packages TVSurvBART (version 0.0.4 or later, for the fits without random effects; `install.packages("TVSurvBART")`), survival, coxme, timeROC, LTRCforests and statmod; `sim1.R` also needs mvtnorm.
- Tested versions: TVSurvBART 0.0.4, survival 3.8.3, coxme 2.2.22, timeROC 0.4, LTRCforests 0.7.0, statmod 1.5.0, mvtnorm 1.3.3.

## How to run

Run the scripts from this folder:

```sh
Rscript sim1.R 1 --quick                  # quick test of seed 1, main analysis: short MCMC chains, small RSF
Rscript sim1.R 7                          # seed 7, main analysis
Rscript sim1.R 1 50                       # seeds 1 to 50
Rscript sim1.R                            # all seeds, 1 to 200
Rscript sim1.R --study ablation           # random-effect ablation (seeds 1 to 200)
Rscript sim1.R --study prior              # prior sensitivity (seeds 1 to 100)
Rscript sim1.R --cells irregular20        # one cell: ph20, ph40, nonph20, nonph40 or irregular20
Rscript sim1.R --methods cox,fcox,true    # some methods only
Rscript sim1.R --summary                  # only summarize the existing results (add --quick for the quick-test results)
```

`sim2.R` takes the same arguments, with the studies `main` and `ablation` and the cells `cens20` and `cens40`. Each run ends by summarizing all result files found so far.

Runs are resumable: one result file is written per cell, seed and method, existing files are skipped, and a method that fails writes no file, so it is redone at the next run. To run in parallel, start several processes with different seed ranges; each process uses one core and up to about 2.5 GB of memory. For example, four processes with 50 seeds each:

```sh
for s in 1 51 101 151; do nohup Rscript sim1.R $s $((s + 49)) > log_sim1_$s.txt 2>&1 & done
```

The random survival forest (LTRCforests) can crash R on some systems, which no error handler can catch. In that case run the other methods with `--methods true,cox,fcox,tvsurvbart` and the forest alone with `--methods rsf`, for example on another machine, into the same `results/` folder. The forest is fitted directly after the train/test split, so its results do not depend on which other methods run in the same process.

## Results

- `results/sim1_<cell>_seed<NNN>_<method>.rds` and `results/sim2_<cell>_seed<NNN>_<method>.rds`: one file per cell, seed and method, with the criteria along the complete and the carried-forward paths (`fixed`), the landmark criteria (`landmark`), and for TVSurvBART the interval coverage (`coverage`) and the posterior of the random-effect covariance (`re`), plus the predicted survival matrices (`S`), so that further criteria can be computed without refitting.
- `results/summary_sim1_*.csv` and `results/summary_sim2_*.csv`, with the paper's tables and figures they reproduce:

| File | Content | Simulation I | Simulation II |
|---|---|---|---|
| `landmark` | Landmark AUC, Brier score, IPA, calibration; bias, RMSE and interval coverage against the frozen-path truth | Figure 1, Figure S1, Table S2 | Figure 1, Figure S1, Table S3 |
| `landmark_paired` | Paired landmark differences from TVSurvBART | text of Section 5.3 and Appendix E.1 | same |
| `fixed` | RMST(τ/2) and median (bias, MC SE, RMSE), IBS, RMSE_S, AUC at t = 1, 2, ..., and the number of replicates in which the test log score is −∞ (`n_logscore_inf`); `path` = complete or carried | Tables S4, S6, S7, S8, S9 | Tables S5, S6, S10, S11 |
| `auc` | Mean AUC(t) on the whole grid, with the population references (Marginal and Oracle; Reference in Simulation II) | Figure 2 | Figure 3 |
| `coverage` | Coverage and width of TVSurvBART's 95% intervals along complete paths: S_i(t), and the landmark conditional survival (all, at risk, by quartile of the truth) | Tables S12, S13 | Table S13 |
| `logscore` | Paired differences of the test log score (first minus second method) over the replicates in which both scores are finite (`n_finite` of `n_rep`) | Table S14, Table 1(b), Table S16 | Table S15, Table S16 |
| `re` | Posterior of Σ_b: mean posterior median, bias, RMSE, coverage and width of the 95% interval | Table 1(a), Table S17 | Appendix E.7 |
| `ablation` | The ablation fits next to the full model and the benchmarks, on common seeds | Table S16 | Table S16 |
| `prior` | The prior arms next to the default prior, seeds 1–100 | Table 1(b), Table S18 | – |

- The test log score follows Appendix A.3 of the paper: every method is scored on the same fixed grid cells of width 0.1, and a curve that is flat over the cell of an observed event scores −∞. This happens for the Cox models in some replicates and for RSF in most, so the comparisons use the replicates with finite scores and leave RSF out.
- The population references (AUC of the true survival over 100,000 simulated subjects with complete paths) are computed by the first summary and cached in `results/population_*.rds`.
- `--quick` writes to `results/quick/` so that test runs never mix with production results.
- Reproducibility: on a given platform the scripts generate exactly the datasets of the paper's simulation code (checked bit for bit on macOS for every design). The paper's fits ran on Linux; on another platform floating-point differences change the simulated event times slightly (by up to about 1e-8 on macOS), so the MCMC chains, and with them the TVSurvBART results, differ from the paper's within Monte Carlo error. Predictions from the paper's own fitted objects are reproduced exactly. The paper's landmark RSF results come from a forest refitted with its own seed, so the RSF landmark numbers also differ by the forest's Monte Carlo error.

## Run time

The cost is dominated by TVSurvBART. One fit with the paper's chain (20,000 burn-in sweeps, then 2,000 draws kept every 50th sweep) took a median of 7.0 hours in Simulation I (8.5 hours with irregular visits) and 8.8 hours in Simulation II on one core of the computing cluster used for the paper; on a recent desktop CPU the same chain and its predictions along the three paths take roughly 30 minutes in Simulation I (measured on an Apple M-series laptop) and 50 minutes in Simulation II. The main analysis has 1,000 fits in Simulation I and 400 in Simulation II, the ablations 400 each and the prior study 300, so the full studies need several thousand core-hours on such a cluster. The other methods take under a minute per cell. A `--quick` run of one seed takes a few minutes.

## Naming in the paper and in the code

| Paper | Code |
|---|---|
| TVSurvBART (random intercept and slope) | `tvsurvbart` |
| TVSurvBART with a random intercept only / without random effects | `tvsurvbart_ri` / `tvsurvbart_0` |
| Prior arms A₁ = A₂ = 2, A₁ = A₂ = 1, s_F ≈ 1.661 | `tvsurvbart_A2`, `tvsurvbart_A1`, `tvsurvbart_sF` |
| CoxPH, adapted frailty Cox, RSF | `cox`, `fcox`, `rsf` |
| True model (frozen path / complete path / carried forward) | `true` with `path` = frozen / complete / carried |
| PH, non-PH, non-PH with irregular visits; censoring fraction r | cells `ph20`, `ph40`, `nonph20`, `nonph40`, `irregular20` (`sim2.R`: `cens20`, `cens40`) |
| Covariates x1–x5 (Simulation I); L1–L6 and X (Simulation II) | `X1`–`X5`; `L1`–`L6` and `A` |
