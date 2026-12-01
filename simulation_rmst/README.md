# Simulation study

This folder contains the code of the simulation study in the paper on marginal structural models for the restricted mean survival time (RMST) with TVSurvBART weights, in two self-contained R scripts that each read from top to bottom: settings, data-generating process, true RMSTs, methods, metrics, the loop over replicates, and the summary tables. Sections 2 to 5 (data-generating process, true RMSTs, methods, metrics) are the same in both scripts apart from item (f) of section 5 (the Figure 1 data in `sim1.R`, the effective sample size of the independent draws in `sim2.R`), so each script also contains functions that only the other uses.

| Script | Part of the study | Designs |
|---|---|---|
| `sim1.R` | Point estimation | Nonlinear or linear treatment assignment × constant or time-varying treatment effect × 15% or 40% loss to follow-up, n = 1,000; nonlinear assignment, constant effect and 15% loss with n = 2,000; 500 replicates per cell |
| `sim2.R` | Interval calibration | Nonlinear and linear treatment assignment, constant effect, 15% loss to follow-up, n = 1,000; 200 replicates per cell with B = 200 Bayesian-bootstrap draws per data set |

The data mimic a registry: six covariates measured at visits 0, 1, ..., 4 that respond to past treatment, a treatment that is started at most once, at any time between visits, and never stopped, follow-up to time 5 and independent loss to follow-up. Treatment assignment follows the initiation intensity −log{1 − expit(α_j + g(L_j))} = softplus(α_j + g(L_j)) on (j − 1, j], with g linear or nonlinear, and the event hazard has a constant or time-varying treatment effect. Every estimator targets the RMST at τ = 3 and 5 under three strategies, **early** (initiation at a time uniform on (0, 1]), **late** (uniform on (2, 3]) and **never**, and the contrasts early − never, late − never and early − late. The weighted product-limit RMST estimator uses intensities from

- **Oracle-IPW**: the true intensities;
- **PH-IPW**: piecewise-exponential (Poisson) models of initiation and loss to follow-up, log-linear in the covariates;
- **TVSurvBART-IPW**: TVSurvBART without random effects, posterior-mean intensities;
- **Correct-IPW** (linear assignment only): the generator's own models, softplus initiation and a constant rate of loss to follow-up (PH-IPW's log-linear initiation model only approximates the softplus intensity);

and, in `sim1.R`, is compared with the unweighted estimator and with the Cox marginal structural model (Cox-MSM) fitted with the Oracle-, PH- and TVSurvBART-IPW weights. The reference is the Monte Carlo truth: 5 × 10⁶ subjects per treatment effect, each followed under every strategy with common random numbers.

In `sim2.R`, draw b reweights the subjects of a data set by one Dirichlet vector D_b, shared by all methods, and treats the nuisance intensities by one of three schemes: **coupled** (refitted with subject weights n D_b; TVSurvBART: the mean of four one-chain refits warm-started from the point fit), **fixed** (held at the point fit) or **independent** (drawn independently of D_b: the normal approximation of the MLE for PH- and Correct-IPW, a stored posterior draw for TVSurvBART). Oracle-IPW varies D_b only. The intervals are the 2.5% and 97.5% percentiles of the draws.

Besides the main analysis (`--study main`), both scripts run Correct-IPW under linear assignment (`--study correct`); `sim2.R` also runs the endpoint stability of the B = 200 intervals against B = 1,000 (`--study endpoint`, seeds 1–10) and the n-scale study of the linear cell at B = 1,000 and at n = 2,000 and 4,000 (`--study nscale`). For a given seed the scripts regenerate the data sets and Dirichlet multipliers of the original runs, and TVSurvBART uses their chain seeds. Cells with the same settings share their data sets: the cells `nonlin_const15` and `lin_const15` of `sim2.R`, and their `_B1000` versions, regenerate the data sets of the same cells of `sim1.R` and refit the same TVSurvBART point fits (same seeds; `sim2.R` does not read `sim1.R`'s result files), so their point estimates equal those of `sim1.R`; and the first 200 Dirichlet vectors of the B = 1,000 cells are those of the B = 200 cells.

## Requirements

- R (tested with 4.4.2) and the packages posterior and matrixStats; `sim2.R` also needs MASS. TVSurvBART-IPW also needs the package TVSurvBART, version 0.0.5 or later, whose `wbart()` takes the subject weights (`subj.w`) and the starting state (`init`) of the coupled refits: without it the other methods and `--summary` run, and `tvsurvbart` stops with a message. Install it from GitHub with `remotes::install_github("gosicksky/TVSurvBART")` (this needs a C++ compiler; see the package's README).
- The paper's runs used the same sampler under its earlier name CoxBARTserver (version 0.0.5); with the same data and seeds, TVSurvBART 0.0.5 gives identical fits.
- Tested versions: TVSurvBART 0.0.5, posterior 1.6.1, matrixStats 1.5.0, MASS 7.3.65.

## How to run

Run the scripts from this folder:

```sh
Rscript sim1.R 1 --quick                  # quick test of seed 1, main study: short TVSurvBART chains, small truth simulation
Rscript sim1.R 7                          # seed 7, main study (all nine cells)
Rscript sim1.R 1 50                       # seeds 1 to 50
Rscript sim1.R                            # all seeds, 1 to 500
Rscript sim1.R --study correct            # Correct-IPW in the four linear-assignment cells (seeds 1 to 500)
Rscript sim1.R --cells nonlin_tv15        # one cell (that of Tables 1 and 3; the cells are listed under Naming)
Rscript sim1.R --methods oracle,ph        # some methods only (unweighted, oracle, ph, tvsurvbart)
Rscript sim1.R --summary                  # only summarize the existing results (add --quick for the quick-test results)
```

`sim2.R` takes the same arguments, with the default seeds 1 to 200, the studies `main`, `correct`, `endpoint` and `nscale`, the cells `nonlin_const15`, `lin_const15`, `nonlin_const15_B1000`, `lin_const15_B1000`, `lin_const15_n2000` and `lin_const15_n4000`, and the methods `oracle`, `ph`, `correct` and `tvsurvbart`:

```sh
Rscript sim2.R 1 --quick --study main,correct                   # quick test of seed 1: short chains, at most 20 draws
Rscript sim2.R --study main,correct                             # Table 2 and Web Table W5 (seeds 1 to 200)
Rscript sim2.R --study endpoint                                 # endpoint stability (seeds 1 to 10, B = 1,000)
Rscript sim2.R 1 20 --study nscale --cells lin_const15_n4000    # seeds 1 to 20 of the linear cell at n = 4,000
```

In both scripts `--cells`, `--methods` and the seeds select within the chosen studies, and any part of a selection outside them is ignored: `--methods oracle,correct` without `--study correct` runs Oracle-IPW only. A selection with nothing inside the chosen studies runs nothing and says so (for example, `--cells lin_const15_n4000` needs `--study nscale`). An unknown study, cell, method or option, or a seed that is not a whole number, stops with the usage message. The endpoint comparison needs the `oracle`, `ph` and `tvsurvbart` result files of seeds 1–10 of both the `main` and the `endpoint` study. The `endpoint` and `nscale` studies both contain the cell `lin_const15_B1000`, whose files of seeds 1–10 serve both: run `--study endpoint` before `--study nscale` (or both in one process, `--study endpoint,nscale`), not in parallel, so that these data sets are not fitted twice.

Runs are resumable: one result file is written per cell, seed and method, existing files are skipped, and a method that stops with an error writes no file, so it is redone at the next run. A result does not depend on which other methods, cells or seeds run in the same process, so methods can also be split across machines (for example `--methods tvsurvbart` on a cluster and the others locally) into the same `results/` folder. Each run ends by summarizing all result files found so far; when several processes finish together, run `--summary` once more at the end.

Some failures do not stop a method: a TVSurvBART model whose fit stops with an error (in the engine, including a failed memory allocation, or in the check of its intensities against the engine's cumulative hazard), and a Correct-IPW fit that fails its convergence gate. As in the paper's runs, where none of the fits behind the reported results failed, the file is then written with NA point estimates (in `sim2.R` the draws of every scheme are NA too, except Correct-IPW's coupled draws, which come from refits gated one by one and are kept) and the failure is flagged (`A_failed` and `C_failed` in `tvsb$diag`, `gate_ok` in the Correct-IPW diagnostics). Likewise, in `sim1.R` a Cox-MSM fit that stops with an error gives NA Cox-MSM columns (counted in column `na` of `summary_sim1_coxmsm_convergence`). In `sim2.R` a coupled draw whose refit fails is NA (`tvsb$refit_failed`, `gate_ok` in `correct_fit$refit_diag`), and the intervals use the remaining draws (column `mean_draws` of the summaries). The fits are deterministic given the seed, so delete such a file to refit only after a transient failure. A process killed by the operating system or a scheduler writes no file for the method it was running.

To run in parallel, start several processes with different seed ranges; each uses one core, and the memory and time per process are given under Run time. With a multithreaded BLAS, set `OPENBLAS_NUM_THREADS=1` (or its equivalent) for each process. For example, four processes with 125 seeds each:

```sh
for s in 1 126 251 376; do OPENBLAS_NUM_THREADS=1 nohup Rscript sim1.R $s $((s + 124)) > log_sim1_$s.txt 2>&1 & done
```

## Results

- `results/sim1_<cell>_seed<NNN>_<method>.rds`: one file per cell, seed and method, with the 12 point estimates (`psi`) and the data set's realized loss to follow-up, events and initiations; for the IPW methods also the fitted intensities (`rates_A`, `rates_C`), the weight diagnostics (`wd`) and the support and capped-weight analyses (`support`, `caps`); for Oracle-, PH- and TVSurvBART-IPW the Cox-MSM with the same weights (`coxmsm`); for TVSurvBART the per-chain estimates and intensities, their Monte Carlo SE and the convergence diagnostics (`tvsb`); for Correct-IPW its fit diagnostics and coefficients (`correct`).
- `results/sim2_<cell>_seed<NNN>_<method>.rds`: the 12 point estimates (`point`), the B × 12 draws of every scheme (`draws`; Oracle-IPW: B_ORACLE × 12, scheme `dirichlet`), the support of the late and never point weights at t = 2 and 3 (`support`) and the nuisance fit (`ph_fit`, `correct_fit` or `tvsb`, the latter with the draws of each refit, the independent picks and their effective sample size, and the diagnostics); for TVSurvBART also the posterior-mean intensities (`rates`). Further summaries therefore need no refit.
- `results/summary_sim1_*.csv` and `results/summary_sim2_*.csv`, with the paper's tables and figures they reproduce:

| File | Content | Paper |
|---|---|---|
| `summary_sim1_table1` | Cell `nonlin_tv15`, τ = 5: Unweighted, Oracle-, PH- and TVSurvBART-IPW and the Cox-MSM with the TVSurvBART-IPW weights; bias, Monte Carlo SE, z, SD, RMSE and its Monte Carlo SE (late − never is the table's note row) | Table 1 |
| `summary_sim1_point` | The same statistics for every cell, τ, target and estimator, including the Cox-MSM with each weight set and Correct-IPW in the linear-assignment cells | Web Table W1 |
| `summary_sim1_coxmsm` | Direct estimator against the Cox-MSM with the same weights: bias, SD and RMSE of both, the paired gap and the RMSE ratio | Table 3 (`nonlin_tv15`, TVSurvBART weights, τ = 5; all targets but late − never), Web Table W2 |
| `summary_sim1_coxmsm_convergence` | Convergence of the Cox-MSM fits per cell and weight set (all fits converged in the paper's runs) | – (check) |
| `summary_sim1_figure1`, `summary_sim1_figure1_stats` | The points and statistics of the four panels: cell `nonlin_const15`, seed 1 (data seed 20361010); written once that seed has its Oracle-, PH- and TVSurvBART-IPW files, with finite intensities | Figure 1 |
| `summary_sim1_support`, `summary_sim1_support_record` | Support of the weights: positive weights, effective sample size, weight quantiles, last supported time, data sets whose weighted risk set empties before 5 | Web Table W3 |
| `summary_sim1_caps`, `summary_sim1_caps_fraction` | Estimates with the likelihood ratio capped at 10 and 20, and the shares of the subjects, risk-set entries, events and weight that the caps affect | Web Table W4 |
| `summary_sim1_convergence`, `summary_sim1_convergence_mcse`, `summary_sim1_convergence_subject`, `summary_sim1_convergence_subject_pooled`, `summary_sim1_convergence_flags` | R-hat, effective sample size and Monte Carlo SE of the TVSurvBART point fits, per subject and in aggregate, and the weight held by subjects with flagged diagnostics | Web Table W7 |
| `summary_sim1_run`, `summary_sim1_weights`, `summary_sim1_excess`, `summary_sim1_fraction_removed`, `summary_sim1_rmse_ratio` | Realized loss to follow-up and unsupported strategies per cell; weight diagnostics at t = 2 and 4; excess over Oracle-IPW, the share of the PH-IPW excess removed by TVSurvBART-IPW and the RMSE ratio | text; notes of Web Table W1 |
| `summary_sim2_table2` | Coverage, width and SD ratio at τ = 5 for never and early − never, every method and scheme (Correct-IPW rows marked in column `note`) | Table 2 |
| `summary_sim2_calibration` | Cells `nonlin_const15` and `lin_const15` (B = 200; Correct-IPW from the `correct` study), every method, scheme, target and τ: coverage, mean width, RMS bootstrap SD, empirical SD and their ratio, bias and centering, with Monte Carlo SEs | Web Table W5 |
| `summary_sim2_late_never`, `summary_sim2_late_never_support` | The late − never contrast at τ = 3 and the support of its weights | Web Appendix |
| `summary_sim2_refit` | Monte Carlo noise of the four coupled TVSurvBART refits (leave-one-refit-out) | – (check) |
| `summary_sim2_endpoint`, `summary_sim2_endpoint_by_dataset`, `summary_sim2_endpoint_nesting` | Endpoints of the B = 200 intervals against B = 1,000, with a Monte Carlo reference | – (check) |
| `summary_sim2_nscale` | Late − never, late and never at τ = 3 and never and early − never at τ = 5 for the linear cell at n = 1,000 (B = 200 from the `main` and `correct` studies, and B = 1,000 with Oracle-IPW from its first 1,000 draws), 2,000 and 4,000; written once the `nscale` study has results | – (n-scale study) |

- The true RMSTs are computed by the first summary (about 15 seconds per treatment effect) and cached in `results/truth_<effect>.rds`.
- `--quick` writes to `results/quick/` so that test runs never mix with production results. Quick results are for testing only: the chains are short, B is at most 20 (so the endpoint comparison is trivial) and the truth uses 5 × 10⁵ subjects.
- The endpoint comparison's Monte Carlo reference uses one random stream over all data sets, so it equals that of the paper's runs only when all result files of seeds 1–10 of both the `main` and the `endpoint` study are present.
- Not computed by the scripts: the plot of Figure 1 (its CSVs hold the plotted points) and the representativeness of its replicate over replicates 1–100; the checks of the estimator made before the production runs, and the check over the production results that the late and never curves coincide before time 2; the paired discordance of the late − never coverage; the structural Cox limit and the implementation and optimizer checks of the Cox-MSM other than its convergence counts; the comparison of the TVSurvBART convergence diagnostics with an earlier run with shorter chains; and the pre-registered analysis of the n-scale study (paired comparisons, the B = 200 versus 1,000 decomposition and the attribution of the coverage shortfall).
- Reproducibility: on macOS (R 4.4.2), where this was checked, the scripts compute exactly what the paper's simulation code computes: the data sets, Dirichlet multipliers and true RMSTs (the cached files byte for byte, since the paper's were also written with R 4.4.2), and every result file, checked with `identical()` for every method and study with shorter TVSurvBART chains. The paper's runs of the Unweighted, Oracle-, PH- and TVSurvBART-IPW estimators and the Cox-MSM were made on Linux (R 4.5.1 with OpenBLAS 0.3.26). Its Correct-IPW runs, the support and cap analyses (Web Tables W3 and W4) and Figure 1 were made on macOS (R 4.4.2 with R's reference BLAS); those analyses regenerated the data sets, recomputed the Oracle intensities, refitted the PH intensities and read the TVSurvBART intensities saved by the Linux runs. Recomputed on macOS, the Unweighted, Oracle- and PH-IPW point estimates agree with those of the Linux runs to about 1e-13 and the Cox-MSM to at most about 1e-5 (typically 1e-7); the Correct-IPW results are reproduced exactly. The PH- and Correct-IPW independent-scheme draws pass through an eigendecomposition (`MASS::mvrnorm`) and reproduce exactly only on the platform of their run. The TVSurvBART chains differ between platforms and engine builds (a macOS build of the engine was reported to give posterior-mean intensities 5–10% away from those of the paper's runs; this was not re-measured), so the TVSurvBART results reproduce the paper's only in distribution; the size of the difference in the RMSTs has not been measured. Applied to the paper's own per-replicate results, the summary code reproduces the numbers of the paper's summary tables to within 1e-12 (relative).
- The calibrated log rates of loss to follow-up (`ALPHA_C`, section 2) are written as hexadecimal doubles with the decimals in comments, because R does not parse every 17-digit decimal to the nearest double; `calibrate_alpha_C()` recomputes them. The scripts set R's default random number generators (`RNGkind("Mersenne-Twister", "Inversion", "Rejection")`), so a user profile cannot change the data sets.

## Run time

The cost is dominated by TVSurvBART. One `sim1.R` fit is two models, each of 4 chains with 5,000 burn-in sweeps and then 2,000 draws kept every 50th sweep; a `sim2.R` data set is the same point fit plus 200 × 4 coupled refits of 200 + 300 sweeps (B = 200). The times are those of the paper's runs on one core of the computing cluster used for the paper; the memory is the peak resident memory of one process, measured on macOS with the production number of retained draws (4 chains × 2,000; burn-in and thinning do not change memory), which overstates the memory in use (the n = 4,000 value is extrapolated; the cluster runs recorded only R-heap peaks, from gc(), at most 945, 1,682 and 3,837 MiB at n = 1,000, 2,000 and 4,000):

| Script and study | Unit | Time per unit | Units | Core-hours | Peak memory |
|---|---|---|---|---|---|
| `sim1.R` main, n = 1,000 | one TVSurvBART fit | 1.7 hours (median) | 4,000 | 6,800 | 2.5 GB |
| `sim1.R` main, n = 2,000 | one TVSurvBART fit | 3.4 hours (median) | 500 | 1,700 | 4.5 GB |
| `sim2.R` main | one data set, B = 200 | 4 hours (mean) | 400 | 1,600 | 3 GB |
| `sim2.R` endpoint | one data set, B = 1,000 | 13 hours (mean) | 20 | 260 | 3 GB |
| `sim2.R` nscale, B = 1,000 | one data set | 13 hours (mean) | 190 (seeds 1–10 from endpoint) | 2,500 | 3 GB |
| `sim2.R` nscale, n = 2,000 | one data set | 8.6 hours (mean) | 200 | 1,700 | 5 GB |
| `sim2.R` nscale, n = 4,000 | one data set | 17 hours (mean; at most 21.5) | 200 | 3,400 | about 10 GB |

The paper's main `sim1.R` runs took about 8,800 core-hours in all (the mean fit is longer than the median). A process needs the largest memory among the cells it runs (4.5 GB for a `sim1.R` main process over all nine cells, about 10 GB for a `sim2.R` nscale process that includes `lin_const15_n4000`) and about 4 GB for the summary at the end of each run; the paper's cluster jobs requested 4 GB per core at n = 1,000, 6 GB at n = 2,000 and 8 GB at n = 4,000. A result file is written only when its data set is finished, so set job time limits to match. On a recent desktop CPU (Apple M-series) one `sim1.R` fit takes about 1 hour (2 hours with n = 2,000) and a `sim2.R` data set about 2.5 hours, both extrapolated from short chains. The other methods take a few seconds per seed and cell in `sim1.R`; in `sim2.R` about a minute at n = 1,000 and B = 200, about 7 minutes at B = 1,000 (Oracle-IPW: 5,000 draws) and about 15 minutes at n = 4,000. A `--quick` run of one seed takes a few minutes (about 10 minutes for the n = 4,000 cell). A full run writes about 1.8 GB of result files with `sim1.R` and about 1 GB with `sim2.R`.

## Naming in the paper and in the code

| Paper | Code |
|---|---|
| Unweighted, Oracle-IPW, PH-IPW, Correct-IPW, TVSurvBART-IPW | methods `unweighted`, `oracle`, `ph`, `correct`, `tvsurvbart`; the paper's names in column `estimator` of the `sim1.R` summaries |
| Cox-MSM with the Oracle-, PH- or TVSurvBART-IPW weights | estimators `CoxMSM-Oracle`, `CoxMSM-PH`, `CoxMSM-TVSurvBART` (`Cox-MSM (TVSurvBART weights)` in `summary_sim1_table1`) |
| The weights of Oracle-, PH-, Correct- and TVSurvBART-IPW | column `weights`: `Oracle`, `PH`, `Correct`, `TVSurvBART` (Figure 1 CSVs: `Oracle`, `PH-IPW`, `TVSurvBART-IPW` in column `method` and in `stat`) |
| Strategies early, late and never; contrasts | `early`, `late`, `never`; `early-never`, `late-never`, `early-late`; targets `<target>@<tau>` in the result files, columns `target` and `tau` in the summaries |
| Nonlinear or linear treatment assignment; constant or time-varying effect; 15% or 40% loss to follow-up | `sim1.R` cells `nonlin_const15`, `nonlin_const40`, `nonlin_tv15`, `nonlin_tv40`, `lin_const15`, `lin_const40`, `lin_tv15`, `lin_tv40`, and `nonlin_const15_n2000` (n = 2,000); columns `assign`, `effect` and `loss` of the `sim1.R` summaries |
| The two calibration cells, their B = 1,000 reruns and the linear cell at n = 2,000 and 4,000 | `sim2.R` cells `nonlin_const15`, `lin_const15` (B = 200); `nonlin_const15_B1000`, `lin_const15_B1000` (B = 1,000, Oracle-IPW 5,000); `lin_const15_n2000`, `lin_const15_n4000` (B = 200) |
| Replicate r | `seed` r (data seed 20261009 + 10⁵ × cell id + r) |
| Coupled, fixed and independent bootstrap schemes; Oracle-IPW's Dirichlet draws | `coupled`, `fixed`, `independent`; `dirichlet` |
| Number of bootstrap draws B (for Oracle-IPW) | `B` (`B_ORACLE`) |
| Log rate of loss to follow-up α_C (rate exp(α_C)) | `alpha_C` |
