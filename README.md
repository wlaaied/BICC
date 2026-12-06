# BICC: Bayesian intraclass correlation for ordinal ratings

R code for the latent-variable (cumulative probit) model with crossed subject
and rater effects, its MCMC sampler, and the analyses reported in the paper.

| File | Purpose |
|---|---|
| `BICC_function.R` | Model, priors, MCMC sampler, diagnostics, ICC summaries, plots |
| `demo.R` | Real-data analysis: the results reported in Section 4 (about 30 min on one core) |
| `exclusion_analysis.R` | Sensitivity to the excluded raters and videos (Table 4, Table S2) |
| `makevals.R` | Formats the output of `exclusion_analysis.R` into the numbers and table rows reported in the paper |
| `data.csv` | Example data set (500 scores, 100 subjects, 20 raters, balanced design) |
| `simulation_study.R` | Simulation study of Section 3 (about 100 core-hours; resumable; can be split across machines) |
| `make_simulation_tables.R` | Turns the simulation output into Table 1 and Supplementary Tables S1a-S1g (LaTeX) |
| `validation_stan_*.R/.stan` | Independent check of the sampler with Stan (optional) |

## Data

The PLH data analysed in the paper are not publicly available and are not included
in this repository. The scripts that analyse them are provided to document the
analysis: `demo.R` reads them from
`observeddatanooutliers.csv` (the analysis set), and `exclusion_analysis.R` and
section 6 of `demo.R` from `fulldata.csv` (all 500 scores, with logical columns
`excluded_rater` and `poor_quality_video`). `validation_stan_check.R` uses both
`observeddatanooutliers.csv` and `data.csv`. The method itself, the simulation
study and the example below run with `data.csv` or with simulated data.

Packages: `ordinal`, `truncnorm`, `rstan`, `lme4`, and `jsonlite` (for `makevals.R`).
The Stan check additionally needs a working C++ toolchain for `rstan`.

## Quick start

```r
source("BICC_function.R")
fit <- BICC(read.csv("data.csv"), niter = 20000, nburn = 5000,
            nchain = 4, seed = 2026, output_prefix = "example")
bicc_prob_exceed(fit)                 # P(ICC > 0.5, 0.75, 0.9)
bicc_observed_icc(fit)                # ICC of the observed scores
bicc_decision(fit, threshold = 0.75, cost_false_accept = 3, cost_false_reject = 1)
bicc_rater_effects(fit)               # rater effects and inconsistency indices
```

The data need the columns `video`, `rater`, `score` and the covariate
(`predictor` by default).

Priors: `bicc_prior("half_cauchy")` (default), `"inv_gamma"`, `"hier_exp"`, and
`"original"` (a flat hyperprior that gives an improper posterior; for comparison only).

If the CLMM optimizer fails to converge for a data set, `BICC()` continues from
default starting values, so the Bayesian fit is still obtained.

## Simulation study (Tables 1 and S1a-S1g)

1. Put `BICC_function.R`, `simulation_study.R` and `make_simulation_tables.R` in one folder.
2. Run `Rscript simulation_study.R` (all 36 scenarios on all cores but one), or split
   the work across machines, e.g. `Rscript simulation_study.R 1:12 16` on one machine
   and `Rscript simulation_study.R 13:24 16` and `25:36` on others (last number = cores).
   Each replicate is saved in `sim_results/`; an interrupted run resumes where it stopped.
   Measured cost: 25 s per fit for the smallest designs, about 2.5 min for the complete
   100 x 20 design; about 100 core-hours in total (6-7 hours on 16 cores).
3. Copy all `sim_results/*.rds` files into one `sim_results/` folder and run
   `Rscript make_simulation_tables.R`. It writes `simulation_summary.csv`,
   `simulation_summary_convergence.csv`, `table1_rows.tex` and `tables_S1.tex`.

For a quicker first pass, set `SIM$n_rep <- 50` near the top of `simulation_study.R`
(Monte Carlo standard errors are then about twice as large).

## Sensitivity to the excluded raters and videos

`exclusion_analysis.R` (about 40 minutes on one core), then `makevals.R`.
Section 6 of `demo.R` runs a shorter version from the same `fulldata.csv`.
