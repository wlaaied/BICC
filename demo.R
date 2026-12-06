# =============================================================================
# Real-data analysis: PLH scores (95 videos, 16 raters, 379 scores)
# Produces the results reported in Section 4 of the paper.
# =============================================================================

# install.packages(c("ordinal", "truncnorm", "rstan", "lme4"))
suppressMessages({library(ordinal); library(truncnorm); library(rstan)})
source("BICC_function.R")
dir.create("results", showWarnings = FALSE)

data <- read.csv("observeddatanooutliers.csv")
MCMC <- list(niter = 20000, nburn = 5000, nchain = 4)   # per chain

# ---- 1. Main analysis (Table 2, Figure: traces and ICC density) -----------
# Convergence diagnostics, overdispersed starting values, ICC density plot
fit <- BICC(data, niter = MCMC$niter, nburn = MCMC$nburn, nchain = MCMC$nchain,
            prior = bicc_prior("half_cauchy", scale_s = 2.5, scale_r = 2.5),
            seed = 2026, output_prefix = "results/PLH_main")

# ---- 2. ICC on the scale of the observed scores ---------------------------
obs_icc <- bicc_observed_icc(fit, ndraws = 2000, nsim = 5000)
print(round(obs_icc, 3))

# ---- 3. Decision-oriented summaries ---------------------------------------
print(round(bicc_prob_exceed(fit, thresholds = c(0.5, 0.6, 0.75, 0.9)), 3))
print(round(bicc_reliability_class(fit), 3))           # Koo & Li (2016) classes
# Example: adopting an unreliable system judged 3 times as costly as
# rejecting a reliable one
print(bicc_decision(fit, threshold = 0.5, cost_false_accept = 3, cost_false_reject = 1))
print(bicc_decision(fit, threshold = 0.75, cost_false_accept = 3, cost_false_reject = 1))

# ---- 4. Prior sensitivity -------------------------------------------------
priors <- list(
  `half-Cauchy(0, 1)`      = bicc_prior("half_cauchy", scale_s = 1,   scale_r = 1),
  `half-Cauchy(0, 2.5)`    = bicc_prior("half_cauchy", scale_s = 2.5, scale_r = 2.5),
  `half-Cauchy(0, 5)`      = bicc_prior("half_cauchy", scale_s = 5,   scale_r = 5),
  `IG(1, 1)`               = bicc_prior("inv_gamma", shape = 1,     rate = 1),
  `IG(0.1, 0.1)`           = bicc_prior("inv_gamma", shape = 0.1,   rate = 0.1),
  `IG(0.001, 0.001)`       = bicc_prior("inv_gamma", shape = 0.001, rate = 0.001),
  `IG(a,b), a,b ~ Exp(0.5)` = bicc_prior("hier_exp", hyper_rate = 0.5),
  `Original (improper)`    = suppressWarnings(bicc_prior("original"))
)
sens <- bicc_prior_sensitivity(data, priors, niter = MCMC$niter, nburn = MCMC$nburn,
                               nchain = MCMC$nchain, seed = 2026)
print(sens$table, digits = 3)
write.csv(sens$table, "results/PLH_prior_sensitivity.csv", row.names = FALSE)
print(bicc_hyper_summary(sens$fits[["IG(a,b), a,b ~ Exp(0.5)"]]))
print(bicc_hyper_summary(sens$fits[["Original (improper)"]]))   # drifting hyperparameters

# ---- 5. Sensitivity to starting values ------------------------------------
# Chains already start from overdispersed values (Rhat compares them).
# A second, independent run with a different seed:
fit_b <- BICC(data, niter = MCMC$niter, nburn = MCMC$nburn, nchain = MCMC$nchain,
              seed = 7, verbose = FALSE)
print(bicc_compare(list(run_1 = fit, run_2 = fit_b),
                   params = c("beta_predictor", "sigma_s_sq", "sigma_r_sq", "rho_agree")),
      digits = 3)

# ---- 6. Sensitivity to the excluded raters and videos ---------------------
# Needs the full data set (all 20 raters, 100 videos) with columns
# video, rater, score, predictor, excluded_rater (TRUE/FALSE) and
# poor_quality_video (TRUE/FALSE).
if (file.exists("fulldata.csv")) {
  full <- read.csv("fulldata.csv")
  subsets <- list(
    `Analysis set (16 raters, 95 videos)` = subset(full, !excluded_rater & !poor_quality_video),
    `All raters, 95 videos`               = subset(full, !poor_quality_video),
    `16 raters, all videos`               = subset(full, !excluded_rater),
    `All raters, all videos`              = full)
  excl_fits <- lapply(subsets, BICC, niter = MCMC$niter, nburn = MCMC$nburn,
                      nchain = MCMC$nchain, seed = 2026, verbose = FALSE)
  excl_tab <- bicc_compare(excl_fits, c("sigma_s_sq", "sigma_r_sq", "rho_agree", "rho_con"))
  print(excl_tab, digits = 3)
  write.csv(excl_tab, "results/PLH_exclusion_sensitivity.csv", row.names = FALSE)
  # Rater effects and inconsistency indices: bicc_rater_effects(fit);
  # see exclusion_analysis.R
}

# ---- 7. Table 2 of the manuscript ------------------------------------------
lme <- lme4::lmer(score ~ predictor + (1 | video) + (1 | rater), data = data)
vc <- as.data.frame(lme4::VarCorr(lme))
tab2 <- data.frame(
  Bayes_mean  = fit$summary$Mean, Bayes_SD = fit$summary$SD,
  Bayes_lower = fit$summary$Lower, Bayes_upper = fit$summary$Upper,
  row.names = rownames(fit$summary))
tab2$CLMM_est <- c(fit$clmm$beta, fit$clmm$alpha, fit$clmm$sd_s^2, fit$clmm$sd_r^2,
                   fit$clmm_icc$Estimate)
tab2$CLMM_lower <- c(rep(NA, 6), fit$clmm_icc$Lower)
tab2$CLMM_upper <- c(rep(NA, 6), fit$clmm_icc$Upper)
print(round(tab2, 3))
write.csv(tab2, "results/PLH_table2.csv")
cat("LME ICC (observed score scale):",
    round(vc$vcov[vc$grp == "video"] / sum(vc$vcov), 3), "\n")   # compare with obs_icc, not rho_agree
