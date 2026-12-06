# Sensitivity of the PLH reliability to the excluded raters and videos.
# Produces Table 4 and Supplementary Table S2.
# fulldata.csv holds all 500 scores (20 raters x 100 videos).
# Run time: about 40 minutes on one core.
suppressMessages({library(ordinal);library(truncnorm);library(rstan)})
source("BICC_function.R")
full <- read.csv("fulldata.csv")
excl_raters <- c(1, 9, 11, 15)                       # excluded from the analysis set
excl_videos <- c("308", "309", "504", "708", "1010") # removed as poor quality
coauthor_raters <- c(1, 5, 9, 13, 14)                # alternative set, identified on clinical grounds
sets <- list(
  A = subset(full, !rater %in% excl_raters & !video %in% excl_videos),
  B = subset(full, !video %in% excl_videos),
  C = subset(full, !rater %in% excl_raters),
  D = full,
  E = subset(full, !rater %in% coauthor_raters))
fits <- lapply(names(sets), function(k) {
  f <- BICC(sets[[k]][, c("video","predictor","rater","score")], niter = 20000, nburn = 5000, nchain = 4, seed = 2026, ncores = 1, verbose = FALSE)
  saveRDS(f[c("summary","convergence","accept","clmm_icc","rater_res2")], sprintf("fit_%s.rds", k))
  saveRDS(bicc_rater_effects(f), sprintf("raters_%s.rds", k))
  obs <- bicc_observed_icc(f, ndraws = 1000, nsim = 4000)
  saveRDS(list(obs = obs, pexc = bicc_prob_exceed(f, c(0.5, 0.6, 0.75)),
               cls = bicc_reliability_class(f), n = c(f$d$Nobs, f$d$Nvideo, f$d$Nrater)),
          sprintf("extra_%s.rds", k))
  if (k == "D") bicc_density_plot(f, "icc_density_alldata.pdf")
  message("done ", k); NULL
})
# leave-one-rater-out on the complete data
for (j in 1:20) {
  fn <- sprintf("loo_%02d.rds", j); if (file.exists(fn)) next
  f <- BICC(subset(full, rater != j)[, c("video","predictor","rater","score")], niter = 10000, nburn = 3000, nchain = 4, seed = 100 + j,
            ncores = 1, verbose = FALSE)
  saveRDS(f$summary[c("rho_agree","rho_con","sigma_s_sq","sigma_r_sq"), ], fn)
  message("loo ", j)
}

# Tables: run makevals.R afterwards, or inspect directly, e.g.
# readRDS("raters_D.rds")   # rater effects and inconsistency, complete data
