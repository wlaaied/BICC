# =============================================================================
# Simulation study (Section 3 of the paper)
#
# Scenarios: three ICC values x three sample sizes x three designs (complete,
# balanced, unbalanced), plus skewed cut-points and covariate-dependent (MAR)
# and severity-dependent (MNAR) missingness. Performance measures: bias, RMSE,
# coverage and width of 95% intervals, with Monte Carlo standard errors, and
# MCMC convergence in every replicate.
#
# Each replicate is saved to its own file, so the study can be stopped and
# resumed. Cost (measured): 25 s per fit for the smallest designs to 2.5 min
# for the complete 100 x 20 design, about 100 core-hours in total for
# 36 scenarios x 200 replicates; e.g. 6-7 hours on 16 cores. Run with:  Rscript simulation_study.R
# Then summarise with: source("simulation_study.R"); summarise_simulation()
# =============================================================================

suppressMessages({library(ordinal); library(truncnorm); library(rstan); library(lme4)})
source("BICC_function.R")

# ---- Settings -----------------------------------------------------------------
SIM <- list(
  n_rep   = 200,                 # replicates per scenario
  results = "sim_results",       # one .rds file per replicate
  ncores  = max(1, parallel::detectCores() - 1),
  mcmc    = list(niter = 10000, nburn = 3000, nchain = 4),
  beta    = -2,
  x_values = 2:8                 # covariate (age) drawn uniformly from these
)

# Variance components with sigma_s^2 + sigma_r^2 = 9 (total latent variance 10 with the residual)
RHO_SETTINGS <- list(
  `0.2` = c(sigma_s_sq = 2, sigma_r_sq = 7),
  `0.5` = c(sigma_s_sq = 5, sigma_r_sq = 4),
  `0.8` = c(sigma_s_sq = 8, sigma_r_sq = 1)
)
CUTS <- list(
  central = c(-14, -10, -6),     # roughly even categories
  skewed  = c(-8, -6, -4)        # most scores in the lowest category
)
SIZES <- list(large = c(n = 100, m = 20), medium = c(n = 50, m = 10),
              small = c(n = 30, m = 6))

# Scenario grid: a core factorial design plus one-at-a-time variations
make_scenarios <- function() {
  core <- expand.grid(rho = names(RHO_SETTINGS), size = names(SIZES),
                      design = c("complete", "balanced", "unbalanced"),
                      cuts = "central", stringsAsFactors = FALSE)
  extra_cuts <- expand.grid(rho = names(RHO_SETTINGS), size = "large",
                            design = "balanced", cuts = "skewed",
                            stringsAsFactors = FALSE)
  extra_miss <- expand.grid(rho = names(RHO_SETTINGS), size = "large",
                            design = c("mar_covariate", "mnar_severity"),
                            cuts = "central", stringsAsFactors = FALSE)
  sc <- rbind(core, extra_cuts, extra_miss)
  sc$id <- sprintf("S%02d_%s_%s_%s_%s", seq_len(nrow(sc)), sc$design, sc$size,
                   sc$cuts, sub("\\.", "", sc$rho))
  sc
}

# ---- Data generation ------------------------------------------------------------
# complete       every rater scores every subject
# balanced       k = 5 raters per subject, equal rater workload (cyclic design)
# unbalanced     k = 3 raters per subject chosen at random (unequal workload)
# mar_covariate  balanced design, then scores dropped with a probability that
#                depends on the observed covariate only (ignorable)
# mnar_severity  balanced design, then scores dropped with a probability that
#                depends on the latent subject effect s_i (non-ignorable)
simulate_data <- function(sc, seed) {
  set.seed(seed)
  n <- SIZES[[sc$size]]["n"]; m <- SIZES[[sc$size]]["m"]
  v <- RHO_SETTINGS[[sc$rho]]; cuts <- CUTS[[sc$cuts]]
  x <- sample(SIM$x_values, n, replace = TRUE)
  s <- stats::rnorm(n, 0, sqrt(v["sigma_s_sq"]))
  r <- stats::rnorm(m, 0, sqrt(v["sigma_r_sq"]))

  k <- min(if (sc$design == "unbalanced") 3 else 5, m)
  pairs <- switch(sc$design,
    complete   = expand.grid(video = seq_len(n), rater = seq_len(m)),
    unbalanced = do.call(rbind, lapply(seq_len(n), function(i)
                   data.frame(video = i, rater = sample(m, k)))),
    # balanced and the two missingness designs start from the cyclic design
    do.call(rbind, lapply(seq_len(n), function(i)
      data.frame(video = i, rater = ((i - 1) * k + 0:(k - 1)) %% m + 1))))

  y <- SIM$beta * x[pairs$video] + s[pairs$video] + r[pairs$rater] + stats::rnorm(nrow(pairs))
  dat <- data.frame(video = pairs$video, rater = pairs$rater,
                    predictor = x[pairs$video], score = findInterval(y, cuts) + 1)

  if (sc$design == "mar_covariate") {        # older horses scored less often
    p_miss <- stats::plogis(-2.5 + 0.4 * (dat$predictor - 2))
    dat <- dat[stats::runif(nrow(dat)) > p_miss, ]
  }
  if (sc$design == "mnar_severity") {        # severe cases (high s) scored less
    z_s <- s[dat$video] / sqrt(v["sigma_s_sq"])
    p_miss <- stats::plogis(-1.2 + 1.2 * z_s)
    dat <- dat[stats::runif(nrow(dat)) > p_miss, ]
  }
  dat
}

true_values <- function(sc) {
  v <- RHO_SETTINGS[[sc$rho]]
  c(beta_predictor = SIM$beta,
    setNames(CUTS[[sc$cuts]], paste0("delta_", 1:3)),
    sigma_s_sq = unname(v["sigma_s_sq"]), sigma_r_sq = unname(v["sigma_r_sq"]),
    rho_agree = unname(v["sigma_s_sq"] / (sum(v) + 1)),
    rho_con   = unname(v["sigma_s_sq"] / (v["sigma_s_sq"] + 1)))
}

# Observed-scale ICC of the scores (the estimand of an LME fitted to the raw
# scores), conditional on x, by large Monte Carlo
true_observed_icc <- function(sc, nsim = 2e5, seed = 99) {
  set.seed(seed)
  v <- RHO_SETTINGS[[sc$rho]]; cuts <- CUTS[[sc$cuts]]
  x <- sample(SIM$x_values, nsim, TRUE); s <- stats::rnorm(nsim, 0, sqrt(v[1]))
  z <- function() findInterval(SIM$beta * x + s + stats::rnorm(nsim, 0, sqrt(v[2])) +
                                 stats::rnorm(nsim), cuts) + 1
  c1 <- (z1 <- z()) - stats::ave(z1, x); c2 <- (z2 <- z()) - stats::ave(z2, x)
  mean(c1 * c2) / ((mean(c1^2) + mean(c2^2)) / 2)
}

# ---- Fitting one replicate -----------------------------------------------------
fit_replicate <- function(sc, rep) {
  file <- file.path(SIM$results, sprintf("%s_rep%03d.rds", sc$id, rep))
  if (file.exists(file)) return(invisible(NULL))
  seed <- 1e5 * match(sc$id, make_scenarios()$id) + rep
  dat <- simulate_data(sc, seed)
  truth <- true_values(sc)
  out <- list(scenario = sc, rep = rep, n_obs = nrow(dat),
              n_subjects = length(unique(dat$video)), n_raters = length(unique(dat$rater)),
              category_props = prop.table(table(factor(dat$score, 1:4))))

  # Bayesian (default half-Cauchy prior)
  bayes <- tryCatch({
    f <- BICC(dat, niter = SIM$mcmc$niter, nburn = SIM$mcmc$nburn,
              nchain = SIM$mcmc$nchain, seed = seed, ncores = 1, verbose = FALSE)
    s <- f$summary[names(truth), ]
    list(est = setNames(s$Mean, names(truth)),
         est_median = setNames(s$Median, names(truth)),
         lower = setNames(s$Lower, names(truth)), upper = setNames(s$Upper, names(truth)),
         max_rhat = max(f$summary$Rhat), min_ess = min(f$summary$Bulk_ESS),
         rhat = setNames(f$summary$Rhat, rownames(f$summary)),
         ess  = setNames(pmin(f$summary$Bulk_ESS, f$summary$Tail_ESS), rownames(f$summary)),
         accept = colMeans(f$accept, na.rm = TRUE), time = f$settings$elapsed_sec,
         clmm_ok = is.null(f$clmm_error), clmm_error = f$clmm_error,
         clmm = f$clmm, clmm_icc = f$clmm_icc)
  }, error = function(e) list(error = conditionMessage(e)))
  out$bayes <- bayes[setdiff(names(bayes), c("clmm", "clmm_icc", "clmm_error"))]

  # CLMM (same model, maximum likelihood) with Wald intervals
  out$clmm <- tryCatch({
    if (!is.null(bayes$error)) stop("Bayesian fit failed: ", bayes$error)
    if (is.null(bayes$clmm)) stop(bayes$clmm_error)   # CLMM optimizer failed
    cm <- bayes$clmm; z <- stats::qnorm(0.975)
    est <- c(cm$beta, cm$alpha, cm$sd_s^2, cm$sd_r^2,
             bayes$clmm_icc$Estimate)
    names(est) <- names(truth)
    se_fixed <- cm$se[c(4, 1:3)]                       # beta, then cut-points
    V <- cm$vcov; se_sd <- if (is.null(V)) c(NA, NA) else sqrt(diag(V))[5:6]
    # variances: Wald interval for log(sd), squared
    var_lo <- (c(cm$sd_s, cm$sd_r) * exp(-z * se_sd / c(cm$sd_s, cm$sd_r)))^2
    var_hi <- (c(cm$sd_s, cm$sd_r) * exp( z * se_sd / c(cm$sd_s, cm$sd_r)))^2
    lower <- c(est[1:4] - z * se_fixed, var_lo, bayes$clmm_icc$Lower)
    upper <- c(est[1:4] + z * se_fixed, var_hi, bayes$clmm_icc$Upper)
    names(lower) <- names(upper) <- names(truth)
    list(est = est, lower = lower, upper = upper)
  }, error = function(e) list(error = conditionMessage(e)))

  # LME on the raw scores: its ICC targets the observed-scale ICC
  out$lme <- tryCatch({
    dat$video <- factor(dat$video); dat$rater <- factor(dat$rater)
    lf <- lme4::lmer(score ~ predictor + (1 | video) + (1 | rater), data = dat)
    vc <- as.data.frame(lme4::VarCorr(lf))
    vs <- vc$vcov[vc$grp == "video"]; vr <- vc$vcov[vc$grp == "rater"]; ve <- vc$vcov[vc$grp == "Residual"]
    list(est = c(rho_agree = vs / (vs + vr + ve)))
  }, error = function(e) list(error = conditionMessage(e)))

  saveRDS(out, file)
  invisible(NULL)
}

run_simulation <- function(scenarios = make_scenarios(), reps = seq_len(SIM$n_rep),
                           ncores = SIM$ncores) {
  dir.create(SIM$results, showWarnings = FALSE)
  jobs <- expand.grid(i = seq_len(nrow(scenarios)), rep = reps)
  todo <- !file.exists(file.path(SIM$results, sprintf("%s_rep%03d.rds",
                                                      scenarios$id[jobs$i], jobs$rep)))
  jobs <- jobs[todo, ]
  message(nrow(jobs), " replicate fits to run on ", ncores, " core(s)")
  run_job <- function(j) fit_replicate(scenarios[jobs$i[j], ], jobs$rep[j])
  if (ncores == 1) {
    invisible(lapply(seq_len(nrow(jobs)), run_job))
  } else {
    cl <- parallel::makeCluster(ncores); on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, {
      suppressMessages({library(ordinal); library(truncnorm); library(rstan); library(lme4)})
      source("BICC_function.R")
    })
    parallel::clusterExport(cl, c("SIM", "RHO_SETTINGS", "CUTS", "SIZES", "make_scenarios",
                                  "simulate_data", "true_values", "fit_replicate",
                                  "scenarios", "jobs"), envir = environment())
    invisible(parallel::parLapplyLB(cl, seq_len(nrow(jobs)), run_job))
  }
}

# ---- Performance measures with Monte Carlo SEs (Morris et al. 2019) -----------
perf <- function(est, lower, upper, truth) {
  ok <- is.finite(est); est <- est[ok]; R <- length(est)
  err <- est - truth
  cov <- if (!is.null(lower)) {
    inside <- (lower[ok] <= truth & upper[ok] >= truth)
    inside[is.na(inside)] <- FALSE; mean(inside)
  } else NA
  width <- if (!is.null(lower)) upper[ok] - lower[ok] else NA
  mse <- mean(err^2)
  c(R = R,
    Bias = mean(err), Bias_MCSE = stats::sd(err) / sqrt(R),
    MAE = mean(abs(err)), MAE_MCSE = stats::sd(abs(err)) / sqrt(R),
    MSE = mse, MSE_MCSE = stats::sd(err^2) / sqrt(R),
    Coverage = cov, Coverage_MCSE = sqrt(cov * (1 - cov) / R),
    Width = mean(width), Width_MCSE = stats::sd(width) / sqrt(R))
}

summarise_simulation <- function(results = SIM$results, file = "simulation_summary.csv") {
  files <- list.files(results, full.names = TRUE, pattern = "\\.rds$")
  res <- lapply(files, readRDS)
  ids <- vapply(res, function(r) r$scenario$id, "")
  rows <- list()
  for (id in unique(ids)) {
    rr <- res[ids == id]; sc <- rr[[1]]$scenario; truth <- true_values(sc)
    for (method in c("bayes", "bayes_median", "clmm")) {
      src <- if (method == "bayes_median") "bayes" else method
      ok <- vapply(rr, function(r) is.null(r[[src]]$error), TRUE)
      g <- function(what) do.call(rbind, lapply(rr[ok], function(r) r[[src]][[what]]))
      E <- g(if (method == "bayes_median") "est_median" else "est")
      L <- g("lower"); U <- g("upper")
      for (p in names(truth)) {
        rows[[length(rows) + 1]] <- data.frame(scenario = id, sc[c("rho", "size", "design", "cuts")],
          method = method, parameter = p, failures = sum(!ok),
          t(perf(E[, p], L[, p], U[, p], truth[p])))
      }
    }
    ok <- vapply(rr, function(r) is.null(r$lme$error), TRUE)
    obs_truth <- true_observed_icc(sc)
    rows[[length(rows) + 1]] <- data.frame(scenario = id, sc[c("rho", "size", "design", "cuts")],
      method = "lme (observed-scale target)", parameter = "rho_agree", failures = sum(!ok),
      t(perf(vapply(rr[ok], function(r) r$lme$est[["rho_agree"]], 0), NULL, NULL, obs_truth)))
  }
  tab <- do.call(rbind, rows)
  conv <- do.call(rbind, lapply(unique(ids), function(id) {
    b <- lapply(res[ids == id], `[[`, "bayes")
    b <- b[vapply(b, function(x) is.null(x$error), TRUE)]
    prim <- c("sigma_s_sq", "sigma_r_sq", "rho_agree", "rho_con")
    ok_prim <- vapply(b, function(x) all(x$rhat[prim] <= 1.01) && all(x$ess[prim] >= 400), TRUE)
    ok_all  <- vapply(b, function(x) all(x$rhat <= 1.01) && all(x$ess >= 400), TRUE)
    data.frame(scenario = id,
               prop_converged_icc_variances = mean(ok_prim),   # Rhat <= 1.01, ESS >= 400
               prop_converged_all_parameters = mean(ok_all),
               median_min_ess_beta_cutpoints = stats::median(vapply(b, function(x)
                 min(x$ess[!names(x$ess) %in% prim]), 0)),
               median_time_s = stats::median(vapply(b, `[[`, 0, "time")),
               mean_obs = mean(vapply(res[ids == id], `[[`, 0, "n_obs")))
  }))
  utils::write.csv(tab, file, row.names = FALSE)
  utils::write.csv(conv, sub("\\.csv$", "_convergence.csv", file), row.names = FALSE)
  list(performance = tab, convergence = conv)
}

# Command line:
#   Rscript simulation_study.R              all 36 scenarios, all cores
#   Rscript simulation_study.R 1:12         scenarios 1-12 only (split the study
#   Rscript simulation_study.R 13:24 8      across machines; last number = cores)
# Results from several machines can be combined by copying their sim_results
# folders into one folder before running summarise_simulation().
if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  sc <- make_scenarios()
  idx <- if (length(args) >= 1) eval(parse(text = args[1])) else seq_len(nrow(sc))
  nc  <- if (length(args) >= 2) as.integer(args[2]) else SIM$ncores
  message("Running scenarios: ", paste(sc$id[idx], collapse = ", "))
  run_simulation(sc[idx, ], ncores = nc)
}
