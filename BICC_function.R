# =============================================================================
# BICC: Bayesian intraclass correlation for ordinal ratings
#
# Model (cumulative probit / ordinal probit mixed model):
#   y*_ij = x_i' beta + s_i + r_j + e_ij,   e_ij ~ N(0, 1)   (identification)
#   z_ij  = k  iff  delta_{k-1} < y*_ij <= delta_k,  delta_0 = -Inf, delta_K = Inf
#   s_i ~ N(0, sigma_s^2),  r_j ~ N(0, sigma_r^2)
#   beta ~ N(0, sd_beta^2 I),  cut-points: flat on the ordered set
#   sigma_s^2, sigma_r^2: prior chosen with bicc_prior() (see below)
#
# Latent-scale ICCs:
#   rho_agree = sigma_s^2 / (sigma_s^2 + sigma_r^2 + 1)   (absolute agreement)
#   rho_con   = sigma_s^2 / (sigma_s^2 + 1)                (consistency)
# Observed-scale ICCs of the ordinal scores: bicc_observed_icc().
#
# Features:
#  * Proper variance priors: half-Cauchy by default; inverse-gamma and
#    hierarchical inverse-gamma priors for sensitivity analyses. A flat
#    hyperprior on (a, b), which gives an improper posterior, is available as
#    "original" for comparison only.
#  * Cut-points updated by the Cowles (1996) Metropolis-Hastings step, plus two
#    exact translation moves and a scale move (Liu & Sabatti 2000), which
#    improve the mixing of beta and the cut-points
#  * Covariates centred internally; results reported on the original scale
#  * Overdispersed initial values; Rhat, ESS, MCSE and acceptance rates
#  * P(ICC > threshold), reliability classes and a Bayes decision rule
#  * CLMM Wald/delta-method confidence intervals for the ICC
#  * Rater diagnostics: rater effects and an inconsistency index
#  * Posterior density plot of the ICC
#
# Packages: ordinal, truncnorm, rstan (diagnostics only), parallel (base R)
# =============================================================================


# 1. Prior specification ------------------------------------------------------
# variance:
#   "half_cauchy" (default) sigma_s ~ half-Cauchy(0, scale_s), same for sigma_r.
#                 Gelman (2006); conjugate Gibbs via Wand et al. (2011).
#   "inv_gamma"   sigma^2 ~ IG(shape, rate)   [shape/rate: density
#                 prop. to (sigma^2)^(-shape-1) exp(-rate / sigma^2)]
#   "hier_exp"    sigma^2 ~ IG(a, b),  a, b ~ Exp(hyper_rate) (proper hyperprior)
#   "original"    flat (improper) prior on a, b, Exp(hyper_rate) independence
#                 proposal. Improper posterior: for comparison only.
# sd_beta: prior SD of each fixed effect (on the centred covariate scale).

bicc_prior <- function(variance = c("half_cauchy", "inv_gamma", "hier_exp", "original"),
                       scale_s = 2.5, scale_r = 2.5,
                       shape = 1, rate = 1,
                       hyper_rate = 0.5,
                       sd_beta = 10) {
  variance <- match.arg(variance)
  if (variance == "original") {
    warning("Prior 'original' uses an improper hyperprior; the joint posterior ",
            "is improper. Use it only to reproduce the submitted analysis.", call. = FALSE)
  }
  structure(list(variance = variance, scale_s = scale_s, scale_r = scale_r,
                 shape = shape, rate = rate, hyper_rate = hyper_rate,
                 sd_beta = sd_beta), class = "bicc_prior")
}

format.bicc_prior <- function(x, ...) {
  switch(x$variance,
    half_cauchy = sprintf("half-Cauchy(0, %g) on sigma_s, half-Cauchy(0, %g) on sigma_r",
                          x$scale_s, x$scale_r),
    inv_gamma   = sprintf("IG(shape = %g, rate = %g) on both variances", x$shape, x$rate),
    hier_exp    = sprintf("IG(a, b), a, b ~ Exp(%g)", x$hyper_rate),
    original    = "IG(a, b), flat (improper) prior on a, b [original]")
}


# 2. Data preparation ---------------------------------------------------------

bicc_prepare_data <- function(data, covariates = "predictor", center = TRUE,
                              scale = FALSE) {
  needed <- c("video", "rater", "score", covariates)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols) > 0) {
    stop("Data is missing column(s): ", paste(missing_cols, collapse = ", "))
  }
  data <- data[stats::complete.cases(data[, needed]), needed]
  if (min(data$score) == 0) data$score <- data$score + 1

  data$video <- factor(data$video)
  data$rater <- factor(data$rater)
  data$score <- factor(data$score, levels = sort(unique(data$score)))

  X_raw <- as.matrix(data[, covariates, drop = FALSE])
  storage.mode(X_raw) <- "double"
  x_mean <- if (center) colMeans(X_raw) else rep(0, ncol(X_raw))
  x_sd   <- if (scale)  apply(X_raw, 2, stats::sd) else rep(1, ncol(X_raw))
  X <- sweep(sweep(X_raw, 2, x_mean, "-"), 2, x_sd, "/")

  video <- as.integer(data$video)
  rater <- as.integer(data$rater)
  score <- as.integer(data$score)
  Nvideo <- nlevels(data$video); Nrater <- nlevels(data$rater)
  K <- nlevels(data$score)
  if (K < 2) stop("At least two observed score categories are needed.")

  n_per_video <- tabulate(video, Nvideo)
  n_per_rater <- tabulate(rater, Nrater)
  scores_per_subject <- if (length(unique(n_per_video)) == 1) n_per_video[1] else "Unequal"
  rater_workload     <- if (length(unique(n_per_rater)) == 1) n_per_rater[1] else "Unequal"
  type <- if (identical(rater_workload, Nvideo)) "Complete" else
          if (length(unique(n_per_rater)) == 1) "Balanced" else "Imbalanced"

  list(data = data, covariates = covariates, X = X, X_raw = X_raw,
       x_mean = x_mean, x_sd = x_sd,
       video = video, rater = rater, score = score,
       K = K, p = ncol(X), Nvideo = Nvideo, Nrater = Nrater, Nobs = length(score),
       n_per_video = n_per_video, n_per_rater = n_per_rater,
       scores_per_subject = scores_per_subject,
       rater_workload = rater_workload, type = type)
}


# 3. CLMM fit: starting values and frequentist comparison -----------------------
# Same model as above (probit link, crossed random intercepts, free cut-points,
# residual variance 1), so the two approaches estimate the same quantities.

bicc_fit_clmm <- function(d) {
  rhs <- paste(c(d$covariates, "(1 | video)", "(1 | rater)"), collapse = " + ")
  fit <- ordinal::clmm(stats::as.formula(paste("score ~", rhs)),
                       data = d$data, Hess = TRUE, link = "probit")
  sds <- unname(fit$optRes$par[(d$K - 1 + d$p) + 1:2])
  V <- tryCatch(stats::vcov(fit), error = function(e) NULL)
  se <- if (is.null(V)) rep(NA_real_, d$K - 1 + d$p) else sqrt(diag(V))[1:(d$K - 1 + d$p)]
  list(fit = fit, alpha = unname(fit$alpha), beta = unname(fit$beta),
       sd_s = sds[1], sd_r = sds[2], se = se, vcov = V)
}

# Wald confidence intervals for the CLMM ICCs (delta method on the logit scale,
# from the Hessian-based covariance of the random-effect SDs).
clmm_icc <- function(cm, level = 0.95) {
  s <- cm$sd_s; r <- cm$sd_r
  z <- stats::qnorm(1 - (1 - level) / 2)
  out <- data.frame(Estimate = c(s^2 / (s^2 + r^2 + 1), s^2 / (s^2 + 1)),
                    Lower = NA_real_, Upper = NA_real_,
                    row.names = c("rho_agree", "rho_con"))
  if (!is.null(cm$vcov)) {
    idx <- nrow(cm$vcov) - 1:0
    V <- cm$vcov[idx, idx]
    tot_a <- s^2 + r^2 + 1; tot_c <- s^2 + 1
    g_a <- c(2 * s * (r^2 + 1) / tot_a^2, -2 * r * s^2 / tot_a^2)
    g_c <- c(2 * s / tot_c^2, 0)
    for (nm in rownames(out)) {
      g <- if (nm == "rho_agree") g_a else g_c
      rho <- out[nm, "Estimate"]
      se_logit <- sqrt(drop(t(g) %*% V %*% g)) / (rho * (1 - rho))
      lg <- stats::qlogis(rho) + c(-1, 1) * z * se_logit
      out[nm, c("Lower", "Upper")] <- stats::plogis(lg)
    }
  }
  out
}


# 4. Starting values ----------------------------------------------------------
# Chain 1 starts at the CLMM estimates; with dispersed = TRUE the other chains
# start from overdispersed values around them.

bicc_inits <- function(d, cm, nchain, dispersed = TRUE) {
  if (is.null(cm)) {
    # CLMM failed: start from beta = 0, unit variances and cut-points that
    # reproduce the observed category proportions (latent SD sqrt(3))
    cum <- cumsum(tabulate(d$score, d$K))[-d$K] / d$Nobs
    cm <- list(beta = rep(0, d$p), alpha = stats::qnorm(cum) * sqrt(3),
               sd_s = 1, sd_r = 1, se = rep(0.5, d$K - 1 + d$p))
  }
  beta_c  <- cm$beta * d$x_sd                    # beta on the centred/scaled scale
  delta_c <- cm$alpha - sum(cm$beta * d$x_mean)  # cut-points for centred covariates
  base <- list(beta = beta_c, delta = delta_c,
               sigma_s_sq = max(cm$sd_s^2, 0.05), sigma_r_sq = max(cm$sd_r^2, 0.05))
  lapply(seq_len(nchain), function(k) {
    if (k == 1 || !dispersed) return(base)
    se_d <- cm$se[seq_len(d$K - 1)]; se_d[!is.finite(se_d)] <- 0.5
    se_b <- cm$se[d$K - 1 + seq_len(d$p)] * d$x_sd; se_b[!is.finite(se_b)] <- 0.5
    list(beta = base$beta + 3 * se_b * stats::rnorm(d$p),
         delta = sort(base$delta + 3 * se_d * stats::rnorm(d$K - 1)),
         sigma_s_sq = base$sigma_s_sq * exp(stats::rnorm(1)),
         sigma_r_sq = base$sigma_r_sq * exp(stats::rnorm(1)))
  })
}


# 5. One MCMC chain -----------------------------------------------------------
# Self-contained (namespaced calls only) so it can run on parallel workers.
# Each iteration:
#   1. cut-points  | beta, s, r   Cowles MH step, latent y integrated out
#   1b. joint scale move           (beta, cut-points, s, r, variances), y integrated out
#   2. latent y    | everything    truncated normal
#   3. beta        | y, s, r       normal
#   4. s, r        | y, beta       normal
#   5. translation moves          (s, delta, y) + c and (r, delta, y) + c
#   6. sigma_s^2, sigma_r^2 and their hyperparameters (depends on the prior)
# The cut-point proposal SD is tuned during burn-in only.

bicc_gibbs_chain <- function(d, init, prior, niter, nburn, seed = NULL,
                             chain_id = 1, progress_every = 0, thin = 1,
                             target_accept = 0.3) {
  if (!is.null(seed)) set.seed(seed)

  video <- d$video; rater <- d$rater; score <- d$score; X <- d$X
  K <- d$K; p <- d$p; Nvideo <- d$Nvideo; Nrater <- d$Nrater; Nobs <- d$Nobs
  n_v <- d$n_per_video; n_r <- d$n_per_rater

  # log(Phi(b) - Phi(a)), stable in both tails
  log_dpnorm <- function(a, b) {
    flip <- a > 0
    big   <- ifelse(flip, stats::pnorm(a, lower.tail = FALSE, log.p = TRUE),
                          stats::pnorm(b, log.p = TRUE))
    small <- ifelse(flip, stats::pnorm(b, lower.tail = FALSE, log.p = TRUE),
                          stats::pnorm(a, log.p = TRUE))
    out <- big + log1p(-exp(small - big))
    out[is.nan(out)] <- -Inf
    out
  }
  loglik_cut <- function(dl, eta) sum(log_dpnorm(dl[score] - eta, dl[score + 1] - eta))
  # IG(a, b) log density at s2, used by the hyperparameter MH steps
  log_ig <- function(s2, a, b) a * log(b) - lgamma(a) - (a + 1) * log(s2) - b / s2

  # beta: posterior precision is fixed
  if (p > 0) {
    prec_beta <- diag(1 / prior$sd_beta^2, p) + crossprod(X)
    R_beta <- chol(prec_beta)
  }

  beta  <- init$beta
  delta <- c(-Inf, init$delta, Inf)
  sigma_s_sq <- init$sigma_s_sq; sigma_r_sq <- init$sigma_r_sq
  s_eff <- stats::rnorm(Nvideo, 0, sqrt(sigma_s_sq))
  r_eff <- stats::rnorm(Nrater, 0, sqrt(sigma_r_sq))
  xb <- if (p > 0) drop(X %*% beta) else rep(0, Nobs)

  # hyperparameter state
  hv <- prior$variance
  lam_s <- 1; lam_r <- 1                       # half-Cauchy auxiliaries
  a_s <- b_s <- a_r <- b_r <- 5                # hierarchical IG
  hyper_names <- switch(hv, half_cauchy = c("lambda_s", "lambda_r"),
                        inv_gamma = character(0),
                        c("a_s", "b_s", "a_r", "b_r"))
  mh_hyper <- function(cur, log_target) {
    prop <- stats::rexp(1, prior$hyper_rate)
    lr <- log_target(prop) - log_target(cur)
    if (hv == "original") {   # flat prior, Exp proposal
      lr <- lr + stats::dexp(cur, prior$hyper_rate, log = TRUE) -
                 stats::dexp(prop, prior$hyper_rate, log = TRUE)
    }                         # hier_exp: Exp prior = proposal, they cancel
    acc <- log(stats::runif(1)) < lr
    c(if (acc) prop else cur, acc)
  }

  tau <- 0.1                                   # cut-point proposal SD
  tau_g <- 0.05                                # scale-move proposal SD (log scale)
  acc_cut <- 0; acc_cut_batch <- 0; acc_scale <- 0; acc_scale_batch <- 0
  # (shape, rate) of the IG density of sigma_s^2 and sigma_r^2 given the
  # current hyperparameters, used by the scale move
  var_prior_params <- function() switch(hv,
    half_cauchy = c(0.5, 1 / lam_s, 0.5, 1 / lam_r),
    inv_gamma   = c(prior$shape, prior$rate, prior$shape, prior$rate),
    c(a_s, b_s, a_r, b_r))
  acc_hyper <- stats::setNames(numeric(length(hyper_names)), hyper_names)
  if (hv == "half_cauchy") acc_hyper[] <- NA

  beta_names <- if (p > 0) paste0("beta_", d$covariates) else character(0)
  par_names <- c(beta_names, paste0("delta_", seq_len(K - 1)),
                 "sigma_s_sq", "sigma_r_sq", "rho_agree", "rho_con")
  keep_iter <- seq(1, niter, by = thin)
  draws <- matrix(NA_real_, length(keep_iter), length(par_names),
                  dimnames = list(NULL, par_names))
  hyper <- matrix(NA_real_, length(keep_iter), length(hyper_names),
                  dimnames = list(NULL, hyper_names))
  row <- 0
  # rater diagnostics: centred rater effects (identified contrasts) and the
  # realised latent residual variance of each rater (about 1 if the rater is
  # as consistent as assumed; larger values flag erratic raters)
  rater_draws <- matrix(NA_real_, length(keep_iter), Nrater)
  res2_sum <- numeric(Nrater); n_res <- 0

  for (iter in seq_len(niter)) {
    eta <- xb + s_eff[video] + r_eff[rater]

    # 1. Cowles (1996) MH update of all cut-points, y integrated out
    new <- delta
    for (k in 2:K) {
      new[k] <- truncnorm::rtruncnorm(1, a = new[k - 1], b = delta[k + 1],
                                      mean = delta[k], sd = tau)
    }
    log_q <- 0
    for (k in 2:K) {
      log_q <- log_q +
        log(stats::pnorm((delta[k + 1] - delta[k]) / tau) - stats::pnorm((new[k - 1] - delta[k]) / tau)) -
        log(stats::pnorm((new[k + 1] - new[k]) / tau)     - stats::pnorm((delta[k - 1] - new[k]) / tau))
    }
    log_r <- loglik_cut(new, eta) - loglik_cut(delta, eta) + log_q
    if (is.finite(log_r) && log(stats::runif(1)) < log_r) {
      delta <- new
      if (iter > nburn) acc_cut <- acc_cut + 1 else acc_cut_batch <- acc_cut_batch + 1
    }
    if (iter <= nburn && iter %% 50 == 0) {   # tune tau during burn-in only
      rate <- acc_cut_batch / 50
      tau <- tau * exp(rate - target_accept)
      acc_cut_batch <- 0
    }

    # 1b. scale move (y integrated out): (beta, cut-points, s, r) * g and
    #     variances * g^2, log g ~ N(0, tau_g^2); accepted with the MH ratio
    #     including the Jacobian g^(p + K - 1 + 4) (s, r terms cancel)
    lg <- stats::rnorm(1, 0, tau_g); g <- exp(lg)
    pv <- var_prior_params()
    log_r <- loglik_cut(c(-Inf, g * delta[2:K], Inf), g * eta) - loglik_cut(delta, eta) +
      (if (p > 0) -(g^2 - 1) * sum(beta^2) / (2 * prior$sd_beta^2) else 0) +
      log_ig(g^2 * sigma_s_sq, pv[1], pv[2]) - log_ig(sigma_s_sq, pv[1], pv[2]) +
      log_ig(g^2 * sigma_r_sq, pv[3], pv[4]) - log_ig(sigma_r_sq, pv[3], pv[4]) +
      (p + K - 1 + 4) * lg
    if (is.finite(log_r) && log(stats::runif(1)) < log_r) {
      beta <- beta * g; delta[2:K] <- delta[2:K] * g
      s_eff <- s_eff * g; r_eff <- r_eff * g
      sigma_s_sq <- sigma_s_sq * g^2; sigma_r_sq <- sigma_r_sq * g^2
      xb <- xb * g; eta <- eta * g
      if (iter > nburn) acc_scale <- acc_scale + 1 else acc_scale_batch <- acc_scale_batch + 1
    }
    if (iter <= nburn && iter %% 50 == 0) {
      tau_g <- tau_g * exp(acc_scale_batch / 50 - target_accept)
      acc_scale_batch <- 0
    }

    # 2. latent responses
    y <- truncnorm::rtruncnorm(Nobs, a = delta[score], b = delta[score + 1],
                               mean = eta, sd = 1)

    if (iter > nburn) {
      res2_sum <- res2_sum + as.vector(rowsum((y - eta)^2, rater, reorder = TRUE)) / n_r
      n_res <- n_res + 1
    }

    # 3. fixed effects
    if (p > 0) {
      rhs <- crossprod(X, y - s_eff[video] - r_eff[rater])
      mu <- backsolve(R_beta, forwardsolve(t(R_beta), rhs))
      beta <- drop(mu + backsolve(R_beta, stats::rnorm(p)))
      xb <- drop(X %*% beta)
    }

    # 4. random effects
    var_s <- 1 / (n_v + 1 / sigma_s_sq)
    s_eff <- stats::rnorm(Nvideo, var_s * as.vector(rowsum(y - xb - r_eff[rater], video, reorder = TRUE)),
                          sqrt(var_s))
    var_r <- 1 / (n_r + 1 / sigma_r_sq)
    r_eff <- stats::rnorm(Nrater, var_r * as.vector(rowsum(y - xb - s_eff[video], rater, reorder = TRUE)),
                          sqrt(var_r))

    # 5. translation moves: the likelihood is invariant to adding c to
    #    (s, cut-points, y); c is drawn exactly from its conditional
    cs <- stats::rnorm(1, -mean(s_eff), sqrt(sigma_s_sq / Nvideo))
    s_eff <- s_eff + cs; delta[2:K] <- delta[2:K] + cs; y <- y + cs
    cr <- stats::rnorm(1, -mean(r_eff), sqrt(sigma_r_sq / Nrater))
    r_eff <- r_eff + cr; delta[2:K] <- delta[2:K] + cr; y <- y + cr

    # 6. variance components
    ss_s <- sum(s_eff^2); ss_r <- sum(r_eff^2)
    if (hv == "half_cauchy") {
      sigma_s_sq <- 1 / stats::rgamma(1, (Nvideo + 1) / 2, rate = ss_s / 2 + 1 / lam_s)
      lam_s      <- 1 / stats::rgamma(1, 1, rate = 1 / sigma_s_sq + 1 / prior$scale_s^2)
      sigma_r_sq <- 1 / stats::rgamma(1, (Nrater + 1) / 2, rate = ss_r / 2 + 1 / lam_r)
      lam_r      <- 1 / stats::rgamma(1, 1, rate = 1 / sigma_r_sq + 1 / prior$scale_r^2)
      hv_now <- c(lam_s, lam_r)
    } else if (hv == "inv_gamma") {
      sigma_s_sq <- 1 / stats::rgamma(1, Nvideo / 2 + prior$shape, rate = ss_s / 2 + prior$rate)
      sigma_r_sq <- 1 / stats::rgamma(1, Nrater / 2 + prior$shape, rate = ss_r / 2 + prior$rate)
      hv_now <- numeric(0)
    } else {
      # hyperparameters given the current variance, then the variance
      m1 <- mh_hyper(a_s, function(a) log_ig(sigma_s_sq, a, b_s)); a_s <- m1[1]
      m2 <- mh_hyper(b_s, function(b) log_ig(sigma_s_sq, a_s, b)); b_s <- m2[1]
      sigma_s_sq <- 1 / stats::rgamma(1, Nvideo / 2 + a_s, rate = ss_s / 2 + b_s)
      m3 <- mh_hyper(a_r, function(a) log_ig(sigma_r_sq, a, b_r)); a_r <- m3[1]
      m4 <- mh_hyper(b_r, function(b) log_ig(sigma_r_sq, a_r, b)); b_r <- m4[1]
      sigma_r_sq <- 1 / stats::rgamma(1, Nrater / 2 + a_r, rate = ss_r / 2 + b_r)
      if (iter > nburn) acc_hyper <- acc_hyper + c(m1[2], m2[2], m3[2], m4[2])
      hv_now <- c(a_s, b_s, a_r, b_r)
    }

    if ((iter - 1) %% thin == 0) {
      row <- row + 1
      beta_orig  <- beta / d$x_sd
      delta_orig <- delta[2:K] + sum(beta_orig * d$x_mean)
      draws[row, ] <- c(beta_orig, delta_orig, sigma_s_sq, sigma_r_sq,
                        sigma_s_sq / (1 + sigma_s_sq + sigma_r_sq),
                        sigma_s_sq / (1 + sigma_s_sq))
      if (length(hv_now)) hyper[row, ] <- hv_now
      rater_draws[row, ] <- r_eff - mean(r_eff)
    }
    if (progress_every > 0 && iter %% progress_every == 0) {
      message("Chain ", chain_id, ": iteration ", iter, " of ", niter)
    }
  }

  n_post <- max(niter - nburn, 1)
  list(draws = draws, hyper = hyper, kept_iter = keep_iter,
       rater_draws = rater_draws, rater_res2 = res2_sum / max(n_res, 1),
       accept = c(cut_points = acc_cut / n_post, scale = acc_scale / n_post,
                  acc_hyper / n_post),
       tau = c(cut_points = tau, scale = tau_g))
}


# 6. Run several chains ---------------------------------------------------------

bicc_run_chains <- function(d, inits, prior, niter, nburn, seed = NULL, ncores = 1,
                            progress_every = 0, thin = 1) {
  nchain <- length(inits)
  seeds <- if (is.null(seed)) rep(list(NULL), nchain) else as.list(seed + seq_len(nchain))
  run_one <- function(k, d, inits, prior, niter, nburn, seeds, progress_every, thin, f) {
    f(d, inits[[k]], prior, niter, nburn, seed = seeds[[k]], chain_id = k,
      progress_every = progress_every, thin = thin)
  }
  args <- list(d = d, inits = inits, prior = prior, niter = niter, nburn = nburn,
               seeds = seeds, progress_every = progress_every, thin = thin,
               f = bicc_gibbs_chain)
  ncores <- max(1, min(ncores, nchain))
  chains <- if (ncores == 1) {
    do.call(lapply, c(list(X = seq_len(nchain), FUN = run_one), args))
  } else {
    cl <- parallel::makeCluster(ncores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    do.call(parallel::parLapply, c(list(cl = cl, X = seq_len(nchain), fun = run_one), args))
  }
  to_array <- function(name) {
    m <- lapply(chains, `[[`, name)
    if (ncol(m[[1]]) == 0) return(NULL)
    aperm(simplify2array(m), c(1, 3, 2))               # iter x chain x P
  }
  list(sims = to_array("draws"), hyper = to_array("hyper"),
       rater_draws = to_array("rater_draws"),
       rater_res2 = rowMeans(sapply(chains, `[[`, "rater_res2")),
       kept_iter = chains[[1]]$kept_iter,
       accept = do.call(rbind, lapply(chains, `[[`, "accept")),
       tau = do.call(rbind, lapply(chains, `[[`, "tau")))
}


# 7. Main function ------------------------------------------------------------
# Arguments
#   data         data frame with video, rater, score and the covariate columns
#   niter, nburn iterations per chain and burn-in (burn-in also tunes the sampler)
#   nchain       number of chains
#   prior        bicc_prior() object
#   covariates   covariate column names (centred internally)
#   dispersed    overdispersed starting values for chains 2..nchain
#   seed, ncores, thin, progress_every
#   output_prefix  prefix for output files (NULL: no files)
#   verbose      print results
# Returns an object of class "bicc".

BICC <- function(data, niter = 20000, nchain = 4, nburn = 5000,
                 prior = bicc_prior(), covariates = "predictor",
                 dispersed = TRUE, seed = NULL,
                 ncores = max(1, min(nchain, parallel::detectCores() - 1, na.rm = TRUE)),
                 thin = 1, progress_every = 0,
                 output_prefix = NULL, verbose = TRUE) {
  stopifnot(nburn < niter, inherits(prior, "bicc_prior"))
  if (!is.null(seed)) set.seed(seed)

  d  <- bicc_prepare_data(data, covariates)
  # The CLMM supplies starting values and a frequentist comparison. If its
  # optimizer fails, the Bayesian analysis continues from simple starting values.
  clmm_error <- NULL
  cm <- tryCatch(bicc_fit_clmm(d), error = function(e) {
    clmm_error <<- conditionMessage(e); NULL })
  if (!is.null(clmm_error) && verbose) message("CLMM failed (", clmm_error,
                                               "); using default starting values")
  inits <- bicc_inits(d, cm, nchain, dispersed)

  t0 <- Sys.time()
  run <- bicc_run_chains(d, inits, prior, niter, nburn, seed = seed, ncores = ncores,
                         progress_every = progress_every, thin = thin)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  warm <- sum(run$kept_iter <= nburn)
  fit <- structure(list(
    sims = run$sims, hyper = run$hyper, warmup = warm,
    rater_draws = run$rater_draws, rater_res2 = run$rater_res2,
    accept = run$accept, tau = run$tau, prior = prior,
    clmm = cm, clmm_error = clmm_error,
    clmm_icc = if (is.null(cm)) data.frame(Estimate = c(NA_real_, NA_real_), Lower = NA_real_,
                 Upper = NA_real_, row.names = c("rho_agree", "rho_con")) else clmm_icc(cm),
    d = d,
    settings = list(niter = niter, nburn = nburn, nchain = nchain, thin = thin,
                    seed = seed, elapsed_sec = elapsed)),
    class = "bicc")
  fit$convergence <- bicc_convergence(fit)
  fit$summary     <- bicc_summary(fit)

  if (verbose) print(fit)
  if (!is.null(output_prefix)) bicc_write_outputs(fit, output_prefix)
  invisible(fit)
}


# 8. Post-processing ------------------------------------------------------------

bicc_post <- function(fit, param) {
  a <- fit$sims[, , param, drop = FALSE]
  as.vector(a[-seq_len(fit$warmup), , 1])
}

bicc_convergence <- function(fit) {
  conv <- as.data.frame(unclass(rstan::monitor(fit$sims, warmup = fit$warmup,
                                               print = FALSE)))
  rownames(conv) <- dimnames(fit$sims)[[3]]
  conv
}

bicc_summary <- function(fit, level = 0.95) {
  probs <- c((1 - level) / 2, 0.5, 1 - (1 - level) / 2)
  conv <- fit$convergence
  out <- t(vapply(dimnames(fit$sims)[[3]], function(p) {
    v <- bicc_post(fit, p)
    q <- stats::quantile(v, probs, names = FALSE)
    c(Mean = mean(v), SD = stats::sd(v), Median = q[2], Lower = q[1], Upper = q[3])
  }, numeric(5)))
  out <- as.data.frame(out)
  out$MCSE <- conv[rownames(out), "se_mean"]
  out$Rhat <- conv[rownames(out), "Rhat"]
  out$Bulk_ESS <- conv[rownames(out), "Bulk_ESS"]
  out$Tail_ESS <- conv[rownames(out), "Tail_ESS"]
  out
}

# Hyperparameter posterior summaries
bicc_hyper_summary <- function(fit) {
  if (is.null(fit$hyper)) return(NULL)
  h <- fit$hyper[-seq_len(fit$warmup), , , drop = FALSE]
  t(apply(h, 3, function(v) c(Mean = mean(v), Median = stats::median(v),
                              Lower = stats::quantile(v, 0.025, names = FALSE),
                              Upper = stats::quantile(v, 0.975, names = FALSE))))
}

# Posterior probabilities that the ICC exceeds thresholds
bicc_prob_exceed <- function(fit, thresholds = c(0.5, 0.75, 0.9),
                             params = c("rho_agree", "rho_con")) {
  out <- t(vapply(params, function(p) {
    v <- bicc_post(fit, p); vapply(thresholds, function(t) mean(v > t), 0)
  }, numeric(length(thresholds))))
  if (length(thresholds) == 1) out <- t(out)
  dimnames(out) <- list(params, paste0("P(ICC>", thresholds, ")"))
  out
}

# Posterior probability of each reliability class (default: Koo & Li 2016)
bicc_reliability_class <- function(fit, param = "rho_agree",
                                   cuts = c(0.5, 0.75, 0.9),
                                   labels = c("Poor", "Moderate", "Good", "Excellent")) {
  v <- bicc_post(fit, param)
  tab <- table(cut(v, c(-Inf, cuts, Inf), labels = labels, right = FALSE)) / length(v)
  c(tab)
}

# Bayes decision on whether the scoring system meets a reliability threshold.
# Loss: cost_false_accept if adopted but ICC <= threshold,
#       cost_false_reject if rejected but ICC > threshold.
# Expected loss is minimised by adopting iff
#   P(ICC > threshold) > cost_false_accept / (cost_false_accept + cost_false_reject).
bicc_decision <- function(fit, threshold = 0.75, param = "rho_agree",
                          cost_false_accept = 1, cost_false_reject = 1) {
  p_exc <- mean(bicc_post(fit, param) > threshold)
  cutoff <- cost_false_accept / (cost_false_accept + cost_false_reject)
  data.frame(threshold = threshold, prob_exceed = p_exc, required_prob = cutoff,
             exp_loss_adopt = (1 - p_exc) * cost_false_accept,
             exp_loss_reject = p_exc * cost_false_reject,
             decision = if (p_exc > cutoff) "adopt" else "do not adopt")
}

# Observed-scale ICCs of the ordinal scores implied by the model.
# For each posterior draw, pairs of scores of the same subject by two different
# raters (agreement) or by the same rater with independent errors (consistency)
# are simulated at the observed covariate values, and the ICC is
# E_x[Cov(z, z' | x)] / E_x[Var(z | x)], matching the conditioning on x
# used by the latent ICC.
bicc_observed_icc <- function(fit, ndraws = 1000, nsim = 4000, seed = 1) {
  set.seed(seed)
  d <- fit$d
  pars <- dimnames(fit$sims)[[3]]
  post <- fit$sims[-seq_len(fit$warmup), , , drop = FALSE]
  post <- matrix(post, ncol = dim(post)[3], dimnames = list(NULL, pars))
  post <- post[sample(nrow(post), min(ndraws, nrow(post))), , drop = FALSE]
  bcols <- grep("^beta_", pars); dcols <- grep("^delta_", pars)
  Xs <- d$X_raw[!duplicated(d$video), , drop = FALSE]   # one row per subject
  cut_z <- function(y, dl) findInterval(y, dl) + 1
  icc_one <- function(th) {
    xb <- if (length(bcols)) drop(Xs[sample(nrow(Xs), nsim, TRUE), , drop = FALSE] %*% th[bcols]) else 0
    s  <- stats::rnorm(nsim, 0, sqrt(th["sigma_s_sq"]))
    r1 <- stats::rnorm(nsim, 0, sqrt(th["sigma_r_sq"]))
    r2 <- stats::rnorm(nsim, 0, sqrt(th["sigma_r_sq"]))
    dl <- th[dcols]
    z1 <- cut_z(xb + s + r1 + stats::rnorm(nsim), dl)
    z2 <- cut_z(xb + s + r2 + stats::rnorm(nsim), dl)       # different rater
    z3 <- cut_z(xb + s + r1 + stats::rnorm(nsim), dl)       # same rater
    g <- if (length(bcols)) xb else rep(0, nsim)
    cen <- function(z) z - stats::ave(z, g)                   # condition on x
    c1 <- cen(z1); c2 <- cen(z2); c3 <- cen(z3)
    v <- (mean(c1^2) + mean(c2^2)) / 2
    c(obs_rho_agree = mean(c1 * c2) / v, obs_rho_con = mean(c1 * c3) / v)
  }
  res <- t(apply(post, 1, icc_one))
  t(apply(res, 2, function(v) c(Mean = mean(v), Median = stats::median(v),
                                Lower = stats::quantile(v, 0.025, names = FALSE),
                                Upper = stats::quantile(v, 0.975, names = FALSE))))
}

print.bicc <- function(x, digits = 3, ...) {
  line <- strrep("-", 70)
  d <- x$d
  cat(line, "\nBICC: ordinal probit mixed model\n", line, "\n", sep = "")
  cat("Prior:", format(x$prior), "| beta ~ N(0,", x$prior$sd_beta, "^2)\n")
  cat("Data:", d$Nobs, "scores,", d$Nvideo, "subjects,", d$Nrater, "raters (",
      d$type, "design)\n")
  cat("MCMC:", x$settings$nchain, "chains x", x$settings$niter, "iterations,",
      x$settings$nburn, "burn-in,", round(x$settings$elapsed_sec, 1), "s\n")
  acc <- colMeans(x$accept, na.rm = TRUE)
  acc <- acc[is.finite(acc)]
  cat("Acceptance rates:", paste(names(acc), round(acc, 2), sep = " = ", collapse = ", "), "\n")
  bad <- rownames(x$summary)[x$summary$Rhat > 1.01 | x$summary$Bulk_ESS < 400]
  if (length(bad)) {
    cat("WARNING: Rhat > 1.01 or ESS < 400 for:", paste(bad, collapse = ", "), "\n")
  } else cat("Convergence: all Rhat <= 1.01 and bulk ESS >= 400\n")
  cat(line, "\nPosterior summary (95% credible intervals)\n", sep = "")
  print(round(x$summary, digits))
  cat(line, "\nCLMM (probit) ICC with 95% Wald confidence intervals\n", sep = "")
  if (is.null(x$clmm)) cat("CLMM not available:", x$clmm_error, "\n") else print(round(x$clmm_icc, digits))
  cat(line, "\nPosterior probability that the ICC exceeds thresholds\n", sep = "")
  print(round(bicc_prob_exceed(x), digits))
  cat(line, "\n", sep = "")
  invisible(x)
}


# Rater diagnostics: posterior of each rater's effect relative to the
# average rater (positive = scores higher), and the realised latent residual
# variance (inconsistency index; about 1 for a rater who fits the model).
bicc_rater_effects <- function(fit) {
  a <- fit$rater_draws[-seq_len(fit$warmup), , , drop = FALSE]
  v <- matrix(a, ncol = dim(a)[3])
  data.frame(rater = levels(fit$d$data$rater),
             n_scores = fit$d$n_per_rater,
             effect_mean = colMeans(v),
             effect_lower = apply(v, 2, stats::quantile, 0.025),
             effect_upper = apply(v, 2, stats::quantile, 0.975),
             prob_effect_positive = colMeans(v > 0),
             inconsistency = fit$rater_res2)
}


# 9. Plots and files ------------------------------------------------------------

bicc_traceplots <- function(fit, file = NULL, max_points = 4000) {
  sims <- fit$sims
  keep <- (fit$warmup + 1):dim(sims)[1]
  keep <- keep[unique(round(seq(1, length(keep), length.out = min(max_points, length(keep)))))]
  if (!is.null(file)) { grDevices::pdf(file, width = 10, height = 7); on.exit(grDevices::dev.off(), add = TRUE) }
  op <- graphics::par(mfrow = c(2, 2)); on.exit(graphics::par(op), add = TRUE, after = FALSE)
  for (p in dimnames(sims)[[3]]) {
    graphics::matplot(keep, sims[keep, , p], type = "l", lty = 1, col = seq_len(dim(sims)[2]),
                      xlab = "Iteration (after burn-in)", ylab = "",
                      main = sprintf("%s (Rhat %.3f, ESS %.0f)", p,
                                     fit$summary[p, "Rhat"], fit$summary[p, "Bulk_ESS"]))
  }
  invisible(NULL)
}

bicc_density_plot <- function(fit, file = NULL, params = c("rho_agree", "rho_con"),
                              thresholds = c(0.5, 0.75, 0.9)) {
  if (!is.null(file)) { grDevices::pdf(file, width = 9, height = 4.5); on.exit(grDevices::dev.off(), add = TRUE) }
  op <- graphics::par(mfrow = c(1, length(params))); on.exit(graphics::par(op), add = TRUE, after = FALSE)
  lab <- c(rho_agree = "ICC, absolute agreement", rho_con = "ICC, consistency")
  for (p in params) {
    v <- bicc_post(fit, p); dens <- stats::density(v, from = 0, to = 1)
    ci <- stats::quantile(v, c(0.025, 0.975))
    graphics::plot(dens, main = lab[p], xlab = expression(rho), xlim = c(0, 1), lwd = 2)
    sel <- dens$x >= ci[1] & dens$x <= ci[2]
    graphics::polygon(c(ci[1], dens$x[sel], ci[2]), c(0, dens$y[sel], 0),
                      col = grDevices::adjustcolor("steelblue", 0.3), border = NA)
    graphics::abline(v = thresholds, lty = 2, col = "grey40")
    if (!is.na(fit$clmm_icc[p, "Estimate"]))
      graphics::abline(v = fit$clmm_icc[p, "Estimate"], col = "red", lty = 3, lwd = 2)
    graphics::legend("topleft", bty = "n", cex = 0.8,
                     legend = c("95% credible interval", "CLMM estimate", "Thresholds"),
                     fill = c(grDevices::adjustcolor("steelblue", 0.3), NA, NA),
                     border = NA, lty = c(NA, 3, 2), col = c(NA, "red", "grey40"))
  }
  invisible(NULL)
}

bicc_write_outputs <- function(fit, prefix) {
  bicc_traceplots(fit, paste0(prefix, "_traceplots.pdf"))
  bicc_density_plot(fit, paste0(prefix, "_icc_density.pdf"))
  utils::write.csv(fit$summary, paste0(prefix, "_summary.csv"))
  utils::capture.output({
    print(fit)
    cat("\nAcceptance rates by chain\n"); print(round(fit$accept, 3))
    cat("\nHyperparameter posterior summaries\n"); print(bicc_hyper_summary(fit))
    cat("\nFull convergence diagnostics (rstan::monitor)\n"); print(fit$convergence)
  }, file = paste0(prefix, "_report.txt"))
  invisible(NULL)
}


# 10. Sensitivity analyses -------------------------------------------------------

# Refit under several priors and tabulate the variance components and ICCs
bicc_prior_sensitivity <- function(data, priors, params = c("sigma_s_sq", "sigma_r_sq",
                                                            "rho_agree", "rho_con"), ...) {
  fits <- lapply(priors, function(pr) BICC(data, prior = pr, verbose = FALSE, ...))
  list(fits = fits, table = bicc_compare(fits, params))
}

# Side-by-side posterior summaries from several fits (priors, datasets, ...)
bicc_compare <- function(fits, params = c("rho_agree", "rho_con")) {
  do.call(rbind, lapply(names(fits), function(nm) {
    s <- fits[[nm]]$summary[params, c("Mean", "Lower", "Upper", "Rhat", "Bulk_ESS")]
    data.frame(fit = nm, parameter = params, s, row.names = NULL)
  }))
}
