# =============================================================================
# Turn the simulation output into LaTeX tables
#   table1_rows.tex     rows for Table 1 of the manuscript (rho_a, core design)
#   tables_S1.tex       Supplementary Tables S1a-S1g (\input into Supplementary.tex)
# Usage: after the simulation has finished,
#   Rscript make_simulation_tables.R            (reads sim_results/)
#   Rscript make_simulation_tables.R my_results (another results folder)
# =============================================================================

source("simulation_study.R")
args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else SIM$results
S <- summarise_simulation(res_dir, "simulation_summary.csv")
perf <- S$performance; conv <- S$convergence

# ---- formatting helpers -------------------------------------------------------
num <- function(x, d = 3) ifelse(is.na(x), "--", gsub("-", "$-$", formatC(x, format = "f", digits = d)))
with_se <- function(x, se, d = 3) ifelse(is.na(x), "--",
  sprintf("%s {\\tiny(%s)}", num(x, d), ifelse(is.na(se), "--", formatC(se, format = "f", digits = d))))
rmse <- function(r) sqrt(r$MSE)
rmse_se <- function(r) ifelse(r$MSE > 0, r$MSE_MCSE / (2 * sqrt(r$MSE)), NA)   # delta method
design_lab <- c(complete = "Complete", balanced = "Balanced", unbalanced = "Unbalanced",
                mar_covariate = "MAR (covariate)", mnar_severity = "MNAR (severity)")
size_lab <- c(large = "(100, 20)", medium = "(50, 10)", small = "(30, 6)")
order_sc <- function(d) d[order(match(d$design, names(design_lab)), d$cuts != "central",
                                match(d$size, names(size_lab)), as.numeric(d$rho)), ]
get <- function(sc, method, par) perf[perf$scenario == sc & perf$method == method & perf$parameter == par, ]
scen <- order_sc(unique(perf[, c("scenario", "rho", "size", "design", "cuts")]))
scen_label <- function(s) sprintf("%s%s & %s & %s", design_lab[s$design],
                                  if (s$cuts == "skewed") ", skewed" else "", size_lab[s$size], s$rho)
pct <- function(x) ifelse(is.na(x), "--", formatC(100 * x, format = "f", digits = 1))

# ---- Table 1 (manuscript): rho_a in the core design -----------------------------
core <- scen[scen$cuts == "central" & scen$design %in% c("complete", "balanced", "unbalanced"), ]
t1 <- vapply(seq_len(nrow(core)), function(i) {
  s <- core[i, ]; b <- get(s$scenario, "bayes", "rho_agree"); c <- get(s$scenario, "clmm", "rho_agree")
  l <- get(s$scenario, "lme (observed-scale target)", "rho_agree")
  paste(scen_label(s),
        with_se(b$Bias, b$Bias_MCSE), with_se(rmse(b), rmse_se(b)), pct(b$Coverage), num(b$Width),
        with_se(c$Bias, c$Bias_MCSE), with_se(rmse(c), rmse_se(c)), pct(c$Coverage), num(c$Width),
        with_se(l$Bias, l$Bias_MCSE), with_se(rmse(l), rmse_se(l)), sep = " & ")
}, "")
writeLines(paste0(t1, " \\\\"), "table1_rows.tex")

# ---- Supplementary tables ----------------------------------------------------------
table_block <- function(label, caption, colspec, header, rows, landscape = TRUE) {
  # landscape tables use \\usepackage{pdflscape}, which also rotates the page in PDF viewers
  c(if (landscape) "\\begin{landscape}" else NULL, "\\begin{table}[p]", "\\centering", "\\scriptsize", "\\setlength{\\tabcolsep}{2.5pt}",
    sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
    sprintf("\\begin{tabular}{%s}", colspec), "\\toprule", header, "\\midrule",
    paste0(rows, " \\\\"), "\\bottomrule", "\\end{tabular}", "\\end{table}",
    if (landscape) "\\end{landscape}" else NULL, "\\clearpage", "")
}

param_table <- function(par, label, name) {
  rows <- vapply(seq_len(nrow(scen)), function(i) {
    s <- scen[i, ]
    b <- get(s$scenario, "bayes", par); m <- get(s$scenario, "bayes_median", par); c <- get(s$scenario, "clmm", par)
    paste(scen_label(s),
          with_se(b$Bias, b$Bias_MCSE), with_se(m$Bias, m$Bias_MCSE), with_se(rmse(b), rmse_se(b)),
          pct(b$Coverage), num(b$Width),
          with_se(c$Bias, c$Bias_MCSE), with_se(rmse(c), rmse_se(c)), pct(c$Coverage), num(c$Width),
          sep = " & ")
  }, "")
  header <- paste("& & & \\multicolumn{5}{c}{Bayesian} & \\multicolumn{4}{c}{CLMM} \\\\",
                  "\\cmidrule(lr){4-8} \\cmidrule(lr){9-12}",
                  "Design & $(n,m)$ & $\\rho_a$ & Bias (mean) & Bias (median) & RMSE & Cov.\\ (\\%) & Width",
                  "& Bias & RMSE & Cov.\\ (\\%) & Width \\\\")
  table_block(label,
    sprintf(paste("Simulation results for %s: bias of the posterior mean and median, root mean squared",
                  "error (RMSE) of the posterior mean, empirical coverage of 95\\%% credible intervals and their average",
                  "width; for the CLMM, bias and RMSE of the maximum likelihood estimate and coverage and width of",
                  "95\\%% Wald confidence intervals. Monte Carlo standard errors in parentheses; $R$ = %s replicates",
                  "per scenario (fewer for the CLMM where its optimizer failed to converge)."), name,
            paste(unique(perf$R[perf$method == "bayes"]), collapse = "/")),
    "l c c r r r r r r r r r", header, rows)
}

beta_cut_table <- function() {
  pars <- c("beta_predictor", "delta_1", "delta_2", "delta_3")
  rows <- vapply(seq_len(nrow(scen)), function(i) {
    s <- scen[i, ]
    cells <- unlist(lapply(pars, function(p) {
      b <- get(s$scenario, "bayes", p); c <- get(s$scenario, "clmm", p)
      c(num(b$Bias, 2), pct(b$Coverage), num(c$Bias, 2), pct(c$Coverage))
    }))
    paste(c(scen_label(s), cells), collapse = " & ")
  }, "")
  header <- paste("& & & \\multicolumn{4}{c}{$\\beta$} & \\multicolumn{4}{c}{$\\delta_1$}",
                  "& \\multicolumn{4}{c}{$\\delta_2$} & \\multicolumn{4}{c}{$\\delta_3$} \\\\",
                  "\\cmidrule(lr){4-7} \\cmidrule(lr){8-11} \\cmidrule(lr){12-15} \\cmidrule(lr){16-19}",
                  "Design & $(n,m)$ & $\\rho_a$", strrep("& B bias & B cov. & C bias & C cov. ", 4), "\\\\")
  table_block("table:S1e",
    paste("Simulation results for the fixed effect and the cut-points: bias and coverage (\\%) of 95\\%",
          "intervals for the Bayesian method (B, posterior mean and credible interval) and the CLMM (C, maximum",
          "likelihood and Wald interval). True values: $\\beta = -2$; cut-points as in Section 3."),
    paste0("l c c ", strrep("r", 16)), header, rows)
}

lme_table <- function() {
  rows <- vapply(seq_len(nrow(scen)), function(i) {
    s <- scen[i, ]; l <- get(s$scenario, "lme (observed-scale target)", "rho_agree")
    b <- get(s$scenario, "bayes", "rho_agree")
    paste(scen_label(s), with_se(l$Bias, l$Bias_MCSE), with_se(rmse(l), rmse_se(l)),
          with_se(b$Bias, b$Bias_MCSE), sep = " & ")
  }, "")
  header <- paste("Design & $(n,m)$ & $\\rho_a$ & LME bias & LME RMSE & Bayesian bias ($\\rho_a$) \\\\")
  table_block("table:S1f",
    paste("ICC from the linear mixed model fitted to the raw scores, evaluated against the true ICC of the",
          "observed scores ($\\rho^{\\text{obs}}_a$, its estimand), with the bias of the Bayesian latent-scale",
          "estimate for reference. Monte Carlo standard errors in parentheses."),
    "l c c r r r", header, rows, landscape = FALSE)
}

conv_table <- function() {
  cv <- merge(scen, conv, by = "scenario"); cv <- order_sc(cv)
  rows <- vapply(seq_len(nrow(cv)), function(i) {
    s <- cv[i, ]
    paste(scen_label(s), formatC(s$mean_obs, format = "f", digits = 0),
          pct(s$prop_converged_icc_variances), pct(s$prop_converged_all_parameters),
          formatC(s$median_min_ess_beta_cutpoints, format = "f", digits = 0),
          formatC(s$median_time_s, format = "f", digits = 0), sep = " & ")
  }, "")
  header <- paste("Design & $(n,m)$ & $\\rho_a$ & Mean $N$ & Conv.\\ ICC/var.\\ (\\%) & Conv.\\ all (\\%)",
                  "& Median ESS ($\\beta$, $\\delta$) & Median time (s) \\\\")
  table_block("table:S1g",
    paste("Convergence of the MCMC sampler in the simulation study: percentage of replicates in which",
          "$\\widehat{R} \\le 1.01$ and bulk and tail ESS $\\ge 400$ held for the variance components and ICCs,",
          "and for all parameters; median of the smallest ESS among the fixed effect and cut-points; median",
          "run time. Four chains of", SIM$mcmc$niter, "iterations,", SIM$mcmc$nburn, "of them burn-in."),
    "l c c r r r r r", header, rows, landscape = FALSE)
}

out <- c("% Generated by make_simulation_tables.R -- do not edit by hand",
         param_table("rho_agree",  "table:S1a", "the ICC for absolute agreement $\\rho_a$"),
         param_table("rho_con",    "table:S1b", "the ICC for consistency $\\rho_c$"),
         param_table("sigma_s_sq", "table:S1c", "the subject variance $\\sigma^2_s$"),
         param_table("sigma_r_sq", "table:S1d", "the rater variance $\\sigma^2_r$"),
         beta_cut_table(), lme_table(), conv_table())
writeLines(out, "tables_S1.tex")
message("Wrote table1_rows.tex, tables_S1.tex, simulation_summary.csv")
