f3 <- function(x) gsub("-", "$-$", sprintf("%.3f", x))
ci <- function(s, p) sprintf("%s--%s", f3(s[p,"Lower"]), f3(s[p,"Upper"]))
lab <- c(A="Analysis set (16 raters, 95 videos)", B="Raters restored (20 raters, 95 videos)",
         C="Videos restored (16 raters, 100 videos)", D="Complete data (20 raters, 100 videos)",
         E="Excluding raters 1, 5, 9, 13, 14 (100 videos)")
F <- lapply(names(lab), function(k) list(f = readRDS(sprintf("fit_%s.rds",k)), e = readRDS(sprintf("extra_%s.rds",k))))
names(F) <- names(lab)
rows <- sapply(names(lab), function(k) { s <- F[[k]]$f$summary; e <- F[[k]]$e
  sprintf("%s & %d & %s (%s) & %s (%s) & %s & %.2f \\\\", lab[k], e$n[1], f3(s["rho_agree","Mean"]), ci(s,"rho_agree"),
          f3(s["rho_con","Mean"]), ci(s,"rho_con"), f3(e$obs["obs_rho_agree","Mean"]), e$pexc["rho_agree",1]) })
r <- readRDS("raters_D.rds")
loo <- sapply(1:20, function(j) readRDS(sprintf("loo_%02d.rds", j))["rho_agree","Mean"])
full_rho <- F$D$f$summary["rho_agree","Mean"]
excl <- r$rater %in% c(1,9,11,15)
ord <- order(-r$inconsistency)
v <- list(
  EXCLROWS = paste(rows, collapse = "\n"),
  D_RHOA = f3(F$D$f$summary["rho_agree","Mean"]), D_RHOACI = ci(F$D$f$summary,"rho_agree"),
  D_P50 = sprintf("%.2f", F$D$e$pexc["rho_agree",1]),
  B_RHOA = f3(F$B$f$summary["rho_agree","Mean"]), C_RHOA = f3(F$C$f$summary["rho_agree","Mean"]),
  D_RHOC = f3(F$D$f$summary["rho_con","Mean"]), B_RHOC = f3(F$B$f$summary["rho_con","Mean"]),
  E_RHOA = f3(F$E$f$summary["rho_agree","Mean"]), E_RHOACI = ci(F$E$f$summary,"rho_agree"),
  MINEFF = sprintf("%.2f", min(abs(r$effect_mean[excl]))), MAXEFF = sprintf("%.2f", max(abs(r$effect_mean[excl]))),
  EXCL_INC = sprintf("%.2f to %.2f", min(r$inconsistency[excl]), max(r$inconsistency[excl])),
  TOP_INC = paste(sprintf("%.2f", r$inconsistency[ord[1:3]]), collapse = ", "),
  LOO_MAX = sprintf("%.3f", max(abs(loo - full_rho))),
  LOO_RANGE = sprintf("%.3f--%.3f", min(loo), max(loo)))
cat("top inconsistency raters:", r$rater[ord[1:3]], "\n")
cat("loo:", round(loo,3), "\n which max:", which.max(abs(loo-full_rho)), "\n")
writeLines(jsonlite::toJSON(v, auto_unbox = TRUE), "excl_vals.json")
# Supplementary Table S2
r$excluded <- ifelse(excl, "yes", "")
r <- r[order(as.integer(r$rater)), ]
s2 <- sprintf("%s & %s & %s (%s, %s) & %.2f & %.2f \\\\", r$rater, r$excluded, f3(r$effect_mean), f3(r$effect_lower),
              f3(r$effect_upper), r$prob_effect_positive, r$inconsistency)
writeLines(s2, "tableS2_rows.tex")
write.csv(data.frame(rater=1:20, rho_agree_without_rater=round(loo,4)), "leave_one_rater_out.csv", row.names=FALSE)
