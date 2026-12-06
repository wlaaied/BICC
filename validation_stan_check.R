suppressMessages(library(rstan)); options(mc.cores=1)
for (f in c("observeddatanooutliers.csv","data.csv")) {
 d <- read.csv(f)
 v <- as.integer(factor(d$video)); r <- as.integer(factor(d$rater)); x <- d$predictor - mean(d$predictor)
 dat <- list(N=nrow(d),K=4,n=max(v),m=max(r),z=d$score,vid=v,rat=r,x=x)
 fit <- stan("validation_stan_model.stan", data=dat, chains=4, iter=4000, seed=1, refresh=0, control=list(adapt_delta=0.95))
 s <- summary(fit, pars=c("beta","c","sigma_s_sq","sigma_r_sq","rho_agree"))$summary
 # cut-points back to the uncentred covariate scale
 cs <- as.matrix(fit, pars="c") + as.vector(as.matrix(fit, pars="beta")) * mean(d$predictor)
 cat("\n#####", f, "\n"); print(round(s[,c("mean","sd","2.5%","97.5%","Rhat")],3))
 print(round(colMeans(cs),3))
}
