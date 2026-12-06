data { int N; int K; int n; int m; array[N] int z; array[N] int vid; array[N] int rat; vector[N] x; }
parameters { real beta; ordered[K-1] c; vector[n] s_raw; vector[m] r_raw;
             real<lower=0> sig_s; real<lower=0> sig_r; }
transformed parameters { vector[n] s = sig_s * s_raw; vector[m] r = sig_r * r_raw; }
model {
  beta ~ normal(0, 10); sig_s ~ cauchy(0, 2.5); sig_r ~ cauchy(0, 2.5);
  s_raw ~ std_normal(); r_raw ~ std_normal();
  z ~ ordered_probit(beta * x + s[vid] + r[rat], c);
}
generated quantities { real rho_agree = square(sig_s)/(square(sig_s)+square(sig_r)+1);
  real sigma_s_sq = square(sig_s); real sigma_r_sq = square(sig_r); }
