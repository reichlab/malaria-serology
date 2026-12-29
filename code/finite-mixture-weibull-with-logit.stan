//
// This Stan program defines a finite mixture model
// code copied from:
// https://mc-stan.org/docs/stan-users-guide/summing-out-the-responsibility-parameter.html


data {
  int<lower=1> N;          // number of data points
  vector[N] A;             // observed ages
  array[N] real y;         // observed MFIs
}

// k = alpha = shape
// lambda = sigma = scale
parameters {
  vector[2] beta;          // mixing proportions
  ordered[2] sigma;         // locations of mixture components
  vector<lower=0>[2] alpha;  // scales of mixture components
}

transformed parameters{
  vector<lower=0,upper=1>[N] pi = inv_logit(beta[1] + beta[2]*A);
}

model {
  beta ~ normal(0, 10);
  alpha ~ lognormal(0, 2);
  sigma ~ lognormal(0, 2);
  for (n in 1:N) {
    vector[2] lps;
    lps[1] = log(pi[n]) + weibull_lpdf(y[n] | alpha[1], sigma[1]);
    lps[2] = log(1-pi[n]) + weibull_lpdf(y[n] | alpha[2], sigma[2]);
    target += log_sum_exp(lps);
  }
}
