//
// This Stan program defines a finite mixture model
// code copied from:
// https://mc-stan.org/docs/stan-users-guide/summing-out-the-responsibility-parameter.html


data {
  int<lower=1> N;          // number of data points
  array[N] real y;         // observations
  int<lower=1> N_young;          // number of young data points
  array[N_young] real y_young;         // young observations
}

// k = alpha = shape
// lambda = sigma = scale
parameters {
  simplex[2] theta;          // mixing proportions
  ordered[2] sigma;         // locations of mixture components
  vector<lower=0>[2] alpha;  // scales of mixture components
}

transformed parameters {
  real alpha1 = alpha[1];
  real sigma1 = sigma[1];
}

model {
  sigma ~ lognormal(0, 2);
  alpha ~ lognormal(0, 2);
  
  for (n in 1:N_young) {
    target += weibull_lpdf(y_young[n] | alpha[1], sigma[1]);
  }
  
  for (n in 1:N) {
    vector[2] lps;
    lps[1] = log(theta[1]) + weibull_lpdf(y[n] | alpha1, sigma1);
    lps[2] = log(theta[2]) + weibull_lpdf(y[n] | alpha[2], sigma[2]);
    //lps[3] = log(theta[3]) + weibull_lpdf(y[n] | alpha[3], sigma[3]);
    target += log_sum_exp(lps);
  }
  
}
