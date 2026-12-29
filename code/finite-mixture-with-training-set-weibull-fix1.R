library(cmdstanr)
library(posterior)
library(splines)
library(tidyverse)

training_data <- read.csv("datasets/training_serology_sample.csv")
N <- nrow(training_data)     ## num of observations

training_data_young <- training_data[training_data$AGE<=,]
N_young <- nrow(training_data_young)     ## num of observations

mdl <- cmdstan_model(stan_file = "code/finite-mixture-weibull-fix1.stan")


## for extracting weibull params, K=2
fit <- mdl$sample(data = list(N = N, ## num observations
                              y = log(training_data$PvAMA1),   
                              N_young = N_young,
                              y_young = log(training_data_young$PvAMA1)),
                  chains=4,
                  parallel_chains=4)

#shinystan::launch_shinystan(fit)

draws <- as_draws_matrix(fit$draws(c("sigma", "alpha", "theta"))) |> 
  data.frame()
mean_params <- colMeans(draws)  


hist(log(training_data$PvAMA1), breaks = 100, freq=FALSE)
for(i in 1:500){
  dist1 <- function(x) dweibull(x, shape=draws[i,"alpha.1."], scale=draws[i,"sigma.1."])*draws[i,"theta.1."]
  dist2 <- function(x) dweibull(x, shape=draws[i,"alpha.2."], scale=draws[i,"sigma.2."])*draws[i,"theta.2."]
  #dist3 <- function(x) dweibull(x, shape=draws[i,"alpha.3."], scale=draws[i,"sigma.3."])*draws[i,"theta.3."]
  curve(dist1(x) + dist2(x), add=TRUE, col=alpha("black", 0.05))
  curve(dist1(x), add=TRUE, col=alpha("blue", 0.05))
  curve(dist2(x), add=TRUE, col=alpha("red", 0.05))
  #curve(dist3(x), add=TRUE, col=alpha("green",0.05))
}

hist(log(training_data_young$PvAMA1), breaks = 100, freq=FALSE)
curve(dweibull(x, shape=draws[i,"alpha.1."], scale=draws[i,"sigma.1."]), add=TRUE, col="blue")
mle_params <- MASS::fitdistr(log(training_data_young$PvAMA1), "weibull")
curve(dweibull(x, shape=mle_params$estimate["shape"], scale=mle_params$estimate["scale"]), add=TRUE, col="red")

plot(density(log(training_data_young$PvAMA1)), add=TRUE)
curve(dweibull(x, shape=draws[i,"alpha.1."], scale=draws[i,"sigma.1."]), add=TRUE, col="blue")
curve(dweibull(x, shape=mle_params$estimate["shape"], scale=mle_params$estimate["scale"]), add=TRUE, col="red")
