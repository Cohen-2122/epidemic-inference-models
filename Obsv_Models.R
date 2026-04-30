library(parallel)
library(ggplot2)
library("tidyverse")
library(patchwork)

################################################################################
# Function for solving the deterministic SIR model
# (see deterministic_simulation.R for info)

eulerSIR <- function(x_0, theta, dt, L) {
  n <- as.integer(L / dt)
  x <- matrix(0, n + 1, 2)
  x[1, ] <- prop.table(x_0)
  
  beta_dt <- theta[1] * dt
  gamma_dt <- theta[2] * dt
  
  for (t in seq_len(n)) {
    new_infections <- beta_dt * x[t, 1] * x[t, 2]
    x[t + 1, 1] <- x[t, 1] - new_infections
    x[t + 1, 2] <- x[t, 2] + new_infections - gamma_dt * x[t, 2]
  }
  return(x)
}

################################################################################
# Additive Gaussian noise Y_t ~ N (I_t, sigma^2)

Add_GaussianNoise <- function(x_0, theta, Noise, dt, Length) {
  I_t <- eulerSIR(x_0, theta, dt, Length)[, 2]
  Noisy_data <- rnorm(length(I_t), mean = I_t, sd = Noise)

  return(Noisy_data)
}

# Corresponding Likelihood function

# Y_t is fitted to an additive Gaussian noise model
Add_Loglike <- function(par, x_0, Y_t, dt, Length){
  I_t <- eulerSIR(x_0, par[-3], dt, Length)[, 2]
  Ll <- sum(dnorm(Y_t, mean = I_t, sd = par[3], log = TRUE))
  
  return(Ll)
}

################################################################################
# Poisson approximation noise Y_t ~ N (I_t, I_t * sigma^2)

Poisson_Noise <- function(x_0, theta, Noise, dt, Length) {
  I_t <- eulerSIR(x_0, theta, dt, Length)[, 2]
  Noisy_data <- rnorm(length(I_t), mean = I_t, sd = I_t * Noise)

  return(Noisy_data)
}

# Corresponding Likelihood function

# Y_t is fitted to a Poisson noise model
Poi_Loglike <- function(par, x_0, Y_t, dt, Length){
  I_t <- eulerSIR(x_0, par[-3], dt, Length)[, 2]
  Ll <- sum(dnorm(Y_t, mean = I_t, sd = par[3]*I_t, log = TRUE))
  
  return(Ll)
}

################################################################################
# Multiplicative Gaussian noise Y_t ~ logN (log (I_t), sigma^2)

Mult_GaussianNoise <- function(x_0, theta, Noise, dt, Length) {
  I_t <- eulerSIR(x_0, theta, dt, Length)[, 2]
  Noisy_data <- rlnorm(length(I_t), mean = log(I_t), sd = Noise)

  return(Noisy_data)
}

# Corresponding Likelihood function

# Y_t is fitted to a multiplicative Gaussian noise model
Mult_Loglike <- function(par, x_0, Y_t, dt, Length){
  I_t <- eulerSIR(x_0, par[-3], dt, Length)[, 2]
  Ll <- sum(dlnorm(Y_t, mean = log(I_t), sd = par[3], log = TRUE))
  
  return(Ll)
}

################################################################################
# Tests a given observation model

test_obvsModels <- function(func, theta, Noise, config, sims = 100, CI = 0.95) {
  x_0 <- config[[1]]
  dt <- config[[2]]
  L <- config[[3]]
  alpha <- (1 - CI) / 2

  # Generate Sims of observation models
  sims_list <- mclapply(seq_len(sims), function(x) {
    func(x_0, theta, Noise, dt, L)
  }, mc.cores = detectCores())

  I_mat <- sapply(sims_list, identity)

  I_df <- tibble(
    Time = seq(0, L, dt),
    I_expected = apply(I_mat, 1, mean),
    I_uq = apply(I_mat, 1, quantile, 1 - alpha),
    I_lq = apply(I_mat, 1, quantile, alpha)
  )

  ggplot(I_df, aes(x = Time)) +
    geom_ribbon(aes(ymin = I_lq, ymax = I_uq), alpha = 0.2, colour = NA) +
    geom_line(aes(y = I_expected), linewidth = 1) +
    labs(y = "") +
    theme_minimal() +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
          panel.grid = element_blank(),
          axis.title.x = element_text(size = 16),
          axis.title.y = element_text(size = 16),
          axis.text.x  = element_text(size = 14),
          axis.text.y  = element_text(size = 14))
}


################################################################################

x_0 <- c(242, 8)
theta <- c(0.6, 0.25)
Noise <- 0.05
dt <- 0.025
Length <- 40
x <- seq(0, Length, dt)

data_AGauss <- Add_GaussianNoise(x_0, theta, Noise, dt, Length)
plot(x, data_AGauss, type = 'l')

data_Poi <- Poisson_Noise(x_0, theta, Noise, dt, Length)
plot(x, data_Poi, type = 'l')

data_MGauss <- Mult_GaussianNoise(x_0, theta, Noise, dt, Length)
plot(x, data_MGauss, type = 'l')

library("maxLik")
MLEs <- maxLik(
  logLik = Add_Loglike,
  start = c(0.4, 0.3, 0.2),
  tol = -1, reltol = 1e-12,
  x_0 = x_0, Y_t = data_AGauss, dt = dt, Length = Length
)
MLEs

# 95% bounds on each model
test_obvsModels(Add_GaussianNoise, theta, Noise, list(x_0, dt, Length), sims = 10000)
test_obvsModels(Poisson_Noise, theta, Noise, list(x_0, dt, Length), sims = 10000)
test_obvsModels(Mult_GaussianNoise, theta, Noise, list(x_0, dt, Length), sims = 10000)
