# Gibbs sampler for theta, S_t | I_t, S_0

library(matrixStats)
library(ggplot2)
library(tidyverse)
library(MASS)
library(coda)
################################################################################
# SDE simulator

SDE_sim <- function(x_0, theta, dt, L) {
  N <- sum(x_0)
  n <- as.integer(L / dt)
  x <- matrix(0, n + 1, 2)
  x[1, ] <- x_0
  
  for (t in seq_len(n)) {
    h1 <- theta[1] * prod(x[t, ]) / N
    h2 <- theta[2] * x[t, 2]
    
    new_infected <- h1 * dt + sqrt(h1) * rnorm(1, 0, sqrt(dt))
    recovered_infected <- h2 * dt + sqrt(h2) * rnorm(1, 0, sqrt(dt))
    
    x[t + 1, 1] <- x[t, 1] - new_infected
    x[t + 1, 2] <- x[t, 2] + new_infected - recovered_infected
    
    # Clamp to bounds
    x[t + 1, 1] <- max(x[t + 1, 1], 0)
    x[t + 1, 2] <- max(x[t + 1, 2], 0)
  }
  return(x)
}

################################################################################
# Evaluates a bivariate normal pdf

mvn_logpdf <- function(x1, x2, mu1, mu2, s11, s12, s22) {
  d1 <- x1 - mu1
  d2 <- x2 - mu2
  
  det_Sigma <- s11 * s22 - s12 * s12 + 1e-9
  
  # Combine computations
  tmp1 <- s22 * d1 - s12 * d2
  tmp2 <- -s12 * d1 + s11 * d2
  
  quad <- (d1 * tmp1 + d2 * tmp2) / det_Sigma
  
  return(-(log(4 * pi^2 * det_Sigma) + quad) * 0.5)
}

################################################################################
# Returns log f(x_i | x_{i-1}, theta)

fx_ti <- function(x_next, x_prev, theta, dt, N) {
  h1 <- theta[1] * x_prev[1] * x_prev[2] * dt / N
  h2 <- theta[2] * x_prev[2] * dt
  
  return(mvn_logpdf(
    x_next[1], x_next[2],
    x_prev[1] - h1, x_prev[2] + (h1 - h2),
    h1, -h1, h1 + h2
  ))
}

################################################################################
# Functions to calculate the log-posterior

# theta | I_t, S_t
logPost <- function(rho, x, dt) {
  theta <- exp(rho)
  n <- length(x) / 2
  N <- sum(x[1, ])
  
  # Prior distribution
  logprior <- sum(dnorm(rho, log = TRUE))
  loglike <- 0
  
  for (t in 2:n) {
    loglike <- loglike + fx_ti(x[t, ], x[t-1, ], theta, dt, N)
  }
  return(logprior + loglike)
}

# FCD for y_t
logPost_S <- function(x, theta, dt, N){
  n <- nrow(x)
  fx_t <- rep(0, n-1)
  for (i in seq_len(n-1)){
    fx_t[i] <- fx_ti(x[i+1, ], x[i, ], theta, dt, N)
  }
  return(fx_t + c(fx_t[-1], 0))
}

################################################################################
# Metropolis-Hastings functions

# theta | I_t, S_t
MH_SI <- function(x, initial, dt, V, S_FCD, N) {
  # x includes initial state (x_0)
  
  # Removes rows with S_t = 0 (Prevents dmvnorm breaking since sig = 0)
  # x <- x[seq_len(sum(x[, 2] != 0)), ]
  
  log_theta <- log(initial)
  prop <- mvrnorm(1, log_theta, V)
  
  log_accprob <- logPost(prop, x, dt) - logPost(log_theta, x, dt)
  u <- runif(1)
  
  if (log(u) < log_accprob) {
    log_theta <- prop
    S_FCD <- logPost_S(x, exp(log_theta), dt, N) 
  }
  return(list(exp(log_theta), S_FCD))
}

# S_t | I_t, theta
MH_x <- function(x, dt, theta, V, FCD, N, n) {
  
  # for y_1, ..., y_n-2
  for (i in sample(2:(n-2))) {
    
    prop <- rnorm(1, x[i, 1], V)    # Maybe add log instead
    prop <- max(prop, 1e-5)
    x_prop <- c(prop, x[i, 2])
    
    S_nextFCD <- fx_ti(x[i+1, ], x_prop, theta, dt, N)
    
    prop_FCD <- S_nextFCD + fx_ti(x_prop, x[i-1, ], theta, dt, N)
    
    log_accprob <- prop_FCD - FCD[i-1]
    u <- runif(1)
    
    if (log(u) < log_accprob) {
      x[i, 1] <- prop
      FCD[i-1] <- prop_FCD
      FCD[i] <- fx_ti(x[i+2, ], x[i+1, ], theta, dt, N) +
        S_nextFCD
    }
  }
  # Need special cases for y_n-1 and y_n
  
  # y_n-1
  prop <- rnorm(1, x[n-1, 1], V)
  prop <- max(prop, 1e-5)
  x_prop <- c(prop, x[n-1, 2])
  
  S_nextFCD <- fx_ti(x[n, ], x_prop, theta, dt, N)
  prop_FCD <- S_nextFCD + fx_ti(x_prop, x[n-2, ], theta, dt, N)
  
  log_acc <- prop_FCD - FCD[n-2]
  u <- runif(1)
  if (log(u) < log_acc) {
    x[n-1, 1] <- prop
    FCD[n-2] <- prop_FCD
    FCD[n-1] <- S_nextFCD
  }
  
  # y_n
  prop <- rnorm(1, x[n, 1], V)
  prop <- max(prop, 1e-5)
  x_prop <- c(prop, x[n, 2])
  
  prop_FCD <- fx_ti(x_prop, x[n - 1, ], theta, dt, N)
  
  log_acc <- prop_FCD - FCD[n-1]
  u <- runif(1)
  if (log(u) < log_acc) {
    x[n, 1] <- prop
    FCD[n-1] <- prop_FCD
  }
  return(list(x, FCD))
}

################################################################################
# Gibbs sampling function

Gibbs_sampler <- function(X_t, theta, dt, U, V, n_iter){
  # X_t = c(S_t, I_t), I_t and S_0 is known and 
  #                    S_i is unknown for i = 1,..,n
  # theta is our initial guess for theta
  # dt is the time step
  # U is our tuning matrix used for theta | X_t
  # V is our tuning parameter used for S_t | I_t, theta
  
  N <- sum(X_t[1, ])
  n <- nrow(X_t)
  sV <- sqrt(V)
  
  theta_mat <- matrix(0, n_iter + 1, 2)
  S_mat <- matrix(0, n_iter + 1, length(X_t)/2)
  
  theta_mat[1, ] <- theta
  S_mat[1, ] <- X_t[, 1]
  
  S_FCD <- logPost_S(X_t, theta, dt, N)
  
  for (i in seq_len(n_iter)){
    MH1 <- MH_SI(X_t, theta, dt, U, S_FCD, N)
    theta <- MH1[[1]]
    S_FCD <- MH1[[2]]
    
    MH2 <- MH_x(X_t, dt, theta, sV, S_FCD, N, n)
    X_t <- MH2[[1]]
    S_FCD <- MH2[[2]]
    
    theta_mat[(i+1), ] <- theta
    S_mat[(i+1), ] <- X_t[, 1]
  }
  return(list(theta_mat, S_mat))
}

################################################################################

run_Gibbs <- function(X_t, y, theta, dt, U, V, n_iter){
  
  X_guess <- X_t
  X_guess[, 1] <- y
  
  start_time <- Sys.time()
  Gibbs <- Gibbs_sampler(X_guess, theta, dt, U, V, n_iter)
  end_time <- Sys.time()
  runtime <- as.numeric(end_time - start_time, units = "secs")
  
  # Creates burn-in
  burn_in <- seq(1, 0.3*n_iter)
  
  theta_mat <- Gibbs[[1]][-burn_in, ]
  S_mat <- Gibbs[[2]][-burn_in, ]
  S_med <- colMedians(S_mat)
  
  # Thins trace plots if needed
  if(n_iter >= 10000){
    thin <- round(seq(1, nrow(theta_mat), length.out = 5000))
  }
  else{
    thin <- seq(1, nrow(theta_mat))
  }
  
  # Plots trace plots
  par(cex.lab = 1.5, cex.axis = 1.3, mfrow = c(2, 1))
  plot(ts(theta_mat[thin, 1]), ylab = "Beta")
  plot(ts(theta_mat[thin, 2]), ylab = "Gamma")
  
  # Plots the posterior densities
  hist(theta_mat[, 1], 30, xlab = "Beta", ylab = "Density", 
       main = "", freq = FALSE); box()
  hist(theta_mat[, 2], 30, xlab = "Gamma", ylab = "Density", 
       main = "", freq = FALSE); box()
  par(cex.lab = 1, cex.axis = 1, mfrow = c(1, 1))
  
  # Prints 95% CI and RMSE
  print(paste0("95% CI Beta: (",
               paste(quantile(theta_mat[, 1], c(0.025, 0.975)), collapse = " "),
               ")"))
  print(paste0("95% CI Gamma: (",
               paste(quantile(theta_mat[, 2], c(0.025, 0.975)), collapse = " "),
               ")"))
  print(paste("RMSE: ", sqrt(mean((S_med - X_t[, 1])^2)))) # RMSE
  
  S_df <- tibble(
    Time = seq(0, (nrow(X_t) - 1)*dt, dt),
    True = X_t[, 1],
    S_med = S_med,
    S_uq = apply(S_mat, 2, quantile, 0.975),
    S_lq = apply(S_mat, 2, quantile, 0.025)
  )
  
  # Plots of y_t
  p <- ggplot(S_df, aes(x = Time)) +
    geom_ribbon(aes(ymin = S_lq, ymax = S_uq), fill = 'blue', alpha = 0.25) +
    geom_line(aes(y = True, colour = "True"), linewidth = 1.1) +
    geom_line(aes(y = S_med, colour = "Estimated"), linewidth = 0.8) +
    scale_colour_manual(values = c("True" = "black", "Estimated" = "blue")) +
    labs(
      x = "Time",
      y = "",
    ) +
    theme_minimal() +
    theme(legend.position = c(0.85, 0.85),
          legend.background = element_rect(fill = "white", linewidth = 0.3),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
          panel.grid = element_blank(),
          legend.text = element_text(size = 14),
          axis.title.x = element_text(size = 16),
          axis.title.y = element_text(size = 16),
          axis.text.x  = element_text(size = 14),
          axis.text.y  = element_text(size = 14))
  print(p)
  print(paste("Runtime ", runtime))
  
  # Effective sample size estimates
  
  chain <- mcmc(theta_mat)
  colnames(chain) <- c("beta", "gamma")
  
  ess <- effectiveSize(chain)
  print(ess)
  ess_per_sec <- ess / runtime
  print(ess_per_sec)
  
  return(list(theta_mat, S_mat, runtime))
}

################################################################################
# Test run (as in paper)

x_0 <- c(242, 8)
theta <- c(0.6, 0.25)
dt <- 0.1
Total <- 20
set.seed(1)    # Seed used in paper

# Creates and plots epi
X <- SDE_sim(x_0, theta, dt, Total)
plot(ts(X, frequency = 1 / dt), type = "l", main = "")

# Set initial conditions
y <- seq(x_0[1], 50, length.out = nrow(X))
guess <- c(0.5, 0.4)
U_guess <- diag(1e-3, 2)
V_guess <- 3

Gibbs <- run_Gibbs(X, y, guess, dt, U_guess, V_guess, 500000)

# Results:
# "95% CI Beta: (0.501048229715486 0.705434348266256)"
# [1] "95% CI Gamma: (0.227614839212002 0.300064958007661)"
# [1] "RMSE:  2.22244074086573"
# [1] "Runtime  1249.76158094406"
# beta    gamma 
# 2031.494 6704.557 
# beta    gamma 
# 1.625505 5.364669 
# See graphs in write-up
