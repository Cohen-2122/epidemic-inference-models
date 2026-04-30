library(deSolve)
library(MASS)
library(coda)
library(ggplot2)
library("tidyverse")

################################################################################
# Simulation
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
# ODE system for LNA

LNA_system <- function(t, y, parms){
 # y = c(bS_t, bI_t, V_SS, V_SI, V_II)
 # parms = c(beta, gamma, N)
  
  N <- parms[3]
  beta <- parms[1] / N
  gamma <- parms[2]
  S <- y[1]
  I <- y[2]
  V_SS <- y[3]
  V_SI <- y[4]
  V_II <- y[5]
  
  h1 <- beta*S*I
  h2 <- gamma*I
  
  dS <- -h1
  dI <- h1 - h2
  dV_SS <- beta*(S*I - 2*(I*V_SS + S*V_SI))
  dV_SI <- beta*(I*(V_SS - V_SI) + S*(V_SI - V_II) - S*I) - gamma*V_SI
  dV_II <- beta*(2*(I*V_SI + S*V_II) + S*I) + gamma*(I - 2*V_II)

  return(c(dS, dI, dV_SS, dV_SI, dV_II))
}

################################################################################
# Simulates LNA system

LNA_sim <- function(x_0, theta, dt, L){
  n <- as.integer(L / dt)
  N <- sum(x_0)
  parms <- c(theta, N)
  
  X <- matrix(0, n+1, 2)
  X[1, ] <- x_0
  
  v_t <- matrix(0,2,2)
  
  for(t in seq_len(n)){
    theta_t <- c(X[t, ], 0, 0, 0)
    val_after <- theta_t + dt*LNA_system(t*dt, theta_t, parms)
    
    eta_t <- val_after[1:2]
    
    if(eta_t[2] < 1e-6){
      X[(t+1):(n+1), 1] <- eta_t[1]
      X[(t+1):(n+1), 2] <- 0
      return(X)
    }
    else{
      v_t <- matrix(c(val_after[3:4], val_after[4:5]), 2)
      X[t+1, ] <- mvrnorm(1, eta_t, v_t)
    }
  }
  return(X)
}

################################################################################
# Function for tidying and plotting density data

plot_SIR <- function(SI, config){
  x_0 <- config[[1]]
  dt <- config[[2]]
  L <- config[[3]]
  
  epi_df <- tibble(
    Time = seq(0, L, dt),
    Susceptibles = SI[, 1],
    Infected = SI[, 2],
    Removed = 1 - rowSums(SI)
  ) |> pivot_longer(-Time, names_to = "State")
  
  ggplot(epi_df, aes(x = Time, y = value, colour = State)) +
    geom_line(size = 1) +
    # labs(x = "Time", y = "% of population", title = "Deterministic SIR Model") +
    scale_colour_brewer(palette = "Set1") +
    theme_minimal() +
    ylab("") +
    theme(legend.position = c(0.85, 0.5),
          legend.background = element_rect(fill = "white", linewidth = 0.3),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
          panel.grid = element_blank(),
          legend.text = element_text(size = 14),
          axis.title.x = element_text(size = 16),
          axis.title.y = element_text(size = 16),
          axis.text.x  = element_text(size = 14),
          axis.text.y  = element_text(size = 14))
}

################################################################################
# Simulation test

x_0 <- c(242, 8)
theta <- c(0.6, 0.25)
dt <- 0.1
Total <- 20

set.seed(1)
X <- LNA_sim(x_0, theta, dt, Total)
plot_SIR(X/250, list(x_0, dt, Total))

################################################################################
# Inference
################################################################################
# Calculates log likelihood

# Prior for theta
logPrior <- function(rho) {
  return(sum(dnorm(rho, log = TRUE)))
}

# Returns loglike and X estimate
LNA_FF <- function(x_0, theta, dt, obs){
  # eta_0 = x_0
  # v_0 = 0
  # obs = (I_0, ..., I_n) (infected population)
  
  n <- length(obs)
  N <- sum(x_0)
  parms <- c(theta, N)
  
  y_vec <- rep(0, n)
  y_vec[1] <- x_0
  eta_curr <- x_0
  v_curr <- 0
  loglike <- 0
  
  for(i in seq_len(n-1)){
    theta_t <- c(eta_curr, v_curr, 0, 0)
    val_after <- theta_t + dt*LNA_system(i*dt, theta_t, parms)
    
    eta_t <- val_after[1:2]
    V_SS <- val_after[3]
    V_SI <- val_after[4]
    V_II <- val_after[5]
    
    # failsafe
    if (V_II <= 0){
      y_vec[(i+1):n] <- y_vec[i]
      return(list(loglike = loglike, y = y_vec))
    }
    else{
      loglike = loglike + dnorm(obs[i+1], eta_t[2], sqrt(V_II), log = TRUE)
      K <- V_SI / V_II
      eta_curr <- eta_t + c(K, 1) * (obs[i+1] - eta_t[2])
      v_curr <- V_SS - K * V_SI
      y_vec[i+1] <- rnorm(1, eta_curr[1], sqrt(v_curr))
    }
  }
  return(list(loglike = loglike, y = y_vec))
}

# Returns loglike (more efficient for MH)
LNA_FF_opt <- function(x_0, theta, dt, y){
  n <- length(y) - 1
  N <- sum(x_0)
  parms <- c(theta, N)
  
  eta_curr <- x_0
  vii_curr <- 0
  loglike <- 0
  
  for(t in seq_len(n)){
    theta_t <- c(eta_curr, vii_curr, 0, 0)
    val_after <- theta_t + dt*LNA_system(t*dt, theta_t, parms)
    
    eta_t <- val_after[1:2]
    V_SS <- val_after[3]
    V_SI <- val_after[4]
    V_II <- val_after[5]
    
    if (V_II <= 0){
      return(loglike)
    }
    else{
      K <- V_SI / V_II
      eta_curr <- eta_t + c(K, 1) * (y[t+1] - eta_t[2])
      vii_curr <- V_SS - K * V_SI
      loglike = loglike + dnorm(y[t+1], eta_t[2], sqrt(V_II), log = TRUE)
    }
  }
  return(loglike)
}

################################################################################
# MH-algorithm

LNA_MH <- function(x_0, obs, dt, n_iter, initial, V){
  
  theta_mat <- matrix(0, n_iter, 2)
  y_mat <- matrix(0, n_iter, length(obs))
  theta_curr <- log(initial)
  curr_prior <- logPrior(theta_curr)
  theta_mat[1, ] <- theta_curr
  num_accept <- 0
  
  res <- LNA_FF(x_0, initial, dt, obs)
  curr_val <- res[[1]]
  y_curr <- res[[2]]
  y_mat[1, ] <- y_curr 
  
  for (i in 2:n_iter) {
    theta_prop <- mvrnorm(1, theta_curr, V)
    prop_prior <- logPrior(theta_prop)
    
    res <- LNA_FF(x_0, exp(theta_prop), dt, obs)
    prop_val <- res[[1]]
    y_prop <- res[[2]]
    
    log_accprob <- prop_prior - curr_prior +
      prop_val - curr_val
    u <- runif(1)
    
    if (log(u) < log_accprob) {
      theta_curr <- theta_prop
      y_curr <- y_prop
      curr_val <- prop_val
      curr_prior <- prop_prior
      num_accept <- num_accept + 1
    }
    theta_mat[i, ] <- theta_curr
    y_mat[i, ] <- y_curr
  }
  print(num_accept / (n_iter - 1))
  return(list(theta_mat, y_mat))
}

################################################################################
# Plots MH schemes for this system

plot_MH <- function(MH) {
  # Prints the expected values of theta
  print(colMeans(MH))
  
  par(cex.lab = 1.5, cex.axis = 1.3, mfrow = c(2, 2))
  
  plot(ts(MH[, 1]), ylab = "Beta", xlab = "Iteration")
  hist(MH[, 1], 30,
       xlab = "Beta", ylab = "Density",
       main = "", freq = FALSE
  )
  box()
  
  plot(ts(MH[, 2]), ylab = "Gamma", xlab = "Iteration")
  hist(MH[, 2], 30,
       xlab = "Gamma", ylab = "Density",
       main = "", freq = FALSE
  )
  box()
  
  par(cex.lab = 1, cex.axis = 1, mfrow = c(1, 1))
}

################################################################################

run_LNA <- function(x_0, X_t, dt, n_iter, theta_guess, V){
  
  start_time <- Sys.time()
  MH <- LNA_MH(x_0, X_t[, 2], dt, n_iter, theta_guess, V)
  end_time <- Sys.time()
  runtime <- as.numeric(end_time - start_time, units = "secs")
  
  theta_mat <- exp(MH[[1]])
  S_mat <- MH[[2]]
  S_med <- colMedians(S_mat)
  
  # Thins trace plots if needed
  if(n_iter >= 10000){
    thin <- round(seq(1, n_iter, length.out = 5000))
  }
  else{
    thin <- seq(1, n_iter)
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
# MH runs
x_0 <- c(242, 8)
theta <- c(0.6, 0.25)
dt <- 0.1
Total <- 20
set.seed(1)

X <- SDE_sim(x_0, theta, dt, Total)

MH1 <- run_LNA(x_0, X, dt, 1000, c(0.4, 0.4), diag(0.01, 2))

theta_guess <- colMeans(MH1[[1]])
V <- 2.38^2 / 2 * var(log(MH1[[1]]))


LNA <- run_LNA(x_0, X, dt, 500000, theta_guess, V)

# Results:
# [1] 0.3160246
# [1] "95% CI Beta: (0.468174569588198 0.77470017489649)"
# [1] "95% CI Gamma: (0.222706886239963 0.306078288705976)"
# [1] "RMSE:  2.12205730421894"
# [1] "Runtime  550.334195137024"
# beta    gamma 
# 64198.98 61085.81 
# beta    gamma 
# 116.6545 110.9977
