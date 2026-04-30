library(patchwork)
library(parallel)
library(ggplot2)
library("tidyverse")

################################################################################
# Deterministic model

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
# Simulated data (Additive Gaussian noise)
# Can change the data (Y_t) here

simulate_data <- function() {
  x_0 <- c(242, 8)
  theta <- c(0.6, 0.25)
  dt <- 1
  L <- 40
  Add_Noise <- 0.02

  I_t <- eulerSIR(x_0, theta, dt, L)[, 2]
  Y_t <- rnorm(length(I_t), mean = I_t, sd = Add_Noise)
  plot(seq(0, L, dt), Y_t, pch = 4, xlab = 'Time', ylab = '',
                           cex = 1.7, cex.lab = 1.5)

  return(list(Y_t, list(x_0, dt, L)))
}
################################################################################
# log probability calculations

library("MASS")

logPrior <- function(rho) {
  return(sum(dnorm(rho, log = TRUE)))
}

logPost <- function(rho, Y_t, sim_set) {
  x_0 <- sim_set[[1]]
  dt <- sim_set[[2]]
  L <- sim_set[[3]]

  theta <- exp(rho)
  I_t <- eulerSIR(x_0, theta[-3], dt, L)[, 2]
  Ll <- sum(dnorm(Y_t, mean = I_t, sd = theta[3], log = TRUE))

  return(Ll)
}

################################################################################
# Metropolis-Hastings

MH_epi <- function(data, N, initial, V) {
  # data = [Y_t, [x_0, dt, L]]
  
  # Stores the epidemic data
  Y_t <- data[[1]]
  # Stores information (x_0, dt, L)
  sim_config <- data[[2]]

  psi_mat <- matrix(0, N, 3)
  psi_vec <- log(initial)
  psi_mat[1, ] <- psi_vec
  num_accept <- 0

  for (i in 2:N) {
    proposed <- mvrnorm(1, psi_vec, V)
    log_prob <- logPrior(proposed) - logPrior(psi_vec) +
      logPost(proposed, Y_t, sim_config) - logPost(psi_vec, Y_t, sim_config)
    u <- runif(1)

    if (log(u) < log_prob) {
      psi_vec <- proposed
      num_accept <- num_accept + 1
    }
    psi_mat[i, ] <- psi_vec
  }
  print(num_accept / (N - 1))
  return(psi_mat)
}

################################################################################
# Function to run and plot MH

run_epiMH <- function(data, N, initial, V) {
  log_epi <- MH_epi(data, N, initial, V)

  # Creates a burn in period
  burn_in <- ceiling(0.2 * N)
  epi_main <- exp(log_epi[burn_in:N, ])

  # Prints the expected values of theta
  print(colMeans(epi_main))

  par(cex.lab = 1.5, cex.axis = 1.3, mfrow = c(3, 2))

  plot(ts(epi_main[, 1]), ylab = "Beta", xlab = "Iteration")
  hist(epi_main[, 1], 30, xlab = "Beta", ylab = "Density", 
       main = "", freq = FALSE)
  box()
  
  plot(ts(epi_main[, 2]), ylab = "Gamma", xlab = "Iteration")
  hist(epi_main[, 2], 30, xlab = "Gamma", ylab = "Density", 
       main = "", freq = FALSE)
  box()

  plot(ts(epi_main[, 3]), ylab = "Sigma", xlab = "Iteration")
  hist(epi_main[, 3], 30, xlab = "Sigma", ylab = "Density", 
       main = "", freq = FALSE)
  box()
  
  par(cex.lab = 1, cex.axis = 1, mfrow = c(1, 1))
  return(log_epi)
}

################################################################################
# Additive Gaussian noise Y_t ~ N (I_t, sigma^2)

Add_GaussianNoise <- function(x_0, theta, Noise, dt, Length) {
  I_t <- eulerSIR(x_0, theta, dt, Length)[, 2]
  Noisy_data <- rnorm(length(I_t), mean = I_t, sd = Noise)
  
  return(Noisy_data)
}

################################################################################
# Monte Carlo predictive function

predictive_epi <- function(data, logMH, CI = 0.95){
  
  Y_t <- data[[1]]
  x_0 <- data[[2]][[1]]
  dt <- data[[2]][[2]]
  L <- data[[2]][[3]]
  N <- dim(logMH)[1]
  alpha <- (1 - CI) / 2
  
  # Creates a burn in period
  BI <- ceiling(0.2 * N)
  MH <- exp(logMH[BI:N, ])
  
  sims_list <- apply(MH, 1, function(x){
    Add_GaussianNoise(x_0, x[-3], x[3], dt, L)
  })
  
  I_df <- tibble(
    Time = seq(0, L, dt),
    Y_t = Y_t,
    I_mean = rowMeans(sims_list),
    I_uq = apply(sims_list, 1, quantile, 1 - alpha),
    I_lq = apply(sims_list, 1, quantile, alpha)
  )
  
  ggplot(I_df, aes(x = Time)) +
    geom_ribbon(aes(ymin = I_lq, ymax = I_uq), fill = 'grey', alpha = 0.25) +
    geom_line(aes(y = I_mean), linewidth = 1.1) +
    geom_point(aes(y = Y_t), colour = "red", shape = 4, size = 1.8) +
    labs(
      x = "Time",
      y = "",
    ) +
    theme_minimal() +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
          panel.grid = element_blank(),
          legend.text = element_text(size = 14),
          axis.title.x = element_text(size = 16),
          axis.title.y = element_text(size = 16),
          axis.text.x  = element_text(size = 14),
          axis.text.y  = element_text(size = 14))
}

################################################################################

epi <- simulate_data()

# We first start with a guess for our tuning matrix
N <- 10000
sv <- c(0.1, 0.1, 0.1)
V_guess <- diag(sv)^2 / 10

log_epi1 <- run_epiMH(epi, N, sv, V_guess)

# We then use our model to make improvements to the tuning matrix
burn_in <- ceiling(0.2 * N)
V <- 2.38^2 / 3 * var(log_epi1[burn_in:N, ])

log_epi2 <- run_epiMH(epi, N, sv, V)

# The second model should have improved mixing (ideally between 0.2-0.4)

# Predictive graph
predictive_epi(epi, log_epi2, CI = 0.95)
