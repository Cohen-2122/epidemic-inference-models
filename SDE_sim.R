
# More efficient, done using scalars
SDE_sim <- function(x_0, theta, dt, L){
  N <- sum(x_0)
  n <- as.integer(L / dt)
  x <- matrix(0, n + 1, 2)
  x[1, ] <- x_0
  
  for (t in seq_len(n)){
    h1 <- theta[1] * prod(x[t, ])/N
    h2 <- theta[2]*x[t, 2]
    
    new_infected <- h1*dt + sqrt(h1)*rnorm(1, 0, sqrt(dt))
    recovered_infected <- h2*dt + sqrt(h2)*rnorm(1, 0, sqrt(dt))
    
    x[t+1, 1] <- x[t, 1] - new_infected
    x[t+1, 2] <- x[t, 2] + new_infected - recovered_infected
    
    # Clamp to bounds
    x[t + 1, 1] <- max(x[t + 1, 1], 0)
    x[t + 1, 2] <- max(x[t + 1, 2], 0)
  }
  return(x)
}

# Done using diffusion matrix 
SDE_simMat <- function(x_0, theta, dt, L){
  N <- sum(x_0)
  n <- as.integer(L / dt)
  x <- matrix(0, n + 1, 2)
  x[1, ] <- x_0
  
  for (t in seq_len(n)){
    h1 <- theta[1] * prod(x[t, ])/N
    h2 <- theta[2]*x[t, 2]
    
    alpha <- c(-h1, h1-h2)
    var_mat <- matrix(c(-sqrt(h1), sqrt(h1), 0, -sqrt(h2)), 2)
    dW <- rnorm(2, 0, sqrt(dt))
    
    x[t+1, ] <- x[t, ] + alpha*dt + var_mat%*%dW
    
    # Clamp to bounds
    x[t + 1, 1] <- max(x[t + 1, 1], 0)
    x[t + 1, 2] <- max(x[t + 1, 2], 0)
  }
  return(x)
}

################################################################################
# Function for solving the deterministic SIR model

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
# Function for tidying and plotting density data

library(ggplot2)
library("tidyverse")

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
# simulation

library(expm)

x_0 <- c(242, 8)
theta <- c(0.6, 0.25)
dt <- 0.1
Total <- 40

epi <- eulerSIR(x_0, theta, dt, Total)
plot_SIR(epi, list(x_0, dt, Total))

set.seed(1)
epi <- SDE_sim(x_0, theta, dt, Total)
plot_SIR(epi/250, list(x_0, dt, Total))

plot(ts(epi, frequency = 1/dt), type = 'l')

plot_SIR(epi/250, list(x_0, dt, Total))

set.seed(2)
epi <- SDE_simMat(x_0, theta, dt, Total)
plot(ts(epi, frequency = 1/dt), type = 'l')
