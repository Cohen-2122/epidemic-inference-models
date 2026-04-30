# Takes initial conditions:
# x_0 = (initial number of susceptibles, initial number of infectious)'
# theta = (infection rate, removal rate)'
# delta_t = frequency of model updates
# Total = total length of model
#
# We then use a deterministic model and numerical methods to
# simulate the epidemic over a given time T, with sub-intervals delta_t.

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
# Example simulation setup and execution

x_0 <- c(242, 8)
theta <- c(0.6, 0.25)
dt <- 0.025
Total <- 40

epi <- eulerSIR(x_0, theta, dt, Total)
plot_SIR(epi, list(x_0, dt, Total))

R_0 <- (theta[1]/theta[2])
