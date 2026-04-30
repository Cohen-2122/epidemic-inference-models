# Requires functions from other files

install.packages("outbreaks")
library(outbreaks)

data(influenza_england_1978_school)
?influenza_england_1978_school

x_0 <- c(760, 3)
dt <- 1
obs <- influenza_england_1978_school$in_bed
plot(ts(obs), type = 'o', ylab = " ")


theta_guess <- c(0.5, 0.5)
U <- diag(0.1, 2)
V <- 10
S_guess <- seq(760, 0, length.out = 14)
X_guess <- matrix(0, 14, 2)
X_guess[, 1] <- S_guess; X_guess[, 2] <- obs

# Pilot run
set.seed(1)
Pilot <- LNA_MH(x_0, obs, dt, 100000, theta_guess, U)
theta_guess <- colMeans(exp(Pilot[[1]]))
U <- 2.38^2 / 2 * var(Pilot[[1]])
X_guess[, 1] <- colMedians(Pilot[[2]])

# LNA
set.seed(1)
LNA <- LNA_MH(x_0, obs, dt, 1000000, theta_guess, U)
theta_mat1 <- exp(LNA[[1]])
S_mat1 <- LNA[[2]]
S_med1 <- colMedians(S_mat1)

# Gibbs
set.seed(1)
Gibbs <- Gibbs_sampler(X_guess, theta_guess, dt, U, V, 1000000)
burn_in <- seq(1, 0.3*1000000)
theta_mat2 <- Gibbs[[1]][-burn_in, ]
S_mat2 <- Gibbs[[2]]
S_med2 <- colMedians(S_mat2)

# Plots trace plots
thin1 <- round(seq(1, 1000000, length.out = 5000))
thin2 <- round(seq(1, nrow(theta_mat2), length.out = 5000))
par(cex.lab = 1.5, cex.axis = 1.3, mfrow = c(2, 1))
plot(ts(theta_mat1[thin1, 1]), ylab = "Beta")
plot(ts(theta_mat1[thin1, 2]), ylab = "Gamma")
plot(ts(theta_mat2[thin2, 1]), ylab = "Beta")
plot(ts(theta_mat2[thin2, 2]), ylab = "Gamma")

# Plots the posterior densities
hist(theta_mat1[, 1], 30, xlab = "Beta", ylab = "Density", 
     main = "", freq = FALSE); box()
hist(theta_mat1[, 2], 30, xlab = "Gamma", ylab = "Density", 
     main = "", freq = FALSE); box()
hist(theta_mat2[, 1], 30, xlab = "Beta", ylab = "Density", 
     main = "", freq = FALSE); box()
hist(theta_mat2[, 2], 30, xlab = "Gamma", ylab = "Density", 
     main = "", freq = FALSE); box()
par(cex.lab = 1, cex.axis = 1, mfrow = c(1, 1))

# Prints 95% CI and 
print(paste0("LNA: 95% CI Beta: (",
             paste(quantile(theta_mat1[, 1], c(0.025, 0.975)), collapse = " "),
             ")"))
print(paste0("LNA: 95% CI Gamma: (",
             paste(quantile(theta_mat1[, 2], c(0.025, 0.975)), collapse = " "),
             ")"))
print(paste0("Gibbs: 95% CI Beta: (",
             paste(quantile(theta_mat2[, 1], c(0.025, 0.975)), collapse = " "),
             ")"))
print(paste0("Gibbs: 95% CI Gamma: (",
             paste(quantile(theta_mat2[, 2], c(0.025, 0.975)), collapse = " "),
             ")"))

S_df <- tibble(
  Time = seq(0, (nrow(X_guess) - 1)*dt, dt),
  S_medL = S_med1,
  S_medG = S_med2,
  S_uqL = apply(S_mat1, 2, quantile, 0.975),
  S_lqL = apply(S_mat1, 2, quantile, 0.025),
  S_uqG = apply(S_mat2, 2, quantile, 0.975),
  S_lqG = apply(S_mat2, 2, quantile, 0.025)
)

ggplot(S_df, aes(x = Time)) +
  geom_ribbon(aes(ymin = S_lqL, ymax = S_uqL),
              fill = "blue", alpha = 0.2) +
  geom_line(aes(y = S_medL, color = "LNA"), size = 1) +
  
  geom_ribbon(aes(ymin = S_lqG, ymax = S_uqG),
              fill = "red", alpha = 0.2) +
  geom_line(aes(y = S_medG, color = "Gibbs"), size = 1) +
  scale_colour_manual(values = c("LNA" = "blue", "Gibbs" = "red")) +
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

chain1 <- mcmc(theta_mat1)
colnames(chain1) <- c("beta", "gamma")
chain2 <- mcmc(theta_mat2)
colnames(chain2) <- c("beta", "gamma")
ess1 <- effectiveSize(chain1)
print(ess1)
ess2 <- effectiveSize(chain2)
print(ess2)

# Results
# "LNA: 95% CI Beta: (1.53708589294137 1.86031879887689)"
# "LNA: 95% CI Gamma: (0.453748471015229 0.52480629529185)"
# "Gibbs: 95% CI Beta: (1.75208381156896 2.07154805922139)"
# "Gibbs: 95% CI Gamma: (0.465120000414203 0.535954890693357)"
# LNA
# beta    gamma 
# 137451.7 131766.7
# Gibbs
# beta    gamma 
# 14297.42 68987.19 

