# Requires function to be loaded from Gibbs and LNA

# Initial conditions for epidemic
x_0 <- c(248, 2)
theta <- c(0.4, 0.25)
dt <- 0.025
Total <- 30

set.seed(2)    # Seed used in paper

# Creates and plots epi
X <- SDE_sim(x_0, theta, dt, Total)  # dt = 0.025
X1 <- X[seq(1, nrow(X), by = 4), ]  # dt = 0.1
X2 <- X1[seq(1, nrow(X1), by = 10), ] # dt = 1

plot(ts(X, frequency = 1 / dt), type = "l", main = "")
plot(ts(X1, frequency = 1 / 0.1), type = "l", main = "")
plot(ts(X2, frequency = 1 / 1), type = "l", main = "")

# dt = 0.025

# Pilot run
set.seed(1)
MH1 <- run_LNA(x_0, X, dt, 1000, c(0.4, 0.4), diag(0.01, 2))
theta_guess <- colMeans(MH1[[1]])
S_guess <- colMedians(MH1[[2]])
V <- 2.38^2 / 2 * var(log(MH1[[1]]))
# Gibbs run
set.seed(1)
Gibbs <- run_Gibbs(X, S_guess, theta_guess, dt, diag(1e-3, 2), 1, 100000)
# LNA run
set.seed(1)
LNA <- run_LNA(x_0, X, dt, 100000, theta_guess, V)

# dt = 0.1

# Pilot run
set.seed(1)
MH1 <- run_LNA(x_0, X1, 0.1, 1000, c(0.4, 0.4), diag(0.01, 2))
theta_guess <- colMeans(MH1[[1]])
S_guess <- colMedians(MH1[[2]])
V <- 2.38^2 / 2 * var(log(MH1[[1]]))
# Gibbs run
set.seed(1)
Gibbs <- run_Gibbs(X1, S_guess, theta_guess, 0.1, diag(1e-3, 2), 1, 100000)
# LNA run
set.seed(1)
LNA <- run_LNA(x_0, X1, 0.1, 100000, theta_guess, V)

# dt = 1

# Pilot run
set.seed(1)
MH1 <- run_LNA(x_0, X2, 1, 1000, c(0.4, 0.4), diag(0.01, 2))
theta_guess <- colMeans(MH1[[1]])
S_guess <- colMedians(MH1[[2]])
V <- 2.38^2 / 2 * var(log(MH1[[1]]))
# Gibbs run
set.seed(1)
Gibbs <- run_Gibbs(X2, S_guess, theta_guess, 1, diag(1e-3, 2), 1, 100000)
# LNA run
set.seed(1)
LNA <- run_LNA(x_0, X2, 1, 100000, theta_guess, V)


# Results:

# dt = 0.025

# Gibbs
# [1] "95% CI Beta: (0.361981641421278 0.463493146968192)"
# [1] "95% CI Gamma: (0.213453628032999 0.278150745685512)"
# [1] "RMSE:  8.48956153853629"
# [1] "Runtime  1422.87803697586"
# beta    gamma 
# 759.8973 608.4795 
# beta     gamma 
# 0.5340565 0.4276399 
# LNA
# [1] 0.3491635
# [1] "95% CI Beta: (0.349665435763919 0.47715356442134)"
# [1] "95% CI Gamma: (0.208071560628614 0.276533515750284)"
# [1] "RMSE:  8.91066060913189"
# [1] "Runtime  367.372027873993"
# beta    gamma 
# 13037.92 14009.14 
# beta    gamma 
# 35.48968 38.13339 

# dt = 0.1

# Gibbs
# [1] "95% CI Beta: (0.413596485858624 0.546576735686933)"
# [1] "95% CI Gamma: (0.243380074488868 0.324055834484309)"
# [1] "RMSE:  3.7965261246622"
# [1] "Runtime  377.714004039764"
# beta    gamma 
# 1659.340 1588.338 
# beta    gamma 
# 4.393113 4.205133 
# LNA
# [1] 0.3352234
# [1] "95% CI Beta: (0.366458408423945 0.588406513754394)"
# [1] "95% CI Gamma: (0.225265362913593 0.326283943758416)"
# [1] "RMSE:  2.34499859841919"
# [1] "Runtime  95.0741581916809"
# beta    gamma 
# 13511.10 12918.94 
# beta    gamma 
# 142.1112 135.8828 

# dt = 1

# Gibbs
# [1] "95% CI Beta: (0.39463085249216 0.738541405521269)"
# [1] "95% CI Gamma: (0.238998390065557 0.375268920905776)"
# [1] "RMSE:  9.05439876583545"
# [1] "Runtime  43.5382649898529"
# beta    gamma 
# 107.5298 271.9516 
# beta    gamma 
# 2.469777 6.246266 
# LNA
# [1] 0.3237332
# [1] "95% CI Beta: (0.331940512460919 0.701868459350853)"
# [1] "95% CI Gamma: (0.213032218637612 0.365417008206657)"
# [1] "RMSE:  4.34172555497281"
# [1] "Runtime  13.3848938941956"
# beta    gamma 
# 13745.50 13369.26 
# beta     gamma 
# 1026.9413  998.8318





# ts(X[, 2], frequency = 1 / dt)
# 
# df <- rbind(cbind(seq(0, Total, 0.025), X[, 2], 0.025), 
#             cbind(seq(0, Total, 0.1), X1[, 2], 0.1), 
#             cbind(seq(0, Total, 1), X2[, 2], 1))
# colnames(df) <- c("Time", "I", "dt")
# 
# ggplot(df, aes(x = Time, y = I)) +
#   geom_line() +
#   facet_wrap(~ dt, ncol = 1) +
#   labs(x = "Time", y = " Infected population") +
#   theme_minimal() +
#   theme(legend.position = c(0.85, 0.85),
#         legend.background = element_rect(fill = "white", linewidth = 0.3),
#         panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
#         panel.grid = element_blank(),
#         legend.text = element_text(size = 14),
#         axis.title.x = element_text(size = 16),
#         axis.title.y = element_text(size = 16),
#         axis.text.x  = element_text(size = 14),
#         axis.text.y  = element_text(size = 14),
#         strip.text = element_blank())

