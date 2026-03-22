# ==============================================================================
# Title: Mathematical Optimization for Pollution Control (LP Framework)
# Author: R implementation of the Saha & Chatterjee (2026) Methodology
# Purpose: FINAL ENHANCED Implementation with Performance Diagnostics
# ==============================================================================

# Load necessary libraries
if (!require("lpSolve")) install.packages("lpSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("reshape2")) install.packages("reshape2")
if (!require("dplyr")) install.packages("dplyr")
if (!require("tidyr")) install.packages("tidyr")
if (!require("viridis")) install.packages("viridis")

library(lpSolve)
library(ggplot2)
library(reshape2)
library(dplyr)
library(tidyr)
library(viridis)

# ------------------------------------------------------------------------------
# 2. Motivating Dataset: R airquality Data
# ------------------------------------------------------------------------------
data("airquality")
# Pre-processing: Removing NA values as per typical statistical modeling
aq_clean <- na.omit(airquality)
n <- nrow(aq_clean)

# Define variables
# Y: Ozone
# X: Intercept, Solar.R, Wind, Temp
y <- aq_clean$Ozone
X <- as.matrix(cbind(1, aq_clean[, c("Solar.R", "Wind", "Temp")]))
p <- ncol(X)

# ------------------------------------------------------------------------------
# 3. Detailed Methodology: Operations Research Approach
# ------------------------------------------------------------------------------

#' Solve Quantile Regression using Linear Programming (Section 3.2)
#' @param X Design matrix (n x p)
#' @param y Response vector (n x 1)
#' @param tau Quantile of interest (0 < tau < 1)
#' @param return_full If TRUE, returns the full lp object for dual analysis
solve_qr_lp <- function(X, y, tau, return_full = FALSE) {
  n <- nrow(X)
  p <- ncol(X)
  
  # Decision Variable Vector z = [beta+, beta-, u+, u-]
  # 3.2.2 Matrix Notation: Cost Vector c
  c_vec <- c(rep(0, 2 * p), rep(tau, n), rep(1 - tau, n))
  
  # 3.2.2 Constraint Matrix A: [X, -X, I, -I]
  I_n <- diag(n)
  A_mat <- cbind(X, -X, I_n, -I_n)
  
  # Directions and RHS (b)
  const_dir <- rep("=", n)
  b_vec <- y
  
  # Solve using lpSolve
  lp_sol <- lp("min", c_vec, A_mat, const_dir, b_vec, compute.sens = TRUE)
  
  if(return_full) return(lp_sol)
  
  # Extract Beta: beta = beta+ - beta-
  beta_plus <- lp_sol$solution[1:p]
  beta_minus <- lp_sol$solution[(p + 1):(2 * p)]
  beta_final <- beta_plus - beta_minus
  
  names(beta_final) <- c("Intercept", "Solar.R", "Wind", "Temp")
  return(beta_final)
}

# ------------------------------------------------------------------------------
# 4 & 5. Results and Comparative Analysis
# ------------------------------------------------------------------------------

# --- TABLE 1: Comprehensive Quantile Coefficients ---
tau_grid <- seq(0.1, 0.9, by = 0.1)
tau_grid <- c(tau_grid, 0.95) 

grid_results_list <- lapply(tau_grid, function(t) {
  sol <- solve_qr_lp(X, y, t, return_full = TRUE)
  beta_p <- sol$solution[1:p]
  beta_m <- sol$solution[(p + 1):(2 * p)]
  beta_f <- beta_p - beta_m
  # Explicitly named vector to prevent data.frame conversion issues
  data.frame(
    tau = as.numeric(t), 
    Intercept = beta_f[1], 
    Solar = beta_f[2], 
    Wind = beta_f[3], 
    Temp = beta_f[4], 
    obj_val = as.numeric(sol$objval)
  )
})

grid_df <- do.call(rbind, grid_results_list)
cat("\nTable 1: LP-Derived Quantile Regression Coefficients & Objective Loss\n")
print(round(grid_df, 4))

# --- TABLE 2: Methodological Comparison (OLS vs LP-95) ---
ols_model <- lm(Ozone ~ Solar.R + Wind + Temp, data = aq_clean)
beta_ols <- coef(ols_model)
beta_95 <- solve_qr_lp(X, y, 0.95)

comparison_df <- data.frame(
  Predictor = c("Intercept", "Solar.R", "Wind", "Temp"),
  OLS_Mean = as.numeric(beta_ols),
  LP_95th_Quantile = as.numeric(beta_95)
) %>%
  mutate(
    Absolute_Diff = LP_95th_Quantile - OLS_Mean,
    Scaling_Factor = LP_95th_Quantile / OLS_Mean
  )

cat("\nTable 2: Methodological Comparison - OLS (Mean) vs LP (95th Quantile)\n")
comparison_df_rounded <- comparison_df
comparison_df_rounded[, -1] <- round(comparison_df[, -1], 4)
print(comparison_df_rounded)

# --- TABLE 3: LP-Quantile (Median) vs OLS (Mean) ---
beta_50 <- solve_qr_lp(X, y, 0.5)
comparison_table_3 <- rbind(
  OLS_Mean = beta_ols,
  LP_Median = beta_50
)
cat("\nTable 3: Robustness Check - OLS Mean vs LP Median\n")
print(round(comparison_table_3, 4))

# --- TABLE 4: Impact Sensitivity (Quantile vs Median) ---
impact_sensitivity <- ((beta_95 / beta_50) - 1) * 100
names(impact_sensitivity) <- c("Intercept", "Solar.R", "Wind", "Temp")
cat("\nTable 4: Predictor Sensitivity (%) at Extreme (tau=0.95) vs Median (tau=0.50)\n")
print(round(impact_sensitivity, 2))

# --- TABLE 5: Impact Sensitivity (Quantile vs OLS Mean) ---
impact_sensitivity_ols <- ((beta_95 / beta_ols) - 1) * 100
names(impact_sensitivity_ols) <- c("Intercept", "Solar.R", "Wind", "Temp")
cat("\nTable 5: Predictor Sensitivity (%) at Extreme (tau=0.95) vs OLS Mean\n")
print(round(impact_sensitivity_ols, 2))

# --- TABLE 6: Bootstrapped Confidence Intervals (LP-90 vs OLS) ---
set.seed(2026)
boot_reps <- 100

# Bootstrapping for LP 90th Quantile
boot_results_lp <- replicate(boot_reps, {
  idx <- sample(1:n, replace = TRUE)
  solve_qr_lp(X[idx, ], y[idx], 0.9)
})

# Bootstrapping for OLS Mean
boot_results_ols <- replicate(boot_reps, {
  idx <- sample(1:n, replace = TRUE)
  # Corrected OLS indexing for bootstrap
  df_boot <- aq_clean[idx,]
  coef(lm(Ozone ~ Solar.R + Wind + Temp, data = df_boot))
})

ci_90_lp <- apply(boot_results_lp, 1, quantile, probs = c(0.025, 0.975))
ci_ols <- apply(boot_results_ols, 1, quantile, probs = c(0.025, 0.975))

cat("\nTable 6a: 95% Bootstrapped Confidence Intervals for Extreme Quantile (tau=0.90)\n")
print(round(t(ci_90_lp), 4))

cat("\nTable 6b: 95% Bootstrapped Confidence Intervals for OLS Mean\n")
rownames(ci_ols) <- c("2.5%", "97.5%")
colnames(ci_ols) <- c("Intercept", "Solar.R", "Wind", "Temp")
print(round(t(ci_ols), 4))

# --- TABLE 7: OLS vs LP-95 Prediction Gap (Extreme Events) ---
plot_data <- aq_clean
plot_data$Pred_95 <- X %*% beta_95
plot_data$Pred_OLS <- predict(ols_model)

top_10_pollution <- plot_data %>% 
  arrange(desc(Ozone)) %>% 
  head(round(n * 0.1)) %>%
  summarise(
    Avg_Observed = mean(Ozone),
    Avg_OLS_Prediction = mean(Pred_OLS),
    Avg_LP95_Prediction = mean(Pred_95),
    OLS_Underestimate_ppb = mean(Ozone - Pred_OLS),
    LP95_Coverage_ppb = mean(Ozone - Pred_95)
  )

cat("\nTable 7: OLS vs LP-95 Prediction Gap Analysis (Top 10% Pollution Days)\n")
print(round(top_10_pollution, 2))

# --- TABLE 8: Shadow Price Analysis (OR Sensitivity) ---
lp_95_full <- solve_qr_lp(X, y, 0.95, return_full = TRUE)
shadow_prices <- lp_95_full$duals[1:n]
extreme_influence_days <- aq_clean[order(abs(shadow_prices), decreasing = TRUE), ]
top_influence <- head(extreme_influence_days, 5)

cat("\nTable 8: Top 5 High-Influence Days identified via LP Shadow Prices (tau=0.95)\n")
cat("These observations act as the 'active constraints' in the optimization surface.\n")
print(top_influence)

# --- TABLE 9: Residual Asymmetry Verification ---
calculate_asymmetry <- function(res) {
  pos <- sum(res > 0)
  neg <- sum(res < 0)
  return(pos / (pos + neg))
}

res_ols <- resid(ols_model)
res_50 <- y - (X %*% beta_50)
res_95 <- y - (X %*% beta_95)

asymmetry_df <- data.frame(
  Method = c("OLS (Mean)", "LP (Median)", "LP (95th Quantile)"),
  Expected_Positive_Ratio = c(0.5, 0.5, 0.05),
  Observed_Positive_Ratio = c(calculate_asymmetry(res_ols), 
                              calculate_asymmetry(res_50), 
                              calculate_asymmetry(res_95))
)

cat("\nTable 9: Residual Asymmetry Verification (Real-world Data)\n")
print(round(asymmetry_df[,2:3], 4))

# --- FIXED TABLE 10: Performance & Optimization Diagnostics ---
perf_grid <- lapply(c(0.1, 0.5, 0.9, 0.95), function(t) {
  start_time <- Sys.time()
  sol <- solve_qr_lp(X, y, t, return_full = TRUE)
  end_time <- Sys.time()
  
  # Ensure iterations is handled correctly even if null or zero-length
  iters <- if(is.null(sol$iter) || length(sol$iter) == 0) 0 else as.numeric(sol$iter)[1]
  
  data.frame(
    tau = as.numeric(t),
    Status = as.character(ifelse(sol$status == 0, "Optimal", "Error")),
    Objective = as.numeric(sol$objval),
    Iterations = iters,
    Time_ms = as.numeric(difftime(end_time, start_time, units = "secs")) * 1000
  )
})
perf_df <- do.call(rbind, perf_grid)
cat("\nTable 10: Performance Diagnostics\n")
print(perf_df)


# ------------------------------------------------------------------------------
# INDIVIDUAL PLOTS
# ------------------------------------------------------------------------------

# --- PLOT 1: Quantile Process Plots ---
melted_process <- melt(grid_df[, 1:5], id.vars = "tau")
p1 <- ggplot(melted_process, aes(x = tau, y = value, color = variable)) +
  geom_line(linewidth = 1) +
  geom_point() +
  facet_wrap(~variable, scales = "free_y") +
  theme_minimal() +
  labs(title = "Quantile Process Plots",
       subtitle = "Visualizing coefficient evolution across the pollution spectrum",
       x = "Quantile (tau)", y = "Coefficient Value") +
  theme(legend.position = "none")
print(p1)

# --- PLOT 2: Predicted Ozone vs Observed (Conditional on Temp) ---
plot_data <- aq_clean
plot_data$Pred_OLS <- X %*% beta_ols
plot_data$Pred_50  <- X %*% beta_50
plot_data$Pred_95  <- X %*% beta_95

p2 <- ggplot(plot_data, aes(x = Temp, y = Ozone)) +
  geom_point(alpha = 0.4) +
  geom_line(aes(y = Pred_OLS, color = "Mean Path (OLS)"), linewidth = 1) +
  geom_line(aes(y = Pred_50, color = "Median Path (LP)"), linewidth = 1, linetype = "dotdash") +
  geom_line(aes(y = Pred_95, color = "Extreme 95th Path (LP)"), linewidth = 1, linetype = "dashed") +
  scale_color_manual(values = c("Mean Path (OLS)" = "black", "Median Path (LP)" = "darkblue", "Extreme 95th Path (LP)" = "red")) +
  labs(title = "Pollution Threshold Forecasting", x = "Temperature (°F)", y = "Ozone (ppb)") +
  theme_minimal() + theme(legend.position = "bottom")
print(p2)

# --- PLOT 3: COMPARATIVE OBJECTIVE ANALYSIS ---
grid_df_obj <- grid_df
# Use which.min and abs() to handle floating point precision for tau = 0.5
median_idx <- which.min(abs(grid_df_obj$tau - 0.5))
grid_df_obj$Rel_LP_Loss <- grid_df_obj$obj_val / grid_df_obj$obj_val[median_idx]

p3 <- ggplot(grid_df_obj, aes(x = tau)) +
  geom_line(aes(y = Rel_LP_Loss, color = "LP Pinball Loss (Normalized)"), linewidth = 1.2) +
  geom_hline(aes(yintercept = 1, color = "OLS Squared Loss (Reference)"), linetype = "dashed", linewidth = 1) +
  scale_color_manual(values = c("LP Pinball Loss (Normalized)" = "purple", "OLS Squared Loss (Reference)" = "black")) +
  labs(title = "Methodological Loss Comparison",
       subtitle = "Comparing LP Optimization 'Work' across quantiles vs static OLS Mean",
       x = "Quantile (tau)", y = "Relative Objective Cost") +
  theme_minimal() +
  theme(legend.position = "bottom")
print(p3)

# --- PLOT 4: METHODOLOGICAL INFLUENCE COMPARISON (SHADOW PRICE SURFACE) ---
dual_list <- lapply(seq(0.1, 0.9, by = 0.2), function(t) {
  sol <- solve_qr_lp(X, y, t, return_full = TRUE)
  s_prices <- abs(sol$duals[1:n])
  s_norm <- if(max(s_prices) > 0) s_prices/max(s_prices) else s_prices
  data.frame(id = 1:n, tau = paste0("LP tau=", t), shadow_price = s_norm)
})
dual_surface <- do.call(rbind, dual_list)

ols_inf_tile <- data.frame(
  id = 1:n, 
  tau = "OLS (Abs Resid)", 
  shadow_price = abs(res_ols)/max(abs(res_ols))
)

comp_surface <- rbind(ols_inf_tile, dual_surface)

p4 <- ggplot(comp_surface, aes(x = id, y = factor(tau), fill = shadow_price)) +
  geom_tile() +
  scale_fill_viridis(option = "magma", name = "Rel. Influence") +
  labs(title = "Influence Comparison - OLS vs. LP Dual Surface",
       subtitle = "Mapping the transition from OLS average residuals to LP boundary selection",
       x = "Observation Index (Time Sequence)", y = "Methodology / Target Quantile") +
  theme_minimal() +
  theme(axis.text.y = element_text(face = "bold"))
print(p4)

# --- PLOT 5: COMPARATIVE INTERACTION ANALYSIS ---
beta_10 <- solve_qr_lp(X, y, 0.1)
plot_data$Pred_10 <- X %*% beta_10

interaction_data <- plot_data %>%
  mutate(Wind_Level = ifelse(Wind > median(Wind), "High Wind", "Low Wind")) %>%
  select(Temp, Ozone, Wind_Level, Pred_OLS, Pred_10, Pred_50, Pred_95) %>%
  pivot_longer(cols = starts_with("Pred"), names_to = "Model", values_to = "Prediction") %>%
  mutate(Model = factor(Model, 
                        levels = c("Pred_OLS", "Pred_10", "Pred_50", "Pred_95"),
                        labels = c("OLS (Mean)", "10th (Low Risk)", "50th (Median)", "95th (Extreme Risk)")))

p5 <- ggplot(interaction_data, aes(x = Temp, y = Prediction, color = Wind_Level)) +
  geom_line(linewidth = 1.2) +
  facet_wrap(~Model, nrow = 2) +
  scale_color_manual(values = c("High Wind" = "blue", "Low Wind" = "red")) +
  labs(title = "Methodological Interaction Analysis (Temp x Wind)",
       subtitle = "Contrasting OLS Mean interaction against LP Quantile effects (Low to Extreme)",
       x = "Temperature (°F)", y = "Predicted Ozone (ppb)", color = "Wind Speed") +
  theme_minimal() +
  theme(legend.position = "bottom")
print(p5)

# --- PLOT 6: METHODOLOGICAL PARITY COMPARISON ---
parity_comp <- plot_data %>%
  select(Ozone, Pred_OLS, Pred_95) %>%
  pivot_longer(cols = c(Pred_OLS, Pred_95), names_to = "Method", values_to = "Predicted") %>%
  mutate(Method = factor(Method, 
                         levels = c("Pred_OLS", "Pred_95"),
                         labels = c("OLS (Conditional Mean)", "LP (95th Quantile Threshold)")))

p6 <- ggplot(parity_comp, aes(x = Ozone, y = Predicted, color = Method)) +
  geom_point(alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
  facet_wrap(~Method) +
  scale_color_manual(values = c("OLS (Conditional Mean)" = "gray40", "LP (95th Quantile Threshold)" = "red")) +
  labs(title = "Methodological Parity Comparison",
       subtitle = "OLS targets the center; LP targets the upper boundary",
       x = "Observed Ozone (ppb)", y = "Predicted Ozone (ppb)") +
  theme_minimal() +
  theme(legend.position = "none")
print(p6)

# --- PLOT 7: Q-Q COMPARISON ---
qq_data <- data.frame(
  Residual = c(res_ols, res_95),
  Method = rep(c("OLS (Mean-based)", "LP 95th (Quantile-based)"), each = n)
)

p7 <- ggplot(qq_data, aes(sample = Residual, color = Method)) +
  stat_qq() + 
  stat_qq_line() +
  facet_wrap(~Method, scales = "free") +
  scale_color_manual(values = c("OLS (Mean-based)" = "gray40", "LP 95th (Quantile-based)" = "red")) +
  labs(title = "Residual Q-Q Comparison",
       subtitle = "Visualizing departure from normality vs purposeful asymmetry",
       x = "Theoretical Quantiles", y = "Sample Quantiles") +
  theme_minimal() +
  theme(legend.position = "none")
print(p7)

# --- PLOT 8: REGRESSION SURFACE DENSITY ---
p8 <- ggplot(plot_data, aes(x = Temp, y = Ozone)) +
  stat_density_2d(aes(fill = after_stat(level)), geom = "polygon", alpha = 0.3) +
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  geom_smooth(method = "lm", aes(color = "OLS (Mean)"), se = FALSE, linetype = "solid", linewidth = 1.1) +
  geom_line(aes(y = Pred_95, color = "LP (95th Quantile)"), linetype = "dashed", linewidth = 1.1) +
  scale_color_manual(name = "Methodology", values = c("OLS (Mean)" = "black", "LP (95th Quantile)" = "red")) +
  labs(title = "Density-Overlay Methodology Comparison",
       subtitle = "OLS targets the dense center; LP targets the vulnerable boundary",
       x = "Temperature (°F)", y = "Ozone (ppb)") +
  theme_minimal()
print(p8)

# --- PLOT 9: THE PINBALL LOSS FUNCTION ---
u_range <- seq(-10, 10, length.out = 200)
pinball_01 <- ifelse(u_range >= 0, 0.1 * u_range, (0.1 - 1) * u_range)
pinball_05 <- ifelse(u_range >= 0, 0.5 * u_range, (0.5 - 1) * u_range)
pinball_95 <- ifelse(u_range >= 0, 0.95 * u_range, (0.95 - 1) * u_range)

loss_data <- data.frame(
  Residual = rep(u_range, 3),
  Loss = c(pinball_01, pinball_05, pinball_95),
  Quantile = rep(c("tau = 0.10 (Lower Extreme)", 
                   "tau = 0.50 (Symmetric)", 
                   "tau = 0.95 (Upper Extreme)"), each = 200)
)

p9 <- ggplot(loss_data, aes(x = Residual, y = Loss, color = Quantile)) +
  geom_line(linewidth = 1.2) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  scale_color_manual(values = c(
    "tau = 0.10 (Lower Extreme)" = "darkgreen",
    "tau = 0.50 (Symmetric)" = "blue", 
    "tau = 0.95 (Upper Extreme)" = "red"
  )) +
  labs(title = "Comparison of Pinball Loss Functions",
       subtitle = "Asymmetric weighting: tau=0.95 penalizes underestimates disproportionately",
       x = "Residual (y - x'beta)", y = "Penalty (Loss)") +
  theme_minimal() +
  theme(legend.position = "bottom")
print(p9)

# --- PLOT 10: ELASTICITY ANALYSIS ---
p10 <- ggplot(grid_df, aes(x = tau, y = Temp)) +
  geom_area(fill = "orange", alpha = 0.3) +
  geom_line(color = "darkorange", linewidth = 1.5) +
  geom_hline(yintercept = beta_ols["Temp"], linetype = "dashed", color = "black") +
  annotate("text", x = 0.3, y = beta_ols["Temp"] + 0.1, label = "OLS Average Sensitivity") +
  labs(title = "Pollution Elasticity Profile (Temperature)",
       subtitle = "Ozone sensitivity increases at higher risk quantiles",
       x = "Quantile (tau)", y = "Coefficient Value (Impact of Temp)") +
  theme_minimal()
print(p10)

# --- PLOT 11: PREDICTION DIVERGENCE ---
plot_data$Pred_Gap <- plot_data$Pred_95 - plot_data$Pred_OLS
p11 <- ggplot(plot_data, aes(x = Ozone, y = Pred_Gap)) +
  geom_point(color = "darkred", alpha = 0.6) +
  geom_smooth(method = "loess", color = "black") +
  theme_minimal() +
  labs(title = "Prediction Divergence Analysis",
       subtitle = "Visualizing how the LP-95th threshold pulls away from OLS Mean as Ozone rises",
       x = "Observed Ozone (ppb)", y = "Gap (LP Pred - OLS Pred)")
print(p11)

# --- PLOT 12: The 'Squeezing' Effect (Residual Density Shift) ---
beta_90 <- solve_qr_lp(X, y, 0.9)
res_df_shift <- data.frame(
  Residuals = c(y - X %*% beta_10, y - X %*% beta_50, y - X %*% beta_90),
  Quantile = rep(c("tau=0.10 (Lower Bound)", "tau=0.50 (Median)", "tau=0.90 (Upper Bound)"), each = n)
)

p12 <- ggplot(res_df_shift, aes(x = Residuals, fill = Quantile)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_minimal() +
  scale_fill_manual(values = c("tau=0.10 (Lower Bound)" = "blue", 
                               "tau=0.50 (Median)" = "green", 
                               "tau=0.90 (Upper Bound)" = "red")) +
  labs(title = "Residual Probability Mass Displacement",
       subtitle = "Demonstrating how LP forces the 0-intercept of residuals based on tau",
       x = "Residual Error (Observed - Predicted)", y = "Density") +
  theme(legend.position = "bottom")
print(p12)

cat("\nAnalysis Complete. All 10 Tables and 12 Figures generated.\n")
