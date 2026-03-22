# ==========================================
# 0. Package Installation and Loading
# ==========================================
# This section ensures all necessary packages are installed and loaded.
packages_needed <- c("lpSolve", "ggplot2", "knitr", "tidyr", "dplyr", "gridExtra", "boot", "microbenchmark", "corrplot", "viridis")

for (pkg in packages_needed) {
  if (!require(pkg, character.only = TRUE)) {
    message(paste("Installing missing package:", pkg))
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

# ==========================================
# 1. Data Simulation (Methodology Section 2 & 3.1)
# ==========================================
set.seed(2026) 
n <- 300        

# Simulate a predictor (e.g., Temperature)
X_var <- runif(n, 50, 100) 

# Simulate heteroscedastic errors (variance increases with X)
# This mimics how pollution spikes become more extreme at higher temperatures
error <- rnorm(n, mean = 0, sd = 0.6 * (X_var - 45))

# True underlying relationship (Methodology Eq. 1)
# Slope is 1.5; we expect LP to find higher slopes at higher quantiles due to heteroscedasticity
Y <- -50 + 1.5 * X_var + error
X_design <- cbind(1, X_var) # X matrix with intercept

# ==========================================
# 2. Visualization of the Pinball Loss Function (Methodology Eq. 2)
# ==========================================
u_seq <- seq(-5, 5, length.out = 500)
tau_ex <- c(0.1, 0.5, 0.9)

pinball_data <- expand.grid(u = u_seq, tau = tau_ex) %>%
  mutate(loss = ifelse(u >= 0, tau * u, (tau - 1) * u),
         tau_label = paste0("tau = ", tau))

p_loss <- ggplot(pinball_data, aes(x = u, y = loss, color = tau_label)) +
  geom_line(linewidth = 1.2) +
  labs(title = " Visualization of the Pinball Loss Function",
       subtitle = "Demonstrating the mathematical weights applied to positive/negative residuals",
       x = "Residual (u)", y = "Loss Value", color = "Quantile") +
  theme_minimal() +
  scale_color_manual(values = c("steelblue", "forestgreen", "firebrick"))

print(p_loss)

# ==========================================
# 3. LP Function Definition & Variable Extraction (Methodology Section 3.2)
# ==========================================
solve_qr_lp_full <- function(X_mat, Y_vec, tau) {
  n_obs <- length(Y_vec)
  p_vars <- ncol(X_mat)
  
  # Objective Cost Vector c: [0_p, 0_p, tau*1_n, (1-tau)*1_n] (Methodology Section 3.2.2)
  c_obj <- c(rep(0, 2 * p_vars), rep(tau, n_obs), rep(1 - tau, n_obs))
  
  # Constraint Matrix A: [X, -X, I, -I] (Methodology Section 3.2.2)
  I_n <- diag(n_obs)
  A_mat <- cbind(X_mat, -X_mat, I_n, -I_n)
  
  # Solve using Simplex with sensitivity for dual variables
  res <- lpSolve::lp(direction = "min", 
                     objective.in = c_obj, 
                     const.mat = A_mat, 
                     const.dir = rep("=", n_obs), 
                     const.rhs = Y_vec,
                     compute.sens = TRUE)
  
  z <- res$solution
  
  beta_p <- z[1:p_vars]
  beta_m <- z[(p_vars + 1):(2 * p_vars)]
  beta <- beta_p - beta_m
  
  u_plus <- z[(2 * p_vars + 1):(2 * p_vars + n_obs)]
  u_minus <- z[(2 * p_vars + n_obs + 1):(2 * p_vars + 2 * n_obs)]
  
  return(list(beta = beta, beta_p = beta_p, beta_m = beta_m, 
              u_plus = u_plus, u_minus = u_minus, 
              obj_val = res$objval, duals = res$duals[1:n_obs]))
}

# ==========================================
# 4. Table 1: Comparative LP vs OLS & Decomposition Check
# ==========================================
tau_test <- 0.95
lp_res <- solve_qr_lp_full(X_design, Y, tau_test)
ols_model <- lm(Y ~ X_var)
y_hat_ols <- fitted(ols_model)

residual_comparison <- data.frame(
  ID = 1:8,
  Y_Obs = Y[1:8],
  LP_Fit = (X_design %*% lp_res$beta)[1:8],
  OLS_Fit = y_hat_ols[1:8],
  U_Plus = lp_res$u_plus[1:8],
  U_Minus = lp_res$u_minus[1:8]
) %>% mutate(
  LP_Resid = Y_Obs - LP_Fit,
  OLS_Resid = Y_Obs - OLS_Fit,
  Decomp_Check = U_Plus - U_Minus # Mathematical Verification Column
)

cat("\n--- Table 1: Comparative LP vs OLS & Residual Decomposition Verification (tau=0.95) ---\n")
cat("Verification: 'LP_Resid' must equal 'Decomp_Check' (u = u+ - u-)\n")
print(kable(residual_comparison, digits = 4, format = "markdown"))

# ==========================================
# 5. Table 2: Comparative Bootstrap Stability & CIs (LP vs OLS)
# ==========================================
# Function to bootstrap both LP Quantile and OLS Mean slopes
boot_func_comp <- function(data, indices) {
  d <- data[indices, ]
  X_b <- cbind(1, d$X)
  Y_b <- d$Y
  lp_slope <- solve_qr_lp_full(X_b, Y_b, 0.95)$beta[2]
  ols_slope <- coef(lm(Y_b ~ d$X))[2]
  return(c(lp_slope, ols_slope))
}

sim_data <- data.frame(X = X_var, Y = Y)
boot_results <- boot(data = sim_data, statistic = boot_func_comp, R = 200)

# Extract CIs for index 1 (LP) and index 2 (OLS)
boot_ci_lp <- boot.ci(boot_results, type = "perc", index = 1)
boot_ci_ols <- boot.ci(boot_results, type = "perc", index = 2)

cat("\n--- Table 2: Comparative Stability Analysis (LP 95th Percentile vs OLS Mean) ---\n")
boot_comp_df <- data.frame(
  Metric = c("Original Estimate", "Bootstrap Mean", "Std. Error", "Lower 95% CI", "Upper 95% CI"),
  LP_95th_Quantile = c(lp_res$beta[2], mean(boot_results$t[,1]), sd(boot_results$t[,1]), boot_ci_lp$percent[4], boot_ci_lp$percent[5]),
  OLS_Mean = c(coef(ols_model)[2], mean(boot_results$t[,2]), sd(boot_results$t[,2]), boot_ci_ols$percent[4], boot_ci_ols$percent[5])
)
print(kable(boot_comp_df, digits = 4, format = "markdown"))
# ==========================================
# 6. Table 3: Comparative Dual Variable (Shadow Price) Diagnostics
# ==========================================
# For OLS, we interpret the normalized residuals as "influence" or dual equivalents
ols_influence <- residuals(ols_model) / sum(residuals(ols_model)^2)

dual_summary_comp <- data.frame(
  Metric = c("Min Dual/Influence", "Max Dual/Influence", "Mean Value", "Lower Theoretical Bound", "Upper Theoretical Bound"),
  LP_95th_Quantile = c(min(lp_res$duals), max(lp_res$duals), mean(lp_res$duals), -(1-tau_test), tau_test),
  OLS_Mean = c(min(ols_influence), max(ols_influence), mean(ols_influence), -Inf, Inf)
)

cat("\n--- Table 3: Comparative Dual Variable Analysis (Shadow Prices vs OLS Influence) ---\n")
print(kable(dual_summary_comp, digits = 4, format = "markdown"))

# ==========================================
# 7. Figure 2: Residual vs. Fitted Diagnostics
# ==========================================
diag_df <- data.frame(
  Fitted = c(fitted(ols_model), as.numeric(X_design %*% lp_res$beta)),
  Residuals = c(residuals(ols_model), Y - (X_design %*% lp_res$beta)),
  Model = rep(c("OLS (Mean)", "LP (95th Quantile)"), each = n)
)

p_diag <- ggplot(diag_df, aes(x = Fitted, y = Residuals, color = Model)) +
  geom_point(alpha = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~Model) +
  labs(title = " Residual vs. Fitted Diagnostics",
       subtitle = "Comparing error structures under OLS vs. Extreme LP Quantiles",
       x = "Fitted Values", y = "Residuals") +
  theme_bw() + theme(legend.position = "none")

print(p_diag)

# ==========================================
# 8. Figure 3: Comparative Quantile Slope Process (LP Path vs OLS)
# ==========================================
path_tau <- seq(0.05, 0.95, by = 0.05)
path_results <- lapply(path_tau, function(t) solve_qr_lp_full(X_design, Y, t)$beta)
path_df <- data.frame(
  tau = path_tau, 
  Slope = sapply(path_results, function(x) x[2]), 
  Intercept = sapply(path_results, function(x) x[1])
)

p_slope_path <- ggplot(path_df, aes(x = tau, y = Slope)) +
  geom_line(aes(color = "LP Quantile Path"), linewidth = 1) + 
  geom_point(color = "red", size = 2) +
  geom_hline(aes(yintercept = coef(ols_model)[2], color = "OLS Mean Constant"), linetype = "dashed", linewidth = 1) +
  scale_color_manual(name = "Model Comparison", 
                     values = c("LP Quantile Path" = "darkblue", "OLS Mean Constant" = "firebrick3")) +
  labs(title = "Quantile Slope Process",
       subtitle = "Evolution of the Temperature-Ozone relationship vs OLS Benchmark",
       x = "Quantile (tau)", y = "Slope Coefficient") +
  theme_bw() + theme(legend.position = "bottom")

print(p_slope_path)
# ==========================================
# 9. Figure 4: Quantile-Quantile (Q-Q) Residual Analysis
# ==========================================
qq_df <- data.frame(
  Theoretical = qnorm(ppoints(n)),
  Sample_OLS = sort(residuals(ols_model)),
  Sample_LP = sort(Y - (X_design %*% lp_res$beta))
) %>% pivot_longer(cols = starts_with("Sample"), names_to = "Model", values_to = "Residual")

p_qq <- ggplot(qq_df, aes(sample = Residual, color = Model)) +
  stat_qq() + stat_qq_line() +
  facet_wrap(~Model) +
  labs(title = "Normal Q-Q Plot of Residuals",
       subtitle = "Visualizing heavy-tail capture in 95th Percentile LP Model",
       x = "Theoretical Quantiles", y = "Sample Residuals") +
  theme_minimal()

print(p_qq)

# ==========================================
# 10. Figure 5: Comparative Monte Carlo Distribution (LP vs OLS)
# ==========================================
mc_iters <- 200
mc_results <- replicate(mc_iters, {
  e_sim <- rnorm(n, mean = 0, sd = 0.6 * (X_var - 45))
  y_sim <- -50 + 1.5 * X_var + e_sim
  lp_s <- solve_qr_lp_full(X_design, y_sim, 0.9)$beta[2]
  ols_s <- coef(lm(y_sim ~ X_var))[2]
  c(lp_s, ols_s)
})

mc_df <- data.frame(
  Slope = c(mc_results[1,], mc_results[2,]),
  Model = rep(c("LP (tau=0.9)", "OLS (Mean)"), each = mc_iters)
)

p_mc <- ggplot(mc_df, aes(x = Slope, fill = Model)) +
  geom_histogram(bins = 25, position = "identity", alpha = 0.6, color = "white") +
  geom_vline(data = mc_df %>% group_by(Model) %>% summarize(m = mean(Slope)), 
             aes(xintercept = m, color = Model), linetype = "dashed", linewidth = 1) +
  scale_fill_manual(values = c("cadetblue", "orange")) +
  scale_color_manual(values = c("darkslategrey", "darkorange3")) +
  labs(title = "Monte Carlo Distribution of Estimators",
       subtitle = "Comparison of Sampling Distributions: LP Quantile vs OLS Mean",
       x = "Estimated Slope", y = "Frequency") +
  theme_minimal()

print(p_mc)

# ==========================================
# 11. Figure 6: Slope-Intercept Correlation (Trade-off Analysis)
# ==========================================
p_cor <- ggplot(path_df, aes(x = Intercept, y = Slope, color = tau)) +
  geom_path(arrow = arrow(length = unit(0.35, "cm")), linewidth = 1.2, alpha = 0.8) +
  geom_point(size = 3) +
  geom_text(aes(label = round(tau, 2)), vjust = -1.2, size = 3, fontface = "bold") +
  scale_color_viridis_c(option = "plasma", name = "Quantile (tau)") +
  labs(title = "Parameter Evolution Path (Intercept vs Slope)",
       subtitle = "Visualizing the mathematical trade-off as the solver moves across quantiles",
       x = "Intercept (Baseline Shift)", y = "Slope (Impact Rate)") +
  theme_minimal() +
  theme(legend.position = "right", 
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))

print(p_cor)
# ==========================================
# 12. Figure 7: Residual Density Overlay (Quantile-Specific Fit)
# ==========================================
dens_df <- data.frame(
  Residuals = c(residuals(ols_model), Y - (X_design %*% lp_res$beta)),
  Model = rep(c("OLS (Mean)", "LP (95th Quantile)"), each = n)
)

p_dens <- ggplot(dens_df, aes(x = Residuals, fill = Model)) +
  geom_density(alpha = 0.5) +
  labs(title = "Residual Density Distribution",
       subtitle = "Visualizing the asymmetry and tail-bias of the LP solution",
       x = "Prediction Error", y = "Density") +
  theme_minimal() +
  scale_fill_manual(values = c("orange", "purple"))

print(p_dens)

# ==========================================
# 13. Table 4: Operational Research Symmetry Test (IQR)
# ==========================================
res_25 <- solve_qr_lp_full(X_design, Y, 0.25)
res_75 <- solve_qr_lp_full(X_design, Y, 0.75)

cat("\n--- Table 4: Operational Research Symmetry Test (Interquartile Range) ---\n")
symmetry_tab <- data.frame(
  Quantile = c("25th Percentile", "75th Percentile", "Difference (IQR)", "OLS Baseline (Mean)"),
  Intercept = c(res_25$beta[1], res_75$beta[1], res_75$beta[1] - res_25$beta[1], coef(ols_model)[1]),
  Slope = c(res_25$beta[2], res_75$beta[2], res_75$beta[2] - res_25$beta[2], coef(ols_model)[2]),
  LP_Objective = c(res_25$obj_val, res_75$obj_val, NA, NA)
)
print(kable(symmetry_tab, digits = 4, format = "markdown"))

# ==========================================
# 14. Table 5: Computational Performance Summary
# ==========================================
benchmark <- microbenchmark::microbenchmark(
  "LP_95th" = solve_qr_lp_full(X_design, Y, 0.95),
  times = 20
)

cat("\n--- Table 5: Computational Efficiency (Solver Execution Time) ---\n")
perf_df <- data.frame(
  Metric = c("Mean Time (ms)", "Median Time (ms)", "Min Time (ms)", "Max Time (ms)"),
  Value = c(mean(benchmark$time)/1e6, median(benchmark$time)/1e6, min(benchmark$time)/1e6, max(benchmark$time)/1e6)
)
print(kable(perf_df, digits = 4, format = "markdown"))

# ==========================================
# 15. Table 6: Comparative Loss Analysis (OLS vs LP)
# ==========================================
weighted_loss <- function(resids, tau) {
  sum(ifelse(resids >= 0, tau * resids, (tau - 1) * resids))
}

loss_comparison <- data.frame(
  Quantile = c(0.10, 0.50, 0.90),
  OLS_Weighted_Loss = sapply(c(0.10, 0.50, 0.90), function(t) weighted_loss(residuals(ols_model), t)),
  LP_Weighted_Loss = sapply(c(0.10, 0.50, 0.90), function(t) solve_qr_lp_full(X_design, Y, t)$obj_val)
) %>% mutate(Improvement_Pct = (OLS_Weighted_Loss - LP_Weighted_Loss) / OLS_Weighted_Loss * 100)

cat("\n--- Table 6: Mathematical Optimality Check (Pinball Loss Minimization) ---\n")
print(kable(loss_comparison, digits = 4, format = "markdown"))

# ==========================================
# 16. Table 7: Beta Decomposition Verification (Methodology Eq. 8)
# ==========================================
beta_decomp <- data.frame(
  Parameter = c("Intercept", "Slope"),
  Beta_Full_LP = lp_res$beta,
  Beta_Plus = lp_res$beta_p,
  Beta_Minus = lp_res$beta_m,
  OLS_Benchmark = as.numeric(coef(ols_model))
)

cat("\n--- Table 7: Verification of Beta Decomposition into Non-Negative Variables (with OLS Comparison) ---\n")
print(kable(beta_decomp, digits = 4, format = "markdown"))

# ==========================================
# 17. Table 8: Sparsity Analysis (Basic Observations)
# ==========================================
zero_residuals <- which(abs(Y - (X_design %*% lp_res$beta)) < 1e-6)

cat("\n--- Table 8: Operational Research Sparsity Check (Basic Observations) ---\n")
sparsity_summary <- data.frame(
  Observation_Indices = paste(zero_residuals, collapse = ", "),
  Count = length(zero_residuals),
  Expected_Count = ncol(X_design),
  Status = ifelse(length(zero_residuals) >= ncol(X_design), "Verified", "Error")
)
print(kable(sparsity_summary, format = "markdown"))

# ==========================================
# 18. Table 9: Sensitivity to Target Quantile (Local Stability)
# ==========================================
perturb_tau <- c(0.94, 0.945, 0.95, 0.955, 0.96)
perturb_slopes <- sapply(perturb_tau, function(t) solve_qr_lp_full(X_design, Y, t)$beta[2])

cat("\n--- Table 9: Local Sensitivity Analysis (Parameter Stability) ---\n")
sensitivity_df <- data.frame(
  Target_Tau = perturb_tau,
  Slope_Estimate = perturb_slopes,
  Change_Relative_to_0.95 = perturb_slopes - perturb_slopes[3]
)
print(kable(sensitivity_df, digits = 4, format = "markdown"))

