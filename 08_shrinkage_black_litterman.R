#' =============================================================================
#' File: 08_shrinkage_black_litterman.R
#' Module: Covariance Shrinkage (Ledoit-Wolf) & Black-Litterman Model
#' Description:
#'   Part A: Implements Ledoit-Wolf (2004) constant-correlation shrinkage
#'           from scratch and runs a Monte Carlo test comparing Sample vs.
#'           Shrinkage covariance on Global Minimum Variance (GMV) portfolios.
#'   Part B: Implements Black-Litterman (1991) reverse optimization and
#'           mixed-estimation view blending, contrasting smooth tilting vs.
#'           naive manual return overrides.
#'   Part C: Exports publication-ready chart 'vignettes/fig7_shrinkage_bl.png'.
#' =============================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")

library(ggplot2)
library(scales)

theme_quant <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = 13.5, color = "#111827", margin = margin(b = 5)),
      plot.subtitle = element_text(size = 10, color = "#4B5563", margin = margin(b = 15)),
      plot.caption = element_text(size = 8.5, color = "#9CA3AF", margin = margin(t = 12)),
      axis.title = element_text(face = "bold", size = 10, color = "#374151"),
      axis.text = element_text(color = "#4B5563", size = 9),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#F3F4F6", linewidth = 0.6),
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.position = "bottom",
      legend.title = element_blank()
    )
}

# ------------------------------------------------------------------------------
# PART A: Ledoit-Wolf Constant Correlation Shrinkage (2004)
# ------------------------------------------------------------------------------

#' Compute Ledoit-Wolf Shrinkage Covariance Matrix (Constant Correlation Target)
#'
#' @param X T x N matrix of asset returns.
#' @return List with shrunk covariance matrix, sample covariance, target, and delta (weight).
ledoit_wolf_cc <- function(X) {
  T_obs <- nrow(X)
  N <- ncol(X)
  
  # Demeaned returns
  X_mean <- colMeans(X)
  Y <- sweep(X, 2, X_mean, "-")
  
  # Sample covariance matrix (MLE denominator T for LW asymptotics, then scaled)
  S <- (t(Y) %*% Y) / T_obs
  
  # Standard deviations and sample correlation matrix
  std_devs <- sqrt(diag(S))
  inv_std <- diag(1 / std_devs)
  R_corr <- inv_std %*% S %*% inv_std
  
  # Average off-diagonal correlation
  r_bar <- (sum(R_corr) - N) / (N * (N - 1))
  
  # Constant correlation target matrix F
  F_corr <- matrix(r_bar, nrow = N, ncol = N)
  diag(F_corr) <- 1.0
  F_target <- diag(std_devs) %*% F_corr %*% diag(std_devs)
  
  # Compute optimal shrinkage intensity (Ledoit & Wolf, 2004)
  Y2 <- Y^2
  phi_mat <- (t(Y2) %*% Y2) / T_obs - S^2
  pi_hat <- sum(phi_mat)
  
  # Rho-hat (asymptotic covariance of sample and target entries)
  theta_mat <- array(0, dim = c(N, N))
  for (i in 1:N) {
    for (j in 1:N) {
      if (i != j) {
        term1 <- mean((Y[, i]^3) * Y[, j]) - std_devs[i]^2 * S[i, j]
        term2 <- mean(Y[, i] * (Y[, j]^3)) - std_devs[j]^2 * S[i, j]
        theta_ij <- 0.5 * r_bar * (
          (std_devs[j] / std_devs[i]) * term1 +
            (std_devs[i] / std_devs[j]) * term2
        )
        theta_mat[i, j] <- theta_ij
      }
    }
  }
  rho_hat <- sum(diag(phi_mat)) + sum(theta_mat)
  
  # Gamma-hat (Frobenius distance squared between F and S)
  gamma_hat <- sum((F_target - S)^2)
  
  # Optimal shrinkage weight w in [0, 1]
  kappa <- (pi_hat - rho_hat) / gamma_hat
  w_shrink <- max(0.0, min(1.0, kappa / T_obs))
  
  Sigma_LW <- w_shrink * F_target + (1.0 - w_shrink) * S
  
  # Rescale to unbiased sample convention T / (T - 1)
  scale_factor <- T_obs / (T_obs - 1)
  
  return(list(
    Sigma_LW = Sigma_LW * scale_factor,
    Sigma_Sample = S * scale_factor,
    Sigma_Target = F_target * scale_factor,
    w_shrink = w_shrink
  ))
}

#' Unconstrained Global Minimum Variance (GMV) Weights
solve_gmv <- function(Sigma) {
  N <- nrow(Sigma)
  ones <- rep(1, N)
  inv_S_ones <- solve(Sigma, ones)
  w <- as.numeric(inv_S_ones / as.numeric(t(ones) %*% inv_S_ones))
  return(w)
}

# --- Monte Carlo Experiment: Small T vs Large N (N = 15 assets, T = 60 months) ---
set.seed(2026)
N_mc <- 15
T_mc <- 60
n_trials <- 500

# Construct realistic factor-driven true covariance matrix
beta_true <- seq(0.6, 1.4, length.out = N_mc)
sigma_mkt <- 0.16 / sqrt(12)
sigma_idio <- seq(0.08, 0.18, length.out = N_mc) / sqrt(12)
Sigma_true_mc <- (beta_true %*% t(beta_true)) * (sigma_mkt^2) + diag(sigma_idio^2)
L_mc <- chol(Sigma_true_mc)

# Oracle GMV
w_gmv_oracle <- solve_gmv(Sigma_true_mc)
vol_oracle <- sqrt(as.numeric(t(w_gmv_oracle) %*% Sigma_true_mc %*% w_gmv_oracle)) * sqrt(12)

vol_sample_oos <- numeric(n_trials)
vol_lw_oos <- numeric(n_trials)
cond_sample <- numeric(n_trials)
cond_lw <- numeric(n_trials)
w_shrink_vec <- numeric(n_trials)
gross_lev_samp <- numeric(n_trials)
gross_lev_lw <- numeric(n_trials)

for (tr in 1:n_trials) {
  Z <- matrix(rnorm(T_mc * N_mc), nrow = T_mc, ncol = N_mc)
  R_sim <- Z %*% L_mc
  
  lw_res <- ledoit_wolf_cc(R_sim)
  w_shrink_vec[tr] <- lw_res$w_shrink
  cond_sample[tr] <- kappa(lw_res$Sigma_Sample)
  cond_lw[tr] <- kappa(lw_res$Sigma_LW)
  
  w_s <- solve_gmv(lw_res$Sigma_Sample)
  w_l <- solve_gmv(lw_res$Sigma_LW)
  
  gross_lev_samp[tr] <- sum(abs(w_s))
  gross_lev_lw[tr] <- sum(abs(w_l))
  
  vol_sample_oos[tr] <- sqrt(as.numeric(t(w_s) %*% Sigma_true_mc %*% w_s)) * sqrt(12)
  vol_lw_oos[tr] <- sqrt(as.numeric(t(w_l) %*% Sigma_true_mc %*% w_l)) * sqrt(12)
}

cat("\n===================================================================\n")
cat(sprintf(" PART A: LEDOIT-WOLF SHRINKAGE MONTE CARLO (N = %d, T = %d, %d RUNS)\n", N_mc, T_mc, n_trials))
cat("===================================================================\n\n")

df_mc_summary <- data.frame(
  Estimator = c("Oracle (True Sigma)", "Sample Covariance", "Ledoit-Wolf Shrinkage (CC)"),
  Avg_Shrinkage_w = c("N/A", "0.00", sprintf("%.2f", mean(w_shrink_vec))),
  Median_Cond_Num = c(
    sprintf("%.1f", kappa(Sigma_true_mc)),
    sprintf("%.1f", median(cond_sample)),
    sprintf("%.1f", median(cond_lw))
  ),
  Avg_Gross_Lev = c(
    sprintf("%.2fx", sum(abs(w_gmv_oracle))),
    sprintf("%.2fx", mean(gross_lev_samp)),
    sprintf("%.2fx", mean(gross_lev_lw))
  ),
  Mean_OOS_GMV_Vol = c(
    sprintf("%.2f%%", vol_oracle * 100),
    sprintf("%.2f%%", mean(vol_sample_oos) * 100),
    sprintf("%.2f%%", mean(vol_lw_oos) * 100)
  )
)

print(df_mc_summary, row.names = FALSE)
cat(sprintf(
  "\nLedoit-Wolf beat Sample OOS Volatility in %.1f%% of trials.\n",
  mean(vol_lw_oos < vol_sample_oos) * 100
))

# ------------------------------------------------------------------------------
# PART B: Black-Litterman Model vs. Naive View Override
# ------------------------------------------------------------------------------

asset_names <- c("US_Equities", "Intl_Equities", "EM_Equities", "US_Treasuries", "Corp_Bonds")
N_bl <- length(asset_names)

# Market Capitalization Weights (Observable Equilibrium)
w_mkt <- c(0.40, 0.20, 0.10, 0.20, 0.10)
names(w_mkt) <- asset_names

# Annualized Covariance Matrix (Cleaned / Regularized)
vol_bl <- c(0.16, 0.18, 0.24, 0.06, 0.09)
corr_bl <- matrix(c(
  1.00,  0.75,  0.65, -0.20, 0.35,
  0.75,  1.00,  0.70, -0.15, 0.30,
  0.65,  0.70,  1.00, -0.10, 0.25,
  -0.20, -0.15, -0.10,  1.00, 0.60,
  0.35,  0.30,  0.25,  0.60, 1.00
), nrow = 5, ncol = 5)
Sigma_bl <- diag(vol_bl) %*% corr_bl %*% diag(vol_bl)
dimnames(Sigma_bl) <- list(asset_names, asset_names)

# Step 1: Reverse Optimization -> Implied Equilibrium Excess Returns (Pi)
delta_risk <- 2.5 # Market price of risk
Pi_eq <- as.numeric(delta_risk * Sigma_bl %*% w_mkt)
names(Pi_eq) <- asset_names

# Step 2: Investor View -> "EM Equities will outperform Intl Equities by +3.0% p.a."
P_view <- matrix(c(0, -1, 1, 0, 0), nrow = 1, ncol = N_bl)
q_view <- c(0.030) # +3.0% relative outperformance

# Confidence & Prior Uncertainty Parameters
tau <- 0.05
# Omega calibrated proportionally to view variance: tau * P * Sigma * P'
Omega <- tau * (P_view %*% Sigma_bl %*% t(P_view))

# Step 3: Black-Litterman Posterior Expected Returns (Tilt Formula)
# mu_BL = Pi + tau * Sigma * P' * (Omega + tau * P * Sigma * P')^-1 * (q - P * Pi)
M_gain <- tau * Sigma_bl %*% t(P_view) %*% solve(Omega + tau * P_view %*% Sigma_bl %*% t(P_view))
mu_BL <- as.numeric(Pi_eq + M_gain %*% (q_view - P_view %*% Pi_eq))
names(mu_BL) <- asset_names

# Unconstrained MVO Solver: w = (1 / delta) * Sigma^-1 * mu
solve_mvo_unconstrained <- function(mu, Sigma, delta) {
  w <- as.numeric((1 / delta) * solve(Sigma, mu))
  names(w) <- names(mu)
  return(w)
}

# Strategy 1: Equilibrium (Verify reverse optimization recovers w_mkt)
w_eq_check <- solve_mvo_unconstrained(Pi_eq, Sigma_bl, delta_risk)

# Strategy 2: Naive Manual Override (Adjust EM +1.5% and Intl -1.5% directly without BL propagation)
mu_naive_override <- Pi_eq
mu_naive_override["EM_Equities"] <- Pi_eq["EM_Equities"] + 0.015
mu_naive_override["Intl_Equities"] <- Pi_eq["Intl_Equities"] - 0.015
w_naive_override <- solve_mvo_unconstrained(mu_naive_override, Sigma_bl, delta_risk)

# Strategy 3: Black-Litterman Posterior Weights
w_BL <- solve_mvo_unconstrained(mu_BL, Sigma_bl, delta_risk)

cat("\n===================================================================\n")
cat(" PART B: BLACK-LITTERMAN RETURNS & PORTFOLIO WEIGHTS \n")
cat("===================================================================\n\n")

df_bl_table <- data.frame(
  Asset = asset_names,
  Mkt_Weight = sprintf("%5.1f%%", w_mkt * 100),
  Pi_Equilibrium = sprintf("%5.2f%%", Pi_eq * 100),
  Naive_Override = sprintf("%5.2f%%", mu_naive_override * 100),
  BL_Posterior = sprintf("%5.2f%%", mu_BL * 100),
  W_Naive_MVO = sprintf("%+6.1f%%", w_naive_override * 100),
  W_BL_Optimal = sprintf("%+6.1f%%", w_BL * 100)
)
print(df_bl_table, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART C: Visualization (Naive Override Explosion vs. Black-Litterman Smooth Tilt)
# ------------------------------------------------------------------------------

df_plot_bl <- data.frame(
  Asset = factor(rep(asset_names, 3), levels = asset_names),
  Strategy = factor(
    rep(c(
      "1. Market Equilibrium (Prior)",
      "2. Naive View Override",
      "3. Black-Litterman (Posterior)"
    ), each = N_bl),
    levels = c(
      "1. Market Equilibrium (Prior)",
      "2. Naive View Override",
      "3. Black-Litterman (Posterior)"
    )
  ),
  Weight = c(w_mkt, w_naive_override, w_BL)
)

p_bl <- ggplot(df_plot_bl, aes(x = Asset, y = Weight, fill = Strategy)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.78), width = 0.68) +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.6) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "1. Market Equilibrium (Prior)" = "#94A3B8",
    "2. Naive View Override" = "#DC2626",
    "3. Black-Litterman (Posterior)" = "#1E3A8A"
  )) +
  labs(
    title = "Black-Litterman vs. Naive View Override: Controlling Weight Explosion",
    subtitle = "View: EM Equities outperform Intl Equities by +3.0% p.a. | BL propagates views smoothly via covariance",
    x = NULL,
    y = "Optimal Portfolio Weight (%)",
    caption = "Beyond Point Estimates #5 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(fill = guide_legend(nrow = 1))

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig7_shrinkage_bl.png")
ggsave(out_fig, plot = p_bl, width = 9.5, height = 5.8, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))

