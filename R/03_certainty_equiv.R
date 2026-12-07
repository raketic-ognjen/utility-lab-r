# ==============================================================================
# File: 03_certainty_equiv.R
# Module: Certainty Equivalent & Taylor Approximation Limits
# Description: Compares exact Certainty Equivalents (CE) against Pratt's 2nd-order
#              and 3rd-order (Prudence/Skewness) Taylor approximations under
#              Gaussian and fat-tailed/skewed shock distributions.
# References:
#  - Pratt, J. W. (1964). Risk Aversion in the Small and in the Large. Econometrica.
#  - Kimball, M. S. (1990). Precautionary Saving in the Small and in the Large.
#    Econometrica, 58(1), 53-73.
#  - Huang & Litzenberger (1988), Foundations for Financial Economics, Chapter 1.
# ==============================================================================

source("R/01_utility_functions.R")
source("R/02_arrow_pratt.R")

# ----
# 1. Analytical Higher-Order Derivatives & Prudence Measures
# ----

#' Analytical Third Derivative and Kimball Prudence for CRRA
#' @description u'''(w) = gamma * (gamma + 1) * w^(-gamma - 2)
#'              Prudence: P(w) = -u'''(w) / u''(w) = (gamma + 1) / w
prudence_crra <- function(w, gamma = 2.0) {
  if (any(w <= 0)) stop("Wealth must be strictly positive (w > 0).")
  u_3 <- gamma * (gamma + 1.0) * (w^(-gamma - 2.0))
  p_coef <- (gamma + 1.0) / w
  return(list(u_prime3 = u_3, prudence = p_coef))
}

#' Analytical Third Derivative and Kimball Prudence for CARA
#' @description u'''(w) = alpha^2 * exp(-alpha * w)
#'              Prudence: P(w) = alpha (Constant Prudence)
prudence_cara <- function(w, alpha = 1e-3) {
  u_3 <- (alpha^2) * exp(-alpha * w)
  p_coef <- rep(alpha, length(w))
  return(list(u_prime3 = u_3, prudence = p_coef))
}

# ----
# 2. Approximation Engines: 2nd-Order (Pratt) vs 3rd-Order (Skewness-Adjusted)
# ----

#' Compute Approximated Risk Premium and Certainty Equivalent
#' @param w0 Initial baseline wealth
#' @param shocks Vector of zero-mean shock realizations (epsilon)
#' @param gamma Relative Risk Aversion (CRRA)
#' @return A list containing exact CE, Pratt CE (2nd order), and Skew-Adjusted CE (3rd order).
evaluate_ce_crra <- function(w0, shocks, gamma = 2.0) {
  w_terminal <- w0 + shocks
  if (any(w_terminal <= 0)) {
    stop("Terminal wealth fell to or below zero: domain violation for CRRA.")
  }
  
  # 1. Empirical moments of the gamble
  mean_shock <- mean(shocks)
  var_shock  <- mean((shocks - mean_shock)^2)
  skew_shock <- mean((shocks - mean_shock)^3) # 3rd central moment mu_3
  
  e_w <- w0 + mean_shock
  
  # 2. Exact Certainty Equivalent (via numerically stable function)
  ce_exact <- ce_crra_stable(w_terminal, gamma = gamma)
  pi_exact <- e_w - ce_exact
  
  # 3. Arrow-Pratt 2nd-order approximation: pi approx 0.5 * sigma^2 * R_A(w0)
  r_a    <- ara_crra_analytical(w0, gamma = gamma)
  pi_2nd <- 0.5 * var_shock * r_a
  ce_2nd <- e_w - pi_2nd
  
  # 4. 3rd-order approximation (incorporating Prudence & Skewness):
  #    pi approx 0.5 * sigma^2 * R_A - (1/6) * mu_3 * (u''' / u')
  derivs_12 <- u_crra_derivs(w0, gamma = gamma)
  p_info    <- prudence_crra(w0, gamma = gamma)
  u_ratio   <- p_info$u_prime3 / derivs_12$u_prime
  
  pi_3rd <- 0.5 * var_shock * r_a - (1.0 / 6.0) * skew_shock * u_ratio
  ce_3rd <- e_w - pi_3rd
  
  return(list(
    E_W        = e_w,
    Variance   = var_shock,
    Skewness_3 = skew_shock,
    CE_Exact   = ce_exact,
    CE_2nd     = ce_2nd,
    CE_3rd     = ce_3rd,
    Pi_Exact   = pi_exact,
    Pi_2nd     = pi_2nd,
    Pi_3rd     = pi_3rd,
    Error_2nd  = abs(ce_exact - ce_2nd),
    Error_3rd  = abs(ce_exact - ce_3rd)
  ))
}

# ----
# 3. EXPERIMENT A: Breakdown of 2nd-Order Pratt Under Increasing Volatility
# ----

cat("\n===================================================================\n")
cat(" EXPERIMENT A: PRATT 2nd-ORDER BREAKDOWN AS VOLATILITY SCALES \n")
cat("===================================================================\n\n")

set.seed(1988)
N_sim <- 200000
w0 <- 1000.0
gamma_test <- 3.0

# Volatility sweep from 1% of wealth up to 20% of wealth (safe CRRA domain)
vol_levels <- c(0.01, 0.05, 0.10, 0.15, 0.18, 0.20)

res_list <- list()

for (i in seq_along(vol_levels)) {
  vol <- vol_levels[i]
  sigma_abs <- w0 * vol
  
  # Symmetric Gaussian Shocks
  shocks_gaussian <- rnorm(N_sim, mean = 0, sd = sigma_abs)
  
  out <- evaluate_ce_crra(w0, shocks_gaussian, gamma = gamma_test)
  
  res_list[[i]] <- data.frame(
    Vol_Pct   = sprintf("%.0f%%", vol * 100),
    E_W       = round(out$E_W, 2),
    CE_Exact  = round(out$CE_Exact, 2),
    CE_Pratt  = round(out$CE_2nd, 2),
    Pi_Exact  = round(out$Pi_Exact, 2),
    Pi_Pratt  = round(out$Pi_2nd, 2),
    Rel_Error = sprintf("%.3f%%", (out$Error_2nd / out$CE_Exact) * 100)
  )
}

df_exp_a <- do.call(rbind, res_list)
print(df_exp_a, row.names = FALSE)

# ----
# 4. EXPERIMENT B: Why Variance Is Not Enough (Left-Tail Crash Skewness)
# ----

cat("\n===================================================================\n")
cat(" EXPERIMENT B: THE COST OF CRASH RISK (NEGATIVE SKEWNESS) \n")
cat("===================================================================\n\n")

# Comparing two gambles with the EXACT SAME mean (0) and EXACT SAME std dev (150):
# Gamble 1: Symmetric Gaussian distribution (zero skewness)
# Gamble 2: Left-tail crash distribution (95% small gain, 5% severe crash)

target_sigma <- 150.0 # 15% volatility on w0 = 1000

# 1. Symmetric Gamble
shock_sym <- rnorm(N_sim, mean = 0, sd = target_sigma)
shock_sym <- (shock_sym - mean(shock_sym)) * (target_sigma / sd(shock_sym))

# 2. Asymmetric Gamble (Crash gamble: 5% crash, 95% small gain)
p_crash    <- 0.05
crash_loss <- -500.0
gain_comp  <- -(p_crash * crash_loss) / (1.0 - p_crash)

u_draw      <- runif(N_sim)
shock_crash <- ifelse(u_draw < p_crash, crash_loss, gain_comp)

# Center and rescale so mean = 0 and sd = 150.00 exactly
shock_crash <- shock_crash - mean(shock_crash)
shock_crash <- shock_crash * (target_sigma / sd(shock_crash))

eval_sym   <- evaluate_ce_crra(w0, shock_sym, gamma = gamma_test)
eval_crash <- evaluate_ce_crra(w0, shock_crash, gamma = gamma_test)

comp_df <- data.frame(
  Scenario     = c("Symmetric (Gaussian)", "Left-Tail Crash (Skewed)"),
  Mean_W       = c(round(eval_sym$E_W, 2), round(eval_crash$E_W, 2)),
  Std_Dev      = c(round(sqrt(eval_sym$Variance), 2), round(sqrt(eval_crash$Variance), 2)),
  Skewness_Mu3 = c(round(eval_sym$Skewness_3, 0), round(eval_crash$Skewness_3, 0)),
  CE_Exact     = c(round(eval_sym$CE_Exact, 2), round(eval_crash$CE_Exact, 2)),
  CE_3rd_Prud  = c(round(eval_sym$CE_3rd, 2), round(eval_crash$CE_3rd, 2)),
  Pi_Exact     = c(round(eval_sym$Pi_Exact, 2), round(eval_crash$Pi_Exact, 2)),
  Pi_Pratt_2nd = c(round(eval_sym$Pi_2nd, 2), round(eval_crash$Pi_2nd, 2))
)

print(comp_df, row.names = FALSE)
