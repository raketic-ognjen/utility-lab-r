#' =============================================================================
#' File: 04_wealth_experiment.R
#' Module: Wealth Scaling & DARA Verification
#' Description: Empirical proof of Decreasing Absolute Risk Aversion (DARA) and
#'              Constant Relative Risk Aversion (CRRA) across wealth levels
#'              ranging from 2,000 EUR to 1,000,000 EUR.
#' References:
#'  - Huang & Litzenberger (1988), Chapter 1, Sections 1.19-1.23.
#'  - Pratt, J. W. (1964). Risk Aversion in the Small and in the Large.
#'  - Arrow, K. J. (1971). Essays in the Theory of Risk-Bearing.
#' =============================================================================

source("R/01_utility_functions.R")
source("R/02_arrow_pratt.R")

# ------------------------------------------------------------------------------
# Wealth Trajectory Grid
# ------------------------------------------------------------------------------
wealth_levels <- c(2000, 5000, 10000, 25000, 50000, 100000, 250000, 1000000)

# Calibrated investor parameters
gamma_crra <- 3.0 # Typical empirical relative risk aversion

# Calibrate alpha so that CARA and CRRA match exactly at baseline W0 = 10,000 EUR:
# R_A(10,000) = gamma / W0 = 3 / 10000 = 0.0003
alpha_cara <- gamma_crra / 10000.0

# ------------------------------------------------------------------------------
# EXPERIMENT 1: FIXED ABSOLUTE GAMBLE (+/- 1,000 EUR)
# ------------------------------------------------------------------------------
cat("\n===================================================================\n")
cat(" EXPERIMENT 1: FIXED ABSOLUTE GAMBLE (+/- 1,000 EUR) ACROSS WEALTH \n")
cat("===================================================================\n\n")

fixed_stake <- 1000.0
exp1_results <- list()

for (i in seq_along(wealth_levels)) {
  w0 <- wealth_levels[i]
  
  # Binary 50/50 lottery states
  w_states <- c(w0 - fixed_stake, w0 + fixed_stake)
  probs    <- c(0.5, 0.5)
  e_w      <- mean(w_states) # Always equals w0
  
  # Exact Certainty Equivalents using stable evaluators
  ce_crra_val <- ce_crra_stable(w_states, probs = probs, gamma = gamma_crra)
  ce_cara_val <- ce_cara_stable(w_states, probs = probs, alpha = alpha_cara)
  
  # Risk Premiums: Pi = E[W] - CE
  pi_crra <- e_w - ce_crra_val
  pi_cara <- e_w - ce_cara_val
  
  # Theoretical Pratt 2nd-order approximations
  var_stake     <- fixed_stake^2
  pi_pratt_crra <- 0.5 * var_stake * ara_crra_analytical(w0, gamma = gamma_crra)
  pi_pratt_cara <- 0.5 * var_stake * ara_cara_analytical(w0, alpha = alpha_cara)
  
  exp1_results[[i]] <- data.frame(
    Wealth_W0     = paste("EUR", formatC(w0, format = "f", digits = 0, big.mark = ",")),
    Pi_CRRA_Exact = round(pi_crra, 2),
    Pi_CRRA_Pratt = round(pi_pratt_crra, 2),
    Pi_CARA_Exact = round(pi_cara, 2),
    Pi_CARA_Pratt = round(pi_pratt_cara, 2),
    CRRA_ARA      = sprintf("%.6f", ara_crra_analytical(w0, gamma = gamma_crra)),
    CARA_ARA      = sprintf("%.6f", ara_cara_analytical(w0, alpha = alpha_cara))
  )
}

df_exp1 <- do.call(rbind, exp1_results)
print(df_exp1, row.names = FALSE)

# ------------------------------------------------------------------------------
# EXPERIMENT 2: PROPORTIONAL GAMBLE (+/- 10% OF WEALTH)
# ------------------------------------------------------------------------------
cat("\n===================================================================\n")
cat(" EXPERIMENT 2: PROPORTIONAL GAMBLE (+/- 10% OF WEALTH) \n")
cat("===================================================================\n\n")

pct_stake <- 0.10 # 10% of total wealth
exp2_results <- list()

for (i in seq_along(wealth_levels)) {
  w0 <- wealth_levels[i]
  
  # 50/50 proportional outcomes: w0 * 0.90 vs w0 * 1.10
  w_states_prop <- c(w0 * (1 - pct_stake), w0 * (1 + pct_stake))
  probs         <- c(0.5, 0.5)
  e_w           <- mean(w_states_prop)
  
  ce_crra_prop <- ce_crra_stable(w_states_prop, probs = probs, gamma = gamma_crra)
  ce_cara_prop <- ce_cara_stable(w_states_prop, probs = probs, alpha = alpha_cara)
  
  pi_crra_prop <- e_w - ce_crra_prop
  pi_cara_prop <- e_w - ce_cara_prop
  
  # Percentage Risk Premium: Pi / W0
  pi_crra_rel_pct <- (pi_crra_prop / w0) * 100.0
  pi_cara_rel_pct <- (pi_cara_prop / w0) * 100.0
  
  exp2_results[[i]] <- data.frame(
    Wealth_W0      = paste("EUR", formatC(w0, format = "f", digits = 0, big.mark = ",")),
    Stake_10pct    = paste("EUR", formatC(w0 * pct_stake, format = "f", digits = 0, big.mark = ",")),
    Pi_CRRA_EUR    = round(pi_crra_prop, 2),
    Pi_CRRA_RelPct = sprintf("%.3f%%", pi_crra_rel_pct),
    Pi_CARA_EUR    = round(pi_cara_prop, 2),
    Pi_CARA_RelPct = sprintf("%.3f%%", pi_cara_rel_pct)
  )
}

df_exp2 <- do.call(rbind, exp2_results)
print(df_exp2, row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Validation Assertions
# ------------------------------------------------------------------------------
# Verify that CARA dollar premium in Exp 1 has ZERO variance across wealth
cara_premiums <- as.numeric(gsub("EUR ", "", df_exp1$Pi_CARA_Exact))
stopifnot(var(cara_premiums) < 1e-12)

# Verify that CRRA percentage premium in Exp 2 is IDENTICAL across all wealth
crra_rel_premiums <- as.numeric(gsub("%", "", df_exp2$Pi_CRRA_RelPct))
stopifnot(var(crra_rel_premiums) < 1e-12)

cat("\n>>> ALL WEALTH SCALING THEOREMS NUMERICALLY VERIFIED (PASSED) <<<\n")
