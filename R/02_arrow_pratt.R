# ==============================================================================
# File: 02_arrow_pratt.R
# Module: Arrow-Pratt Risk Aversion Measures
# Description: Analytical calculation of Absolute (ARA) and Relative (RRA) Risk
#              Aversion, verified via numerical differentiation (finite differences).
# References:
#  - Huang & Litzenberger (1988), Chapter 1, pp. 25-33.
#  - Pratt, J. W. (1964), Econometrica, 32(1/2), 122-136.
#  - Arrow, K. J. (1971), Essays in the Theory of Risk-Bearing.
# ==============================================================================

# Source foundational utility functions
source("R/01_utility_functions.R")

# ----
# 1. Analytical Arrow-Pratt Measures
# ----

#' Analytical Absolute Risk Aversion (ARA) for CRRA
#' @description R_A(w) = - u''(w) / u'(w) = gamma / w (Decreasing ARA / DARA)
ara_crra_analytical <- function(w, gamma = 2.0) {
  if (any(w <= 0)) stop("Wealth must be strictly positive (w > 0).")
  return(gamma / w)
}

#' Analytical Relative Risk Aversion (RRA) for CRRA
#' @description R_R(w) = -w * u''(w) / u'(w) = gamma (Constant RRA)
rra_crra_analytical <- function(w, gamma = 2.0) {
  return(rep(gamma, length(w)))
}

#' Analytical Absolute Risk Aversion (ARA) for CARA
#' @description R_A(w) = -u''(w) / u'(w) = alpha (Constant ARA)
ara_cara_analytical <- function(w, alpha = 1e-3) {
  return(rep(alpha, length(w)))
}

#' Analytical Relative Risk Aversion (RRA) for CARA
#' @description R_R(w) = -w * u''(w) / u'(w) = alpha * w (Increasing RRA)
rra_cara_analytical <- function(w, alpha = 1e-3) {
  return(alpha * w)
}

# ----
# 2. Numerical Differentiation via Wealth-Scaled Central Differences
# ----

#' Numerical First Derivative (Central Difference O(h^2))
#' @description u'(w) approx (u(w+h) - u(w-h)) / (2*h)
num_deriv_1 <- function(u_func, w, rel_h = 1e-5, ...) {
  h <- rel_h * pmax(1.0, abs(w))
  return((u_func(w + h, ...) - u_func(w - h, ...)) / (2.0 * h))
}

#' Numerical Second Derivative (Central Difference O(h^2))
#' @description u''(w) approx (u(w+h) - 2*u(w) + u(w-h)) / (h^2)
num_deriv_2 <- function(u_func, w, rel_h = 1e-4, ...) {
  h <- rel_h * pmax(1.0, abs(w))
  return((u_func(w + h, ...) - 2.0 * u_func(w, ...) + u_func(w - h, ...)) / (h^2))
}

#' Numerical Arrow-Pratt Measures
#' @description Compute R_A(w) and R_R(w) directly from arbitrary utility function
#' using numerical derivatives without knowing their analytical form.
arrow_pratt_numerical <- function(u_func, w, ...) {
  d1 <- num_deriv_1(u_func, w, ...)
  d2 <- num_deriv_2(u_func, w, ...)
  
  ara_num <- -d2 / d1
  rra_num <- w * ara_num
  
  return(list(ara = ara_num, rra = rra_num, u_prime = d1, u_prime2 = d2))
}

# ----
# 3. Validation Suite: Analytical vs Numerical Convergence
# ----

cat("\n===================================================================\n")
cat(" TESTING ARROW-PRATT MEASURES: ANALYTICAL VS NUMERICAL \n")
cat("===================================================================\n\n")

# Grid of Wealth Levels
w_grid <- c(10, 50, 100, 500, 1000, 10000)

cat("--- Test A: CRRA (gamma = 3) ---\n")
gamma_test <- 3.0
ara_anal_crra <- ara_crra_analytical(w_grid, gamma = gamma_test)
rra_anal_crra <- rra_crra_analytical(w_grid, gamma = gamma_test)

num_crra <- arrow_pratt_numerical(u_crra, w_grid, gamma = gamma_test)

df_crra <- data.frame(
  Wealth      = w_grid,
  ARA_Analyt  = ara_anal_crra,
  ARA_Numeric = num_crra$ara,
  ARA_Error   = abs(ara_anal_crra - num_crra$ara),
  RRA_Analyt  = rra_anal_crra,
  RRA_Numeric = num_crra$rra
)
print(round(df_crra, 8))

cat(sprintf("CRRA ARA analytical vs. numerical match: %s\n",
            all.equal(ara_anal_crra, num_crra$ara, tolerance = 1e-6)))
cat(sprintf("CRRA RRA analytical vs. numerical match: %s\n\n",
            all.equal(rra_anal_crra, num_crra$rra, tolerance = 1e-6)))

# --- Test B: CARA (alpha = 0.002) ---
cat("--- TEST B: CARA Preferences (alpha = 0.002) ---\n")
alpha_test <- 0.002
ara_anal_cara <- ara_cara_analytical(w_grid, alpha = alpha_test)
rra_anal_cara <- rra_cara_analytical(w_grid, alpha = alpha_test)

num_cara <- arrow_pratt_numerical(u_cara, w_grid, alpha = alpha_test)

df_cara <- data.frame(
  Wealth      = w_grid,
  ARA_Analyt  = ara_anal_cara,
  ARA_Numeric = num_cara$ara,
  ARA_Error   = abs(ara_anal_cara - num_cara$ara),
  RRA_Analyt  = rra_anal_cara,
  RRA_Numeric = num_cara$rra
)
print(round(df_cara, 8))

cat(sprintf("CARA ARA analytical vs. numerical match: %s\n",
            all.equal(ara_anal_cara, num_cara$ara, tolerance = 1e-6)))
cat(sprintf("CARA RRA analytical vs. numerical match: %s\n\n",
            all.equal(rra_anal_cara, num_cara$rra, tolerance = 1e-6)))
