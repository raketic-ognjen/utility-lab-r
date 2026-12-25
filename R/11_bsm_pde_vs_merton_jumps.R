#' =============================================================================
#' File: 11_bsm_pde_vs_merton_jumps.R
#' Module: Contingent Claims, Crank-Nicolson PDE & Merton Jump-Diffusion Skew
#' Description:
#'   1. Prices a 6-month 5% OTM protective put (SPY benchmark: S0 = 681.69,
#'      K = 647.60, sigma = 19.78%) using:
#'      - Analytical Black-Scholes-Merton (BSM)
#'      - Crank-Nicolson Finite-Difference PDE (theta = 0.5, Thomas solver)
#'      - Antithetic Monte Carlo (100,000 paths)
#'      - Merton (1976) Jump-Diffusion analytical Poisson series
#'   2. Computes the implied volatility skew across strikes (80% to 110% moneyness)
#'      to isolate the downside crash-skew premium.
#'   3. Exports 2-panel chart 'vignettes/fig10_crash_skew_merton_bsm.png'.
#' =============================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")

library(ggplot2)
library(scales)

theme_quant <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = 13.5, color = "#111827", margin = margin(b = 5)),
      plot.subtitle = element_text(size = 10, color = "#4B5563", margin = margin(b = 12)),
      plot.caption = element_text(size = 8.5, color = "#9CA3AF", margin = margin(t = 10)),
      axis.title = element_text(face = "bold", size = 10, color = "#374151"),
      axis.text = element_text(color = "#4B5563", size = 9),
      strip.text = element_text(face = "bold", size = 10.5, color = "#111827", hjust = 0),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#F3F4F6", linewidth = 0.6),
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.position = "bottom"
    )
}

# ------------------------------------------------------------------------------
# 1. Analytical Black-Scholes-Merton (European Put)
# ------------------------------------------------------------------------------

bsm_put <- function(S0, K, T, r, sigma, q = 0.0) {
  if (T <= 0) return(max(K - S0, 0.0))
  d1 <- (log(S0 / K) + (r - q + 0.5 * sigma^2) * T) / (sigma * sqrt(T))
  d2 <- d1 - sigma * sqrt(T)
  K * exp(-r * T) * pnorm(-d2) - S0 * exp(-q * T) * pnorm(-d1)
}

# Implied Volatility Inverter (Brent's root-finding)
implied_vol_put <- function(price, S0, K, T, r, q = 0.0) {
  intrinsic <- max(K * exp(-r * T) - S0 * exp(-q * T), 0.0)
  if (price <= intrinsic + 1e-8) return(NA_real_)
  f <- function(vol) bsm_put(S0, K, T, r, vol, q) - price
  uniroot(f, interval = c(1e-4, 3.0), tol = 1e-8)$root
}

# ------------------------------------------------------------------------------
# 2. Crank-Nicolson Finite-Difference PDE (Log-Price Grid + Thomas Solver)
# ------------------------------------------------------------------------------

thomas_solve <- function(a, b, c, d) {
  # Solves tridiagonal system A x = d where a=sub, b=diag, c=super
  n <- length(d)
  c_star <- numeric(n)
  d_star <- numeric(n)
  x <- numeric(n)
  c_star[1] <- c[1] / b[1]
  d_star[1] <- d[1] / b[1]
  for (i in 2:n) {
    denom <- b[i] - a[i] * c_star[i - 1]
    if (i < n) c_star[i] <- c[i] / denom
    d_star[i] <- (d[i] - a[i] * d_star[i - 1]) / denom
  }
  x[n] <- d_star[n]
  for (i in (n - 1):1) {
    x[i] <- d_star[i] - c_star[i] * x[i + 1]
  }
  return(x)
}

cn_pde_put <- function(S0, K, T, r, sigma, q = 0.0, N_space = 400, N_time = 200) {
  # Log-spot grid x = log(S) centered around log(S0)
  x0 <- log(S0)
  x_min <- log(K) - 5.0 * sigma * sqrt(T)
  x_max <- log(K) + 5.0 * sigma * sqrt(T)
  dx <- (x_max - x_min) / N_space
  dt <- T / N_time
  theta <- 0.5 # Crank-Nicolson
  
  x_grid <- seq(x_min, x_max, length.out = N_space + 1)
  S_grid <- exp(x_grid)
  
  # Terminal payoff at t = T
  V <- pmax(K - S_grid, 0.0)
  
  # Constant PDE coefficients in log-space:
  # dV/dt + mu_x dV/dx + 0.5 * sigma^2 d2V/dx2 - r V = 0
  mu_x <- r - q - 0.5 * sigma^2
  alpha <- 0.5 * (sigma^2 / dx^2 - mu_x / dx)
  beta <- -(sigma^2 / dx^2 + r)
  gamma <- 0.5 * (sigma^2 / dx^2 + mu_x / dx)
  
  M <- N_space - 1 # Interior nodes (j = 2 .. N_space)
  
  # Left-hand side tridiagonal matrix (I - theta * dt * L)
  a_lhs <- rep(-theta * dt * alpha, M)
  b_lhs <- rep(1.0 - theta * dt * beta, M)
  c_lhs <- rep(-theta * dt * gamma, M)
  
  for (n in N_time:1) {
    tau_next <- (N_time - n + 1) * dt
    tau_curr <- (N_time - n) * dt
    
    # Boundary conditions at x_min (deep ITM put) and x_max (deep OTM put)
    V_low_curr <- K * exp(-r * tau_curr) - S_grid[1] * exp(-q * tau_curr)
    V_low_next <- K * exp(-r * tau_next) - S_grid[1] * exp(-q * tau_next)
    V_hi_curr <- 0.0
    V_hi_next <- 0.0
    
    V_int <- V[2:N_space]
    
    # Right-hand side (I + (1 - theta) * dt * L) * V_next
    rhs <- (1.0 + (1.0 - theta) * dt * beta) * V_int +
      (1.0 - theta) * dt * alpha * c(V_low_next, V_int[-M]) +
      (1.0 - theta) * dt * gamma * c(V_int[-1], V_hi_next)
    
    # Add boundary contributions from LHS
    rhs[1] <- rhs[1] + theta * dt * alpha * V_low_curr
    rhs[M] <- rhs[M] + theta * dt * gamma * V_hi_curr
    
    V_new_int <- thomas_solve(a_lhs, b_lhs, c_lhs, rhs)
    V <- c(V_low_curr, V_new_int, V_hi_curr)
  }
  
  # Interpolate at x0 = log(S0)
  approx(x = x_grid, y = V, xout = x0)$y
}

# ------------------------------------------------------------------------------
# 3. Antithetic Variance-Reduced Monte Carlo (BSM)
# ------------------------------------------------------------------------------

mc_bsm_put <- function(S0, K, T, r, sigma, q = 0.0, n_paths = 100000, seed = 42) {
  set.seed(seed)
  half_n <- n_paths / 2
  z <- rnorm(half_n)
  z_all <- c(z, -z) # Antithetic variates
  ST <- S0 * exp((r - q - 0.5 * sigma^2) * T + sigma * sqrt(T) * z_all)
  payoffs <- pmax(K - ST, 0.0)
  disc_payoffs <- exp(-r * T) * payoffs
  c(price = mean(disc_payoffs), se = sd(disc_payoffs) / sqrt(n_paths))
}

# ------------------------------------------------------------------------------
# 4. Merton (1976) Jump-Diffusion Model (Analytical Poisson Series)
# ------------------------------------------------------------------------------

merton_jd_put <- function(S0, K, T, r, sigma, lambda_j, mu_j, sigma_j, q = 0.0, n_terms = 40) {
  # k = E[Y - 1] where log(Y) ~ N(mu_j, sigma_j^2)
  k <- exp(mu_j + 0.5 * sigma_j^2) - 1.0
  lambda_p <- lambda_j * (1.0 + k)
  g <- log(1.0 + k)
  
  total_price <- 0.0
  for (n in 0:n_terms) {
    # Poisson weight under compensated measure
    w_n <- exp(-lambda_p * T) * ((lambda_p * T)^n) / factorial(n)
    sigma_n <- sqrt(sigma^2 + (n * sigma_j^2) / T)
    r_n <- r - lambda_j * k + (n * g) / T
    total_price <- total_price + w_n * bsm_put(S0, K, T, r_n, sigma_n, q)
  }
  return(total_price)
}

# ------------------------------------------------------------------------------
# 5. Benchmark Calibration: 6-Month 5% OTM SPY Put
# ------------------------------------------------------------------------------

S0 <- 681.69
K <- 647.60          # 5% OTM Put
T_mat <- 0.50        # 6 months
r_rf <- 0.0425       # Risk-free rate
q_div <- 0.0130      # SPY dividend yield
sigma_diff <- 0.1978 # Realized annualized diffusion volatility (19.78%)

# Jump parameters calibrated to crash risk (downward jumps)
lambda_j <- 0.65     # Avg 0.65 jumps/year
mu_j <- -0.14        # Mean log-jump (-14%)
sigma_j <- 0.09      # Jump-size volatility (9%)

p_bsm <- bsm_put(S0, K, T_mat, r_rf, sigma_diff, q_div)
p_pde <- cn_pde_put(S0, K, T_mat, r_rf, sigma_diff, q_div)
p_mc <- mc_bsm_put(S0, K, T_mat, r_rf, sigma_diff, q_div, n_paths = 100000)
p_mjd <- merton_jd_put(S0, K, T_mat, r_rf, sigma_diff, lambda_j, mu_j, sigma_j, q_div)

crash_premium_usd <- p_mjd - p_bsm
crash_premium_pct <- (p_mjd / p_bsm - 1.0) * 100

cat("\n===================================================================\n")
cat(" BENCHMARK: 6-MONTH 5% OTM PROTECTIVE PUT (S0=$681.69, K=$647.60) \n")
cat("===================================================================\n\n")

df_bench <- data.frame(
  Model = c(
    "1. Analytical Black-Scholes-Merton",
    "2. Crank-Nicolson PDE (theta = 0.5)",
    "3. Antithetic Monte Carlo (100k paths)",
    "4. Merton Jump-Diffusion (Crash Risk)"
  ),
  Put_Price = sprintf("$%.2f", c(p_bsm, p_pde, p_mc["price"], p_mjd)),
  Implied_Vol = sprintf("%.2f%%", c(
    implied_vol_put(p_bsm, S0, K, T_mat, r_rf, q_div),
    implied_vol_put(p_pde, S0, K, T_mat, r_rf, q_div),
    implied_vol_put(p_mc["price"], S0, K, T_mat, r_rf, q_div),
    implied_vol_put(p_mjd, S0, K, T_mat, r_rf, q_div)
  ) * 100),
  Diff_vs_BSM = c(
    "Baseline",
    sprintf("%+.2f%%", (p_pde / p_bsm - 1) * 100),
    sprintf("%+.2f%% (SE $%.2f)", (p_mc["price"] / p_bsm - 1) * 100, p_mc["se"]),
    sprintf("+$%.2f (%+.1f%%)", crash_premium_usd, crash_premium_pct)
  )
)
print(df_bench, row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. Skew Across Strikes (80% to 110% Moneyness) & Visualization
# ------------------------------------------------------------------------------

moneyness_grid <- seq(0.80, 1.10, by = 0.025)
strike_grid <- S0 * moneyness_grid

prices_bsm_grid <- sapply(strike_grid, function(k_i) bsm_put(S0, k_i, T_mat, r_rf, sigma_diff, q_div))
prices_mjd_grid <- sapply(strike_grid, function(k_i) merton_jd_put(S0, k_i, T_mat, r_rf, sigma_diff, lambda_j, mu_j, sigma_j, q_div))

iv_bsm_grid <- rep(sigma_diff, length(strike_grid))
iv_mjd_grid <- mapply(function(p_i, k_i) implied_vol_put(p_i, S0, k_i, T_mat, r_rf, q_div),
                      prices_mjd_grid, strike_grid)

df_skew <- data.frame(
  Moneyness = rep(moneyness_grid, 2),
  Strike = rep(strike_grid, 2),
  Model = factor(
    rep(c(
      "Black-Scholes-Merton (Diffusion Only)",
      "Merton Jump-Diffusion (Diffusion + Jumps)"
    ), each = length(strike_grid)),
    levels = c(
      "Merton Jump-Diffusion (Diffusion + Jumps)",
      "Black-Scholes-Merton (Diffusion Only)"
    )
  ),
  Price = c(prices_bsm_grid, prices_mjd_grid),
  IV = c(iv_bsm_grid, iv_mjd_grid)
)

# Print Skew Summary Table at key moneyness levels
cat("\n===================================================================\n")
cat(" CRASH SKEW ACROSS STRIKES (80% DEEP OTM -> 105% ITM) \n")
cat("===================================================================\n\n")

sel_idx <- c(1, 3, 5, 7, 9, 11)
df_skew_tab <- data.frame(
  Moneyness = sprintf("%.0f%%", moneyness_grid[sel_idx] * 100),
  Strike = sprintf("$%.2f", strike_grid[sel_idx]),
  BSM_Price = sprintf("$%.2f", prices_bsm_grid[sel_idx]),
  MJD_Price = sprintf("$%.2f", prices_mjd_grid[sel_idx]),
  Jump_Prem = sprintf("%+.1f%%", (prices_mjd_grid[sel_idx] / prices_bsm_grid[sel_idx] - 1) * 100),
  BSM_IV = sprintf("%.2f%%", iv_bsm_grid[sel_idx] * 100),
  MJD_IV = sprintf("%.2f%%", iv_mjd_grid[sel_idx] * 100)
)
print(df_skew_tab, row.names = FALSE)

# 2-Panel Plot
df_panel1 <- df_skew
df_panel1$Panel <- "1. Protective Put Price ($) Across Strikes"
df_panel1$Val <- df_panel1$Price

df_panel2 <- df_skew
df_panel2$Panel <- "2. Implied Volatility Skew (%)"
df_panel2$Val <- df_panel2$IV * 100

df_plot_mjd <- rbind(df_panel1, df_panel2)

p_mjd <- ggplot(df_plot_mjd, aes(x = Moneyness, y = Val, color = Model, linetype = Model)) +
  geom_line(linewidth = 1.15) +
  geom_vline(xintercept = 0.95, color = "#111827", linetype = "dotted", linewidth = 0.8) +
  facet_wrap(~ Panel, scales = "free_y", ncol = 1) +
  scale_x_continuous(labels = percent_format(accuracy = 1), breaks = seq(0.80, 1.10, by = 0.05)) +
  scale_color_manual(values = c(
    "Merton Jump-Diffusion (Diffusion + Jumps)" = "#DC2626",
    "Black-Scholes-Merton (Diffusion Only)" = "#2563EB"
  )) +
  scale_linetype_manual(values = c(
    "Merton Jump-Diffusion (Diffusion + Jumps)" = "solid",
    "Black-Scholes-Merton (Diffusion Only)" = "dashed"
  )) +
  labs(
    title = "The Price of Crash Risk: Black-Scholes PDE vs. Merton Jump-Diffusion",
    subtitle = sprintf(
      "6-Month Put Options (S0 = $%.2f, Diffusion Vol = %.2f%%) | Dotted line: 5%% OTM Benchmark (K = $%.2f)",
      S0, sigma_diff * 100, K
    ),
    x = "Option Moneyness (Strike / Spot)",
    y = NULL,
    caption = "Beyond Point Estimates #8 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(
    color = guide_legend(nrow = 1),
    linetype = guide_legend(nrow = 1)
  )

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig10_crash_skew_merton_bsm.png")
ggsave(out_fig, plot = p_mjd, width = 9.5, height = 7.0, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))
