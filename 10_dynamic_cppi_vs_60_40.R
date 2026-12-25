#' =============================================================================
#' File: 10_dynamic_cppi_vs_60_40.R
#' Module: Dynamic CPPI vs. Static 60/40 & Cash-Lock / Gap-Risk Diagnostics
#' Description:
#'   1. Simulates a 7-year market path featuring both a sharp V-shaped equity
#'      crash (2020-style) and a correlated equity/bond sell-off (2022-style).
#'   2. Compares Dynamic CPPI (m = 3, 85% floor), Static 60/40 (monthly rebal),
#'      and 100% Equity on terminal wealth, CAGR, Vol, Sharpe, and Max Drawdown.
#'   3. Runs a 500-path Monte Carlo with Merton-style jumps to measure
#'      5th-percentile tail wealth, Cash-Lock frequency, and Gap-Breach rate.
#'   4. Exports 2-panel chart 'vignettes/fig9_cppi_vs_60_40.png'.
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
# Helper: Performance Diagnostics
# ------------------------------------------------------------------------------

calc_perf_metrics <- function(wealth, rf_annual = 0.025, days_per_year = 252) {
  n_days <- length(wealth) - 1
  years <- n_days / days_per_year
  rets <- diff(wealth) / head(wealth, -1)
  term_val <- tail(wealth, 1)
  cagr <- term_val^(1 / years) - 1
  ann_vol <- sd(rets) * sqrt(days_per_year)
  sharpe <- (cagr - rf_annual) / ann_vol
  running_max <- cummax(wealth)
  drawdowns <- (wealth - running_max) / running_max
  max_dd <- min(drawdowns)
  
  c(
    Terminal = term_val,
    CAGR = cagr,
    Ann_Vol = ann_vol,
    Sharpe = sharpe,
    Max_DD = max_dd
  )
}

# ------------------------------------------------------------------------------
# Helper: Strategy Simulators
# ------------------------------------------------------------------------------

run_cppi <- function(r_eq, r_cash, m = 3.0, floor_pct = 0.85, max_lev = 1.0) {
  n <- length(r_eq)
  V <- numeric(n + 1)
  F_floor <- numeric(n + 1)
  w_eq <- numeric(n + 1)
  V[1] <- 1.0
  F_floor[1] <- floor_pct
  
  for (t in 1:n) {
    cushion <- max(V[t] - F_floor[t], 0.0)
    expo <- min(m * cushion, max_lev * V[t])
    w_t <- if (V[t] > 0) expo / V[t] else 0.0
    w_eq[t] <- w_t
    V[t + 1] <- V[t] * (1.0 + w_t * r_eq[t] + (1.0 - w_t) * r_cash[t])
    F_floor[t + 1] <- F_floor[t] * (1.0 + r_cash[t])
  }
  
  w_eq[n + 1] <- min(m * max(V[n + 1] - F_floor[n + 1], 0.0), max_lev * V[n + 1]) / max(V[n + 1], 1e-8)
  list(wealth = V, floor = F_floor, w_eq = w_eq)
}

run_static_60_40 <- function(r_eq, r_bond, w_target = 0.60, rebal_freq = 21) {
  n <- length(r_eq)
  V <- numeric(n + 1)
  w_eq_hist <- numeric(n + 1)
  V[1] <- 1.0
  val_eq <- w_target
  val_bond <- 1.0 - w_target
  w_eq_hist[1] <- w_target
  
  for (t in 1:n) {
    val_eq <- val_eq * (1.0 + r_eq[t])
    val_bond <- val_bond * (1.0 + r_bond[t])
    V[t + 1] <- val_eq + val_bond
    if (t %% rebal_freq == 0) {
      val_eq <- w_target * V[t + 1]
      val_bond <- (1.0 - w_target) * V[t + 1]
    }
    w_eq_hist[t + 1] <- val_eq / V[t + 1]
  }
  
  list(wealth = V, w_eq = w_eq_hist)
}

# ------------------------------------------------------------------------------
# PART A: 7-Year Dual-Crisis Path (2020-Style Crash + 2022-Style Bond Sell-off)
# ------------------------------------------------------------------------------

set.seed(2025)
n_years <- 7
n_days <- n_years * 252
dt <- 1 / 252
rf <- 0.025

# Base daily returns
r_eq_sim <- rnorm(n_days, mean = 0.105 * dt, sd = 0.165 * sqrt(dt))
r_bond_sim <- rnorm(n_days, mean = 0.038 * dt, sd = 0.055 * sqrt(dt))
r_cash_sim <- rep(rf * dt, n_days)

# Inject Crisis 1 (Sharp Equity Crash around Year 1.2, followed by recovery)
r_eq_sim[290:320] <- rnorm(31, mean = -0.011, sd = 0.028) # ~ -30% drawdown
r_bond_sim[290:320] <- rnorm(31, mean = 0.0012, sd = 0.006) # Flight to safety
r_eq_sim[321:400] <- rnorm(80, mean = 0.0040, sd = 0.016) # V-shaped rebound

# Inject Crisis 2 (Inflation / Rate-Hike Sell-off around Year 3.4: BOTH fall)
r_eq_sim[840:1010] <- rnorm(171, mean = -0.0014, sd = 0.014) # Prolonged bear market
r_bond_sim[840:1010] <- rnorm(171, mean = -0.0009, sd = 0.006) # Bond sell-off (~ -15%)

# Run strategies
res_cppi <- run_cppi(r_eq_sim, r_cash_sim, m = 3.0, floor_pct = 0.85, max_lev = 1.0)
res_60_40 <- run_static_60_40(r_eq_sim, r_bond_sim, w_target = 0.60, rebal_freq = 21)
wealth_eq <- c(1.0, cumprod(1.0 + r_eq_sim))

perf_mat <- rbind(
  "Dynamic CPPI (m=3, 85% Floor)" = calc_perf_metrics(res_cppi$wealth, rf),
  "Static 60/40 (Monthly Rebal)" = calc_perf_metrics(res_60_40$wealth, rf),
  "100% Equity (Buy & Hold)" = calc_perf_metrics(wealth_eq, rf)
)

cat("\n===================================================================\n")
cat(" PART A: 7-YEAR DUAL-CRISIS REGIME COMPARISON ($1.00 INITIAL BASE) \n")
cat("===================================================================\n\n")

df_perf <- data.frame(
  Strategy = rownames(perf_mat),
  Terminal_Value = sprintf("$%.2f", perf_mat[, "Terminal"]),
  CAGR = sprintf("%.2f%%", perf_mat[, "CAGR"] * 100),
  Ann_Vol = sprintf("%.2f%%", perf_mat[, "Ann_Vol"] * 100),
  Sharpe = sprintf("%.2f", perf_mat[, "Sharpe"]),
  Max_Drawdown = sprintf("%.2f%%", perf_mat[, "Max_DD"] * 100)
)
print(df_perf, row.names = FALSE)
cat(sprintf(
  "\nCPPI Floor Breaches in Dual-Crisis Path: %d days (Min Cushion: $%.4f)\n",
  sum(res_cppi$wealth < res_cppi$floor),
  min(res_cppi$wealth - res_cppi$floor)
))

# ------------------------------------------------------------------------------
# PART B: 500-Path Monte Carlo with Jump Risk (5-Year Horizon)
# ------------------------------------------------------------------------------

set.seed(101)
n_mc <- 500
mc_days <- 5 * 252
lambda_j <- 0.50 # Avg 0.5 jumps per year
mu_j <- -0.18    # Mean jump size -18%
sd_j <- 0.06

mc_term_cppi <- numeric(n_mc)
mc_term_6040 <- numeric(n_mc)
mc_dd_cppi <- numeric(n_mc)
mc_dd_6040 <- numeric(n_mc)
mc_cashlock <- logical(n_mc)
mc_breach <- logical(n_mc)

for (i in 1:n_mc) {
  # Equity with jumps
  z_e <- rnorm(mc_days)
  n_j <- rpois(mc_days, lambda = lambda_j * dt)
  j_shock <- ifelse(n_j > 0, rnorm(mc_days, mean = mu_j * n_j, sd = sd_j * sqrt(pmax(n_j, 1))), 0.0)
  r_e_mc <- pmax(exp((0.09 - 0.5 * 0.16^2) * dt + 0.16 * sqrt(dt) * z_e + j_shock) - 1.0, -0.95)
  
  # Bonds (slightly negatively correlated in normal times)
  r_b_mc <- rnorm(mc_days, mean = 0.035 * dt, sd = 0.05 * sqrt(dt))
  r_c_mc <- rep(rf * dt, mc_days)
  
  out_c <- run_cppi(r_e_mc, r_c_mc, m = 3.0, floor_pct = 0.85, max_lev = 1.0)
  out_s <- run_static_60_40(r_e_mc, r_b_mc, w_target = 0.60, rebal_freq = 21)
  
  mc_term_cppi[i] <- tail(out_c$wealth, 1)
  mc_term_6040[i] <- tail(out_s$wealth, 1)
  mc_dd_cppi[i] <- min((out_c$wealth - cummax(out_c$wealth)) / cummax(out_c$wealth))
  mc_dd_6040[i] <- min((out_s$wealth - cummax(out_s$wealth)) / cummax(out_s$wealth))
  
  # Cash-lock: equity weight falls below 5% at any point (cushion < ~1.67%)
  mc_cashlock[i] <- any(out_c$w_eq < 0.05)
  mc_breach[i] <- any(out_c$wealth < out_c$floor)
}

cat("\n===================================================================\n")
cat(" PART B: 500-PATH MONTE CARLO WITH JUMP RISK (5-YEAR HORIZON) \n")
cat("===================================================================\n\n")

df_mc <- data.frame(
  Strategy = c("Dynamic CPPI (m=3, 85% Floor)", "Static 60/40"),
  Mean_Terminal = sprintf("$%.2f", c(mean(mc_term_cppi), mean(mc_term_6040))),
  Median_Terminal = sprintf("$%.2f", c(median(mc_term_cppi), median(mc_term_6040))),
  P5_Worst_Tail = sprintf("$%.2f", c(quantile(mc_term_cppi, 0.05), quantile(mc_term_6040, 0.05))),
  Median_Max_DD = sprintf("%.2f%%", c(median(mc_dd_cppi), median(mc_dd_6040)) * 100),
  P95_Worst_Max_DD = sprintf("%.2f%%", c(quantile(mc_dd_cppi, 0.05), quantile(mc_dd_6040, 0.05)) * 100)
)
print(df_mc, row.names = FALSE)
cat(sprintf(
  "\nCPPI Cash-Lock Rate (w_eq < 5%%): %.1f%% | Floor Breach Rate (Gap Risk): %.1f%%\n",
  mean(mc_cashlock) * 100,
  mean(mc_breach) * 100
))

# ------------------------------------------------------------------------------
# PART C: 2-Panel Publication Chart (Wealth Paths + Dynamic Equity Weights)
# ------------------------------------------------------------------------------

years_axis <- seq(0, n_years, length.out = n_days + 1)

df_wealth <- data.frame(
  Year = rep(years_axis, 4),
  Value = c(res_cppi$wealth, res_60_40$wealth, wealth_eq, res_cppi$floor),
  Strategy = factor(
    rep(c(
      "Dynamic CPPI (m=3, 85% Floor)",
      "Static 60/40 (Monthly Rebal)",
      "100% Equity",
      "CPPI Solvency Floor (85% + rf)"
    ), each = n_days + 1),
    levels = c(
      "Dynamic CPPI (m=3, 85% Floor)",
      "Static 60/40 (Monthly Rebal)",
      "100% Equity",
      "CPPI Solvency Floor (85% + rf)"
    )
  ),
  Panel = "1. Portfolio Wealth ($1.00 Base) vs. Solvency Floor"
)

df_weights <- data.frame(
  Year = rep(years_axis, 2),
  Value = c(res_cppi$w_eq * 100, res_60_40$w_eq * 100),
  Strategy = factor(
    rep(c(
      "Dynamic CPPI (m=3, 85% Floor)",
      "Static 60/40 (Monthly Rebal)"
    ), each = n_days + 1),
    levels = c(
      "Dynamic CPPI (m=3, 85% Floor)",
      "Static 60/40 (Monthly Rebal)",
      "100% Equity",
      "CPPI Solvency Floor (85% + rf)"
    )
  ),
  Panel = "2. Dynamic Equity Exposure (%)"
)

df_combined <- rbind(df_wealth, df_weights)

p_cppi <- ggplot(df_combined, aes(x = Year, y = Value, color = Strategy, linetype = Strategy)) +
  geom_line(linewidth = 0.95) +
  facet_wrap(~ Panel, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = 0:n_years, labels = paste0("Y", 0:n_years)) +
  scale_color_manual(values = c(
    "Dynamic CPPI (m=3, 85% Floor)" = "#1E3A8A",
    "Static 60/40 (Monthly Rebal)" = "#DC2626",
    "100% Equity" = "#94A3B8",
    "CPPI Solvency Floor (85% + rf)" = "#111827"
  )) +
  scale_linetype_manual(values = c(
    "Dynamic CPPI (m=3, 85% Floor)" = "solid",
    "Static 60/40 (Monthly Rebal)" = "solid",
    "100% Equity" = "dashed",
    "CPPI Solvency Floor (85% + rf)" = "dotted"
  )) +
  labs(
    title = "Convex vs. Concave Risk Control: Dynamic CPPI vs. Static 60/40",
    subtitle = "CPPI cuts equity exposure dynamically during drawdowns to defend the floor, while 60/40 rebalances into falling markets",
    x = "Investment Horizon (Years)",
    y = NULL,
    caption = "Beyond Point Estimates #7 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(
    color = guide_legend(nrow = 2, byrow = TRUE),
    linetype = guide_legend(nrow = 2, byrow = TRUE)
  )

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig9_cppi_vs_60_40.png")
ggsave(out_fig, plot = p_cppi, width = 9.8, height = 7.2, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))

