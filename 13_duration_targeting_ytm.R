
#' =============================================================================
#' File: 13_duration_targeting_ytm.R
#' Module: Beyond YTM — 4-Component Return Decomposition & Duration Targeting
#' Description:
#'   1. Implements Ilmanen's 4-component expected return decomposition
#'      (Yield Income, Rolldown, Value of Convexity, Duration Impact of Rate View)
#'      across a stylized upward-sloping zero-coupon curve (1Y to 10Y).
#'   2. Implements the Leibowitz, Bova & Kogelman (2014) Trendline Duration (D_TL)
#'      model for a Duration-Targeted (DT) portfolio (D = 5, Y0 = 4.0%),
#'      verifying statistical immunization at N = 2D - 1 = 9 years.
#'   3. Runs a 1,000-path Random Walk Monte Carlo (sigma_y = 100 bps/yr) with
#'      exact annual bond repricing to measure multi-year return stabilization.
#'   4. Exports 2-panel chart 'vignettes/fig12_duration_targeting_ytm.png'.
#' =============================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")
if (!requireNamespace("gridExtra", quietly = TRUE)) install.packages("gridExtra")

library(ggplot2)
library(scales)
library(gridExtra)

theme_quant <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = 13.5, color = "#111827", margin = margin(b = 5)),
      plot.subtitle = element_text(size = 10, color = "#4B5563", margin = margin(b = 12)),
      plot.caption = element_text(size = 8.5, color = "#9CA3AF", margin = margin(t = 10)),
      axis.title = element_text(face = "bold", size = 10, color = "#374151"),
      axis.text = element_text(color = "#4B5563", size = 9),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#F3F4F6", linewidth = 0.6),
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.position = "bottom"
    )
}

# ------------------------------------------------------------------------------
# PART A: 4-Component Expected Return Decomposition (1-Year Horizon)
# ------------------------------------------------------------------------------

# Stylized upward-sloping zero-coupon spot curve (annual compounding)
curve_mat <- 1:10
curve_yld <- c(0.0320, 0.0355, 0.0385, 0.0410, 0.0430, 0.0445, 0.0457, 0.0466, 0.0473, 0.0478)
target_mats <- c(2, 3, 5, 7, 10)

sigma_y_bps <- 0.0085  # 85 bps annual yield volatility
rate_view_dy <- 0.0025 # +25 bps expected parallel rate hike over 1 year

decomp_list <- lapply(target_mats, function(M) {
  y_M <- curve_yld[M]
  y_M1 <- curve_yld[M - 1]
  
  # 1. Yield Income (starting YTM)
  yield_inc <- y_M
  
  # 2. Rolldown Return (1-year return if curve stays completely unchanged)
  # P0 = (1 + y_M)^(-M), P1_unchanged = (1 + y_{M-1})^(-(M-1))
  ret_unchanged <- ((1 + y_M)^M) / ((1 + y_M1)^(M - 1)) - 1.0
  rolldown_ret <- ret_unchanged - yield_inc
  rolling_yield <- ret_unchanged
  
  # Horizon (M - 1) Modified Duration & Convexity at end of year 1
  D_hor <- (M - 1) / (1 + y_M1)
  C_hor <- (M - 1) * M / ((1 + y_M1)^2)
  
  # 3. Value of Convexity: 0.5 * C_hor * sigma_y^2 * (1 + rolling_yield)
  conv_val <- 0.5 * C_hor * (sigma_y_bps^2) * (1 + rolling_yield)
  
  # 4. Duration Impact of Rate View: -D_hor * E[dy] * (1 + rolling_yield)
  dur_impact <- -D_hor * rate_view_dy * (1 + rolling_yield)
  
  total_exp_ret <- yield_inc + rolldown_ret + conv_val + dur_impact
  
  data.frame(
    Maturity = paste0(M, "Y"),
    M_num = M,
    YTM = yield_inc,
    Rolldown = rolldown_ret,
    Rolling_Yield = rolling_yield,
    Convexity_Val = conv_val,
    Rate_View_Imp = dur_impact,
    Expected_Ret = total_exp_ret
  )
})

df_decomp <- do.call(rbind, decomp_list)

cat("\n===================================================================\n")
cat(" PART A: 4-COMPONENT EXPECTED RETURN DECOMPOSITION (1-YR HORIZON) \n")
cat(" (Assumptions: sigma_y = 85 bps/yr, Base View = +25 bps Parallel) \n")
cat("===================================================================\n\n")

df_decomp_print <- data.frame(
  Maturity = df_decomp$Maturity,
  YTM = sprintf("%.2f%%", df_decomp$YTM * 100),
  Rolldown = sprintf("%+.2f%%", df_decomp$Rolldown * 100),
  Rolling_Yld = sprintf("%.2f%%", df_decomp$Rolling_Yield * 100),
  Convexity = sprintf("%+.2f%%", df_decomp$Convexity_Val * 100),
  Rate_View_25 = sprintf("%+.2f%%", df_decomp$Rate_View_Imp * 100),
  Total_Exp_Ret = sprintf("%.2f%%", df_decomp$Expected_Ret * 100)
)
print(df_decomp_print, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART B: Leibowitz, Bova & Kogelman (2014) Duration Targeting Trendline Model
# ------------------------------------------------------------------------------

D_target <- 5      # 5-year constant duration target (zero-coupon bond)
Y0 <- 0.040        # 4.00% initial yield
sigma_rw <- 0.010  # 100 bps annual random walk yield volatility
horizons <- 1:15

# Analytical Trendline Duration: D_TL = (D - 1)/N - (N - 1)/(2N)
dur_factor <- (D_target - 1) / horizons
acc_factor <- (horizons - 1) / (2 * horizons)
D_TL <- dur_factor - acc_factor

# Trendline Volatility: |D_TL| * sqrt(N) * sigma_rw
TL_vol <- abs(D_TL) * sqrt(horizons) * sigma_rw

cat("\n===================================================================\n")
cat(" PART B: DURATION TARGETING TRENDLINE MODEL (D = 5, Y0 = 4.00%) \n")
cat("===================================================================\n\n")

df_tl_tab <- data.frame(
  Horizon_N = horizons,
  Dur_Factor = round(dur_factor, 3),
  Acc_Factor = round(acc_factor, 3),
  D_TL = round(D_TL, 3),
  Total_Yld_SD = sprintf("%.2f%%", sqrt(horizons) * sigma_rw * 100),
  TL_Vol = sprintf("%.2f%%", TL_vol * 100)
)
print(df_tl_tab, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART C: Exact Repricing Simulation (Trendlines + 1,000 Random Walk Paths)
# ------------------------------------------------------------------------------

simulate_dt_path <- function(yield_path, D = 5) {
  # yield_path has length N + 1 (from t = 0 to t = N)
  N <- length(yield_path) - 1
  wealth <- numeric(N + 1)
  wealth[1] <- 1.0
  for (t in 1:N) {
    y_prev <- yield_path[t]
    y_curr <- yield_path[t + 1]
    # Exact 1-year total return of a D-year zero-coupon bond aging to (D - 1)
    r_t <- ((1 + y_prev)^D) / ((1 + y_curr)^(D - 1)) - 1.0
    wealth[t + 1] <- wealth[t] * (1 + r_t)
  }
  # Annualized geometric return at each horizon N = 1 .. N
  cagr_by_h <- (wealth[-1])^(1 / (1:N)) - 1.0
  return(cagr_by_h)
}

# 1. Deterministic Trendlines: +30 bps/yr Rising vs. -25 bps/yr Falling
N_max <- 15
y_rising <- Y0 + 0.0030 * (0:N_max)
y_falling <- pmax(Y0 - 0.0025 * (0:N_max), 0.0025)

cagr_rising <- simulate_dt_path(y_rising, D = D_target)
cagr_falling <- simulate_dt_path(y_falling, D = D_target)

# 2. 1,000-Path Random Walk Monte Carlo (sigma_rw = 100 bps/yr)
set.seed(42)
n_mc <- 1000
mc_cagr <- matrix(NA_real_, nrow = n_mc, ncol = N_max)

for (i in 1:n_mc) {
  shocks <- rnorm(N_max, mean = 0, sd = sigma_rw)
  y_path <- numeric(N_max + 1)
  y_path[1] <- Y0
  for (t in 1:N_max) {
    y_path[t + 1] <- max(y_path[t] + shocks[t], 0.001)
  }
  mc_cagr[i, ] <- simulate_dt_path(y_path, D = D_target)
}

mc_mean <- colMeans(mc_cagr)
mc_sd <- apply(mc_cagr, 2, sd)
mc_p10 <- apply(mc_cagr, 2, quantile, probs = 0.10)
mc_p90 <- apply(mc_cagr, 2, quantile, probs = 0.90)

cat("\n===================================================================\n")
cat(" PART C: MONTE CARLO DT CONVERGENCE (1,000 RANDOM WALK PATHS) \n")
cat(" (D = 5, Y0 = 4.00%, Annual Yield Vol = 100 bps) \n")
cat("===================================================================\n\n")

sel_h <- c(1, 2, 3, 5, 7, 9, 12, 15)
df_mc_tab <- data.frame(
  Horizon = paste0(sel_h, "Y"),
  Rising_Path = sprintf("%.2f%%", cagr_rising[sel_h] * 100),
  Falling_Path = sprintf("%.2f%%", cagr_falling[sel_h] * 100),
  MC_Mean_Ret = sprintf("%.2f%%", mc_mean[sel_h] * 100),
  MC_Total_SD = sprintf("%.2f%%", mc_sd[sel_h] * 100),
  Naive_D_Vol = sprintf("%.2f%%", (D_target * sigma_rw / sqrt(sel_h)) * 100)
)
print(df_mc_tab, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART D: 2-Panel Publication Chart
# ------------------------------------------------------------------------------

# Panel 1: Stacked components for 4-Component Decomposition
df_p1 <- data.frame(
  Maturity = factor(rep(df_decomp$Maturity, 4), levels = df_decomp$Maturity),
  Component = factor(
    rep(c(
      "1. Yield Income (YTM)",
      "2. Rolldown Return",
      "3. Value of Convexity",
      "4. Rate View (+25 bps)"
    ), each = nrow(df_decomp)),
    levels = c(
      "1. Yield Income (YTM)",
      "2. Rolldown Return",
      "3. Value of Convexity",
      "4. Rate View (+25 bps)"
    )
  ),
  Value = c(df_decomp$YTM, df_decomp$Rolldown, df_decomp$Convexity_Val, df_decomp$Rate_View_Imp) * 100
)

df_tot_p1 <- data.frame(
  Maturity = factor(df_decomp$Maturity, levels = df_decomp$Maturity),
  Total = df_decomp$Expected_Ret * 100
)

p1 <- ggplot() +
  geom_bar(data = df_p1, aes(x = Maturity, y = Value, fill = Component), stat = "identity", width = 0.62) +
  geom_point(data = df_tot_p1, aes(x = Maturity, y = Total), color = "#111827", size = 3.0) +
  geom_line(data = df_tot_p1, aes(x = Maturity, y = Total, group = 1), color = "#111827", linewidth = 0.85, linetype = "dashed") +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.5) +
  scale_fill_manual(values = c(
    "1. Yield Income (YTM)" = "#1E3A8A",
    "2. Rolldown Return" = "#059669",
    "3. Value of Convexity" = "#F59E0B",
    "4. Rate View (+25 bps)" = "#DC2626"
  )) +
  labs(
    title = "Beyond YTM: 4-Component Expected Bond Return Decomposition (1-Year Horizon)",
    subtitle = "Black dashed line = Total Expected Return (sigma_y = 85 bps, +25 bps parallel rate hike view)",
    x = "Zero-Coupon Bond Maturity",
    y = "Return Contribution (%)",
    fill = NULL
  ) +
  theme_quant() +
  guides(fill = guide_legend(nrow = 1))

# Panel 2: Duration Targeting Convergence at N = 2D - 1 = 9
df_p2 <- data.frame(
  Horizon = horizons,
  Rising = cagr_rising * 100,
  Falling = cagr_falling * 100,
  MC_Mean = mc_mean * 100,
  MC_P10 = mc_p10 * 100,
  MC_P90 = mc_p90 * 100
)

p2 <- ggplot(df_p2, aes(x = Horizon)) +
  geom_ribbon(aes(ymin = MC_P10, ymax = MC_P90, fill = "Monte Carlo 10th-90th Pct (1,000 Paths)"), alpha = 0.22) +
  geom_hline(yintercept = Y0 * 100, color = "#111827", linetype = "dotted", linewidth = 0.85) +
  geom_vline(xintercept = 2 * D_target - 1, color = "#374151", linetype = "dashed", linewidth = 0.8) +
  geom_line(aes(y = Rising, color = "Rising Rates (+30 bps/yr)"), linewidth = 1.15) +
  geom_line(aes(y = Falling, color = "Falling Rates (-25 bps/yr)"), linewidth = 1.15) +
  geom_line(aes(y = MC_Mean, color = "MC Mean Annualized Return"), linewidth = 0.9, linetype = "dashed") +
  annotate("text", x = 9.2, y = 5.4, label = "Effective Maturity\nN = 2D - 1 = 9 yrs\n(D_TL = 0)",
           hjust = 0, size = 3.2, fontface = "bold", color = "#111827") +
  scale_x_continuous(breaks = 1:15) +
  scale_color_manual(name = NULL, values = c(
    "Rising Rates (+30 bps/yr)" = "#DC2626",
    "Falling Rates (-25 bps/yr)" = "#2563EB",
    "MC Mean Annualized Return" = "#111827"
  )) +
  scale_fill_manual(name = NULL, values = c(
    "Monte Carlo 10th-90th Pct (1,000 Paths)" = "#64748B"
  )) +
  labs(
    title = "Duration Targeting (D = 5, Y0 = 4.00%): Convergence Back to Starting Yield",
    subtitle = "At N = 2D - 1 = 9 years, price effects & reinvestment accruals cancel out (statistical immunization)",
    x = "Investment Horizon N (Years)",
    y = "Annualized Return (%)",
    caption = "Beyond Point Estimates #10 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(color = guide_legend(nrow = 1), fill = guide_legend(nrow = 1))

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig12_duration_targeting_ytm.png")
g_combined <- grid.arrange(p1, p2, ncol = 1, heights = c(1.0, 1.05))
ggsave(out_fig, plot = g_combined, width = 9.8, height = 8.4, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))

