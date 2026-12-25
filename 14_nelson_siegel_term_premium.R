#' =============================================================================
#' File: 14_nelson_siegel_term_premium.R
#' Module: Beyond the Expectations Hypothesis — Nelson-Siegel, Carry & Inversion
#' Description:
#'   1. Implements stable 3-factor Nelson-Siegel fitting via grid search over
#'      scale parameter theta + exact OLS for (beta0, beta1, beta2) across
#'      three yield curve regimes: Steep, Flat, and Inverted.
#'   2. Derives instantaneous forward curves, 1-year Carry + Rolldown, and
#'      Breakeven Yield Cushions across 2Y, 5Y, and 10Y maturities.
#'   3. Runs a Campbell-Shiller (1991) regression test on a simulated dynamic
#'      term-structure model with time-varying term premia to demonstrate why
#'      slope forecasts diverge from the Pure Expectations Hypothesis.
#'   4. Exports 2-panel chart 'vignettes/fig13_nelson_siegel_term_premium.png'.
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
# 1. Stable 3-Factor Nelson-Siegel Estimator (Grid over theta + Exact OLS)
# ------------------------------------------------------------------------------

ns_loadings <- function(tau, theta) {
  x <- tau / theta
  L1 <- ifelse(tau == 0, 1.0, (1 - exp(-x)) / x)
  L2 <- L1 - exp(-x)
  cbind(1, L1, L2)
}

ns_forward_rate <- function(tau, beta, theta) {
  x <- tau / theta
  beta[1] + beta[2] * exp(-x) + beta[3] * x * exp(-x)
}

ns_spot_rate <- function(tau, beta, theta) {
  X <- ns_loadings(tau, theta)
  as.numeric(X %*% beta)
}

fit_nelson_siegel <- function(maturities, yields, theta_grid = seq(0.5, 5.0, by = 0.05)) {
  best_sse <- Inf
  best_model <- NULL
  for (th in theta_grid) {
    X <- ns_loadings(maturities, th)
    fit <- lm.fit(X, yields)
    sse <- sum(fit$residuals^2)
    if (sse < best_sse) {
      best_sse <- sse
      best_model <- list(
        beta = as.numeric(fit$coefficients),
        theta = th,
        rmse = sqrt(mean(fit$residuals^2)),
        r2 = 1 - sse / sum((yields - mean(yields))^2)
      )
    }
  }
  best_model
}

# ------------------------------------------------------------------------------
# PART A: Fit Three Stylized Market Regimes (Steep, Flat, Inverted)
# ------------------------------------------------------------------------------

obs_mat <- c(0.25, 0.5, 1, 2, 3, 5, 7, 10, 20, 30)
y_steep <- c(0.0250, 0.0272, 0.0305, 0.0345, 0.0372, 0.0410, 0.0435, 0.0458, 0.0480, 0.0486)
y_flat  <- c(0.0410, 0.0412, 0.0414, 0.0416, 0.0418, 0.0420, 0.0421, 0.0423, 0.0425, 0.0426)
y_inv   <- c(0.0525, 0.0510, 0.0485, 0.0445, 0.0420, 0.0398, 0.0392, 0.0395, 0.0412, 0.0418)

regimes <- list(
  "1. Steep Curve"    = y_steep,
  "2. Flat Curve"     = y_flat,
  "3. Inverted Curve" = y_inv
)

fits <- lapply(regimes, function(y_obs) fit_nelson_siegel(obs_mat, y_obs))

cat("\n===================================================================\n")
cat(" PART A: NELSON-SIEGEL 3-FACTOR FIT ACROSS CURVE REGIMES \n")
cat("===================================================================\n\n")

df_ns_tab <- do.call(rbind, lapply(names(fits), function(nm) {
  f <- fits[[nm]]
  data.frame(
    Regime = nm,
    Beta0_Lvl = sprintf("%.2f%%", f$beta[1] * 100),
    Beta1_Slp = sprintf("%+.2f%%", f$beta[2] * 100),
    Beta2_Crv = sprintf("%+.2f%%", f$beta[3] * 100),
    Theta = sprintf("%.2f", f$theta),
    Fit_RMSE = sprintf("%.2f bps", f$rmse * 10000),
    R_Squared = sprintf("%.4f", f$r2)
  )
}))
print(df_ns_tab, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART B: 1-Year Carry + Rolldown & Breakeven Yield Cushion (2Y, 5Y, 10Y)
# ------------------------------------------------------------------------------

# Using continuous compounding: P(tau) = exp(-y(tau) * tau)
# 1-Year Rolling Yield (if curve unchanged) = y(tau)*tau - y(tau-1)*(tau-1)
# Breakeven yield rise dy_be such that P(tau-1, y(tau-1)+dy_be) = P0 (0% return)
# => dy_be = Rolling_Yield / (tau - 1) (exact in continuous compounding!)

eval_mats <- c(2, 5, 10)

df_carry <- do.call(rbind, lapply(names(fits), function(nm) {
  f <- fits[[nm]]
  y_short <- ns_spot_rate(1.0, f$beta, f$theta)
  do.call(rbind, lapply(eval_mats, function(M) {
    y_M <- ns_spot_rate(M, f$beta, f$theta)
    y_M1 <- ns_spot_rate(M - 1, f$beta, f$theta)
    roll_yld <- M * y_M - (M - 1) * y_M1
    carry_ex <- y_M - y_short
    rolldown <- roll_yld - y_M
    be_cushion <- roll_yld / (M - 1)
    data.frame(
      Regime = nm,
      Tenor = paste0(M, "Y"),
      Spot_Yld = y_M,
      Carry_vs_1Y = carry_ex,
      Rolldown_1Y = rolldown,
      Rolling_Yld = roll_yld,
      Breakeven_bp = be_cushion * 10000
    )
  }))
}))

cat("\n===================================================================\n")
cat(" PART B: 1-YEAR CARRY, ROLLDOWN & BREAKEVEN CUSHION BY REGIME \n")
cat("===================================================================\n\n")

df_carry_print <- data.frame(
  Regime = df_carry$Regime,
  Tenor = df_carry$Tenor,
  Spot_Yld = sprintf("%.2f%%", df_carry$Spot_Yld * 100),
  Spread_vs_1Y = sprintf("%+.2f%%", df_carry$Carry_vs_1Y * 100),
  Rolldown = sprintf("%+.2f%%", df_carry$Rolldown_1Y * 100),
  Rolling_Yld = sprintf("%.2f%%", df_carry$Rolling_Yld * 100),
  Breakeven_bp = sprintf("+%.0f bps", df_carry$Breakeven_bp)
)
print(df_carry_print, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART C: Campbell-Shiller (1991) Regression Test with Time-Varying Term Premia
# ------------------------------------------------------------------------------

# Simulate 480 monthly observations (40 years) of:
# - Mean-reverting short rate r_t (AR1)
# - Persistent, time-varying term premium tp_t (AR1)
# - Long-term 5-year yield y5_t = E_t[avg(r)] + tp_t

set.seed(1991)
n_months <- 480
r_t <- numeric(n_months)
tp_t <- numeric(n_months)
r_bar <- 0.040; phi_r <- 0.96
tp_bar <- 0.008; phi_tp <- 0.94

r_t[1] <- r_bar
tp_t[1] <- tp_bar

for (t in 2:n_months) {
  r_t[t] <- r_bar + phi_r * (r_t[t - 1] - r_bar) + rnorm(1, 0, 0.0025)
  tp_t[t] <- tp_bar + phi_tp * (tp_t[t - 1] - tp_bar) + rnorm(1, 0, 0.0020)
}

n_long <- 60  # 5-year bond in months
m_short <- 12 # 1-year horizon in months

w_long <- (1 / n_long) * (1 - phi_r^n_long) / (1 - phi_r)
w_1y   <- (1 / m_short) * (1 - phi_r^m_short) / (1 - phi_r)

y1_t <- r_bar + w_1y * (r_t - r_bar)
y5_t <- r_bar + w_long * (r_t - r_bar) + tp_t

# Campbell-Shiller Long-Bond Yield Change Test (Eq. 2 in Campbell & Shiller 1991):
# y5_{t+12} - y5_t regressed on (12 / (60 - 12)) * (y5_t - y1_t)
# Pure Expectations Hypothesis predicts slope beta_CS == +1.0!
idx_t <- 1:(n_months - m_short)
idx_tm <- (1 + m_short):n_months

dy_long <- y5_t[idx_tm] - y5_t[idx_t]
cs_pred <- (m_short / (n_long - m_short)) * (y5_t[idx_t] - y1_t[idx_t])

cs_reg <- lm(dy_long ~ cs_pred)
cs_sum <- summary(cs_reg)

# Excess 1-year return on 5Y bond over 1Y bond:
hpr_5y <- 5 * y5_t[idx_t] - 4 * y5_t[idx_tm]
ex_ret <- hpr_5y - y1_t[idx_t]
spread_5_1 <- y5_t[idx_t] - y1_t[idx_t]

ex_reg <- lm(ex_ret ~ spread_5_1)
ex_sum <- summary(ex_reg)

cat("\n===================================================================\n")
cat(" PART C: CAMPBELL-SHILLER (1991) TEST WITH TIME-VARYING TERM PREMIA\n")
cat("===================================================================\n\n")
cat("1. Long-Rate Change Regression: d(y5) = a + b * [(1/4)*(y5 - y1)]\n")
cat("   Pure EH Prediction : b = +1.000\n")
cat(sprintf("   Empirical Estimate : b = %+.3f (SE = %.3f, R2 = %.3f)\n\n",
            coef(cs_reg)[2], cs_sum$coefficients[2, 2], cs_sum$r.squared))

cat("2. 1-Year Excess Bond Return Regression: (HPR_5Y - y1) = a + b * (y5 - y1)\n")
cat("   Pure EH Prediction : b = 0.000 (unforecastable excess returns)\n")
cat(sprintf("   Empirical Estimate : b = %+.3f (SE = %.3f, R2 = %.3f)\n",
            coef(ex_reg)[2], ex_sum$coefficients[2, 2], ex_sum$r.squared))

# ------------------------------------------------------------------------------
# PART D: 2-Panel Publication Chart
# ------------------------------------------------------------------------------

tau_dense <- seq(0.25, 20, by = 0.25)
df_curves <- do.call(rbind, lapply(names(fits), function(nm) {
  f <- fits[[nm]]
  data.frame(
    Maturity = rep(tau_dense, 2),
    Yield = c(
      ns_spot_rate(tau_dense, f$beta, f$theta),
      ns_forward_rate(tau_dense, f$beta, f$theta)
    ) * 100,
    Type = factor(
      rep(c("Spot Curve (Zero-Coupon)", "Instantaneous Forward Curve"), each = length(tau_dense)),
      levels = c("Spot Curve (Zero-Coupon)", "Instantaneous Forward Curve")
    ),
    Regime = nm
  )
}))

p1 <- ggplot(df_curves, aes(x = Maturity, y = Yield, color = Regime, linetype = Type)) +
  geom_line(linewidth = 1.05) +
  scale_color_manual(name = NULL, values = c(
    "1. Steep Curve"    = "#059669",
    "2. Flat Curve"     = "#64748B",
    "3. Inverted Curve" = "#DC2626"
  )) +
  scale_linetype_manual(name = NULL, values = c(
    "Spot Curve (Zero-Coupon)"    = "solid",
    "Instantaneous Forward Curve" = "dashed"
  )) +
  labs(
    title = "Nelson-Siegel Term Structure Regimes: Spot vs. Instantaneous Forward Curves",
    subtitle = "Forward curves amplify the signal: steep curves imply rising forwards, inverted curves imply falling forwards",
    x = "Maturity (Years)",
    y = "Yield (%)"
  ) +
  theme_quant() +
  guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))

df_carry$Tenor_f <- factor(df_carry$Tenor, levels = c("2Y", "5Y", "10Y"))

p2 <- ggplot(df_carry, aes(x = Tenor_f, y = Rolling_Yld * 100, fill = Regime)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.72), width = 0.62) +
  geom_text(
    aes(label = sprintf("%.2f%%\n(+%.0fbp BE)", Rolling_Yld * 100, Breakeven_bp)),
    position = position_dodge(width = 0.72),
    vjust = -0.35, size = 2.8, color = "#111827"
  ) +
  scale_fill_manual(name = NULL, values = c(
    "1. Steep Curve"    = "#059669",
    "2. Flat Curve"     = "#64748B",
    "3. Inverted Curve" = "#DC2626"
  )) +
  scale_y_continuous(limits = c(0, max(df_carry$Rolling_Yld * 100) * 1.25)) +
  labs(
    title = "1-Year Rolling Yield (Carry + Rolldown) & Breakeven Yield Cushion (BE)",
    subtitle = "Steep curves build a wide breakeven buffer; inverted curves shrink both carry and rate protection",
    x = "Bond Maturity",
    y = "1-Year Rolling Yield (%)",
    caption = "Beyond Point Estimates #11 | Ognjen Raketic"
  ) +
  theme_quant()

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig13_nelson_siegel_term_premium.png")
g_combined <- grid.arrange(p1, p2, ncol = 1, heights = c(1.05, 1.0))
ggsave(out_fig, plot = g_combined, width = 9.8, height = 8.4, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))