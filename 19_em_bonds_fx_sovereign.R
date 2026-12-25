#' =============================================================================
#' File: 19_em_bonds_fx_sovereign.R
#' Module: Emerging Market Bonds — FX Hedging Dilemma & Sovereign Spread Drivers
#' Description:
#'   1. Simulates 6,000 monthly returns under a 2-regime global risk model
#'      (88% Normal vs. 12% Global Risk-Off / VIX Spike) for:
#'      - EM Local-Currency Bonds (Unhedged = EM Rates + EMFX)
#'      - EM Local-Currency Bonds (FX-Hedged = EM Rates - CIP Negative Carry)
#'      - EM Hard-Currency Sovereign Bonds (USD EMBI-style = UST + Sov Spread)
#'   2. Quantifies how FX dominates unhedged volatility, how hedging cuts tail
#'      risk at the cost of negative CIP carry, and how Hard vs. Local behave
#'      in global risk-off regimes.
#'   3. Models asymmetric sovereign spread sensitivities (IMF 2021 / Comelli 2012)
#'      to Global Risk Appetite (VIX), Domestic Inflation, and GDP Growth.
#'   4. Exports 2-panel chart 'vignettes/fig18_em_bonds_fx_sovereign.png'.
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

hist_cvar <- function(x, alpha = 0.01) {
  q <- quantile(x, probs = alpha)
  -mean(x[x <= q])
}

# ------------------------------------------------------------------------------
# PART A: EM Local (Unhedged vs. FX-Hedged) & Hard Currency (EMBI) Simulation
# ------------------------------------------------------------------------------

set.seed(2020)
n_sim <- 6000
is_riskoff <- runif(n_sim) < 0.12

sim_mvn <- function(n, mu_vec, sd_vec, corr_mat) {
  L <- chol(corr_mat)
  Z <- matrix(rnorm(n * ncol(corr_mat)), ncol = ncol(corr_mat)) %*% L
  sweep(sweep(Z, 2, sd_vec, "*"), 2, mu_vec, "+")
}

# Underlying factors: c("EM_Rates", "EMFX", "EM_Hard_Spread", "US_Treasury")
# Normal regime: EM_Rates & Hard_Spread earn steady carry; EMFX drifts slightly positive
mu_norm <- c(0.0052, 0.0005, 0.0038, 0.0028)
sd_norm <- c(0.0115, 0.0210, 0.0120, 0.0110)
C_norm <- matrix(c(
  1.00,  0.25,  0.30,  0.45,
  0.25,  1.00,  0.40,  0.05,
  0.30,  0.40,  1.00, -0.15,
  0.45,  0.05, -0.15,  1.00
), nrow = 4, byrow = TRUE)

# Risk-Off / VIX Spike regime:
# - US Treasuries rally (+0.80% avg)
# - EMFX sells off sharply (-3.2% avg, high vol) -> hurts Unhedged Local
# - EM Hard Spreads widen (-2.4% avg) -> partially offset by UST rally
# - EM Rates suffer mild domestic sell-off (-0.45% avg)
mu_off <- c(-0.0045, -0.0320, -0.0240, 0.0080)
sd_off <- c( 0.0185,  0.0440,  0.0340, 0.0165)
C_off <- matrix(c(
  1.00,  0.55,  0.45, -0.10,
  0.55,  1.00,  0.72, -0.35,
  0.45,  0.72,  1.00, -0.45,
  -0.10, -0.35, -0.45,  1.00
), nrow = 4, byrow = TRUE)

F_norm <- sim_mvn(n_sim, mu_norm, sd_norm, C_norm)
F_off  <- sim_mvn(n_sim, mu_off, sd_off, C_off)
F_mat  <- F_norm
F_mat[is_riskoff, ] <- F_off[is_riskoff, ]
colnames(F_mat) <- c("EM_Rates", "EMFX", "EM_Hard_Spread", "US_Treasury")

# Construct Return Streams:
# 1. Local Unhedged (GBI-EM): (1 + EM_Rates)*(1 + EMFX) - 1
ret_local_unhedged <- (1 + F_mat[, "EM_Rates"]) * (1 + F_mat[, "EMFX"]) - 1

# 2. Local FX-Hedged: EM_Rates - CIP_Carry_Cost + tiny intra-month residual FX
# Short-term rate differential: EM_short (6.2%) - USD_short (3.2%) = 3.0% p.a. (0.25%/mo)
cip_cost_m <- 0.030 / 12
resid_fx   <- F_mat[, "EM_Rates"] * F_mat[, "EMFX"] # unhedged intra-month gain/loss
ret_local_hedged <- F_mat[, "EM_Rates"] - cip_cost_m + resid_fx

# 3. Hard Currency USD Sovereign (EMBI): US_Treasury + EM_Hard_Spread
ret_hard_usd <- F_mat[, "US_Treasury"] + F_mat[, "EM_Hard_Spread"]

rf_m <- 0.032 / 12 # 3.2% USD risk-free rate

summarize_em <- function(x, nm) {
  ann_ret <- mean(x) * 12
  ann_vol <- sd(x) * sqrt(12)
  sharpe  <- (mean(x) - rf_m) * 12 / ann_vol
  cvar99  <- hist_cvar(x, 0.01)
  off_avg <- mean(x[is_riskoff])
  data.frame(
    Asset = nm,
    Ann_Ret = ann_ret * 100,
    Ann_Vol = ann_vol * 100,
    Sharpe = sharpe,
    Monthly_CVaR99 = cvar99 * 100,
    RiskOff_Mo_Avg = off_avg * 100
  )
}

df_em <- rbind(
  summarize_em(ret_local_unhedged, "1. EM Local (Unhedged)"),
  summarize_em(ret_local_hedged,   "2. EM Local (FX-Hedged)"),
  summarize_em(ret_hard_usd,       "3. EM Hard Currency (USD)")
)

# Variance decomposition of Unhedged Local EM
var_total <- var(ret_local_unhedged)
var_rates <- var(F_mat[, "EM_Rates"])
var_fx    <- var(F_mat[, "EMFX"])
fx_share  <- var_fx / (var_rates + var_fx + 2 * cov(F_mat[, "EM_Rates"], F_mat[, "EMFX"]))

cat("\n===================================================================\n")
cat(" PART A: EM BOND RISK-RETURN & FX HEDGING TRADE-OFF \n")
cat("===================================================================\n\n")

df_em_print <- data.frame(
  Asset = df_em$Asset,
  Ann_Ret = sprintf("%.2f%%", df_em$Ann_Ret),
  Ann_Vol = sprintf("%.2f%%", df_em$Ann_Vol),
  Sharpe = sprintf("%.2f", df_em$Sharpe),
  Monthly_CVaR99 = sprintf("%.2f%%", df_em$Monthly_CVaR99),
  RiskOff_Mo_Avg = sprintf("%+.2f%%", df_em$RiskOff_Mo_Avg)
)
print(df_em_print, row.names = FALSE)

cat(sprintf("\nNote: FX variance share in Unhedged Local EM = %.1f%% | Vol reduction from hedging = %.1f%%\n",
            fx_share * 100, (1 - df_em$Ann_Vol[2] / df_em$Ann_Vol[1]) * 100))

# ------------------------------------------------------------------------------
# PART B: Sovereign Spread Drivers — Hard vs. Local Asymmetry (IMF 2021 / Comelli 2012)
# ------------------------------------------------------------------------------
# Calibrated to IMF (2021) GFSR Note & Comelli (2012) empirical elasticities:
# - Domestic Inflation (+2 pp): Local +148 bps (>70 bps/pp) vs Hard +40 bps (~20 bps/pp)
# - Global Risk Appetite (VIX +100%): Hard HY +155 bps (~60% more) vs Local +98 bps
# - Domestic GDP Slowdown (-2 pp): Hard +78 bps vs Local +24 bps

df_drivers <- data.frame(
  Shock = factor(
    rep(c("Global Risk-Off\n(VIX +100%)", "Domestic Inflation\n(+2.0 pp)", "GDP Slowdown\n(-2.0 pp)"), each = 2),
    levels = c("Global Risk-Off\n(VIX +100%)", "Domestic Inflation\n(+2.0 pp)", "GDP Slowdown\n(-2.0 pp)")
  ),
  Segment = factor(
    rep(c("Hard Currency (USD Sovereign)", "Local Currency (EM Sovereign)"), 3),
    levels = c("Hard Currency (USD Sovereign)", "Local Currency (EM Sovereign)")
  ),
  Spread_Change_bps = c(
    155,  98, # VIX +100%: Hard affected ~60% more
    40, 148, # Inflation +2pp: Local >70 bps/pp vs Hard ~20 bps/pp
    78,  24  # GDP -2pp: Hard more sensitive to growth
  )
)

cat("\n===================================================================\n")
cat(" PART B: SOVEREIGN SPREAD SENSITIVITIES (HARD VS. LOCAL, IN BPS) \n")
cat("===================================================================\n\n")
print(df_drivers, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART C: 2-Panel Publication Chart
# ------------------------------------------------------------------------------

df_p1 <- data.frame(
  Asset = factor(rep(df_em$Asset, 3), levels = df_em$Asset),
  Metric = factor(
    rep(c("Annualized Return (%)", "Annualized Volatility (%)", "Monthly 99% Tail Loss / CVaR (%)"),
        each = nrow(df_em)),
    levels = c("Annualized Return (%)", "Annualized Volatility (%)", "Monthly 99% Tail Loss / CVaR (%)")
  ),
  Value = c(df_em$Ann_Ret, df_em$Ann_Vol, df_em$Monthly_CVaR99)
)

p1 <- ggplot(df_p1, aes(x = Metric, y = Value, fill = Asset)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.72), width = 0.62) +
  geom_text(aes(label = sprintf("%.2f%%", Value)),
            position = position_dodge(width = 0.72), vjust = -0.4, size = 2.9,
            fontface = "bold", color = "#111827") +
  scale_fill_manual(name = NULL, values = c(
    "1. EM Local (Unhedged)"    = "#DC2626",
    "2. EM Local (FX-Hedged)"   = "#059669",
    "3. EM Hard Currency (USD)" = "#1E3A8A"
  )) +
  scale_y_continuous(limits = c(0, max(df_p1$Value) * 1.22)) +
  labs(
    title = "EM Fixed Income Trade-Off: Unhedged FX Volatility vs. Hedged Negative Carry",
    subtitle = "FX drives most unhedged local EM volatility; hedging cuts vol & tail loss sharply at the cost of CIP carry",
    x = NULL,
    y = "Percentage (%)"
  ) +
  theme_quant() +
  guides(fill = guide_legend(nrow = 1))

p2 <- ggplot(df_drivers, aes(x = Shock, y = Spread_Change_bps, fill = Segment)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.68), width = 0.56) +
  geom_text(aes(label = sprintf("+%d bps", Spread_Change_bps)),
            position = position_dodge(width = 0.68), vjust = -0.4, size = 3.1,
            fontface = "bold", color = "#111827") +
  scale_fill_manual(name = NULL, values = c(
    "Hard Currency (USD Sovereign)" = "#1E3A8A",
    "Local Currency (EM Sovereign)" = "#D97706"
  )) +
  scale_y_continuous(limits = c(0, max(df_drivers$Spread_Change_bps) * 1.22)) +
  labs(
    title = "Asymmetric Sovereign Spread Drivers: Global Sentiment vs. Domestic Inflation",
    subtitle = "Hard currency spreads react ~60% more to global risk-off (VIX); local spreads react >3.5x more to domestic inflation",
    x = NULL,
    y = "Spread Widening (bps)",
    caption = "Beyond Point Estimates #16 (Season 2 Finale) | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(fill = guide_legend(nrow = 1))

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig18_em_bonds_fx_sovereign.png")
g_combined <- grid.arrange(p1, p2, ncol = 1, heights = c(1.05, 1.0))
ggsave(out_fig, plot = g_combined, width = 9.8, height = 8.6, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))
