#' =============================================================================
#' File: 18_high_yield_skew_crisis.R
#' Module: High-Yield Bonds — Half the Risk or Hidden Skew & Crisis Correlation?
#' Description:
#'   1. Simulates 6,000 monthly observations under a 2-regime market model
#'      (Normal Expansion 88% vs. Crisis/Recession 12%) for:
#'      - Investment-Grade Bonds (IG)
#'      - High-Yield Bonds (HY, capped upside + asymmetric default/spread tail)
#'      - Equities (EQ)
#'   2. Compares 1st/2nd-moment risk (Std Dev, Sharpe, Gaussian 99% VaR) against
#'      higher-moment tail risk (Skewness, Excess Kurtosis, Cornish-Fisher VaR,
#'      and Historical 99% CVaR).
#'   3. Quantifies Normal vs. Crisis correlation spikes and tests the Vanguard
#'      (2019) 60/40 substitution experiment:
#'      - Base 60/40 (60% EQ / 40% IG)
#'      - HY Funded from Bonds (60% EQ / 20% IG / 20% HY)
#'      - HY Funded from Equities (40% EQ / 40% IG / 20% HY)
#'   4. Exports 2-panel chart 'vignettes/fig17_high_yield_skew_crisis.png'.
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
# 1. Helper Functions: Higher Moments & Cornish-Fisher VaR
# ------------------------------------------------------------------------------

calc_skew <- function(x) {
  m <- mean(x); s <- sd(x)
  mean(((x - m) / s)^3)
}

calc_ex_kurt <- function(x) {
  m <- mean(x); s <- sd(x)
  mean(((x - m) / s)^4) - 3.0
}

cornish_fisher_var <- function(x, alpha = 0.01) {
  mu <- mean(x); s <- sd(x)
  sk <- calc_skew(x); ek <- calc_ex_kurt(x)
  z <- qnorm(alpha)
  z_cf <- z + (z^2 - 1) * sk / 6 + (z^3 - 3 * z) * ek / 24 - (2 * z^3 - 5 * z) * (sk^2) / 36
  -(mu + z_cf * s) # positive loss magnitude
}

hist_cvar <- function(x, alpha = 0.01) {
  q <- quantile(x, probs = alpha)
  -mean(x[x <= q]) # positive expected shortfall magnitude
}

# ------------------------------------------------------------------------------
# PART A: 2-Regime Monthly Simulation (Normal 88% vs. Crisis 12%)
# ------------------------------------------------------------------------------

set.seed(2019)
n_sim <- 6000
is_crisis <- runif(n_sim) < 0.12

# Cholesky helper for 3x3 correlation matrix (IG, HY, EQ)
sim_mvn <- function(n, mu_vec, sd_vec, corr_mat) {
  L <- chol(corr_mat)
  Z <- matrix(rnorm(n * 3), ncol = 3) %*% L
  sweep(sweep(Z, 2, sd_vec, "*"), 2, mu_vec, "+")
}

# Regime 1: Normal Expansion (88% of months)
# HY enjoys steady carry, low vol (~5.8% ann), moderate correlation with EQ (0.42)
mu_norm <- c(IG = 0.0042, HY = 0.0082, EQ = 0.0102)
sd_norm <- c(IG = 0.0110, HY = 0.0165, EQ = 0.0360)
C_norm <- matrix(c(
  1.00, 0.35, -0.10,
  0.35, 1.00,  0.42,
  -0.10, 0.42,  1.00
), nrow = 3, byrow = TRUE)

# Regime 2: Crisis / Recession (12% of months)
# Flight-to-quality helps IG (corr with EQ = -0.45), while HY & EQ crash together (corr = 0.86)
# Plus asymmetric HY credit-default/illiquidity left-tail shock
mu_cris <- c(IG = 0.0075, HY = -0.0145, EQ = -0.0220)
sd_cris <- c(IG = 0.0165, HY =  0.0480, EQ =  0.0680)
C_cris <- matrix(c(
  1.00, -0.25, -0.45,
  -0.25,  1.00,  0.86,
  -0.45,  0.86,  1.00
), nrow = 3, byrow = TRUE)

R_norm <- sim_mvn(n_sim, mu_norm, sd_norm, C_norm)
R_cris <- sim_mvn(n_sim, mu_cris, sd_cris, C_cris)
R_mat <- R_norm
R_mat[is_crisis, ] <- R_cris[is_crisis, ]

# Apply structural HY asymmetric payoff (capped monthly upside, fatter crisis left tail)
hy_raw <- R_mat[, 2]
hy_asym <- ifelse(hy_raw > 0.035, 0.035 + 0.25 * (hy_raw - 0.035), hy_raw)
hy_asym[is_crisis] <- hy_asym[is_crisis] - rexp(sum(is_crisis), rate = 1 / 0.016)
R_mat[, 2] <- hy_asym

colnames(R_mat) <- c("IG_Bonds", "High_Yield", "Equities")
rf_m <- 0.0020 # 2.4% annualized risk-free rate

summarize_asset <- function(x, nm) {
  ann_ret <- mean(x) * 12
  ann_vol <- sd(x) * sqrt(12)
  sharpe <- (mean(x) - rf_m) * 12 / ann_vol
  sk <- calc_skew(x)
  ek <- calc_ex_kurt(x)
  g_var99 <- -(mean(x) + qnorm(0.01) * sd(x))
  cf_var99 <- cornish_fisher_var(x, 0.01)
  cvar99 <- hist_cvar(x, 0.01)
  worst_m <- min(x)
  data.frame(
    Asset = nm,
    Ann_Ret = sprintf("%.2f%%", ann_ret * 100),
    Ann_Vol = sprintf("%.2f%%", ann_vol * 100),
    Sharpe = sprintf("%.2f", sharpe),
    Skewness = sprintf("%+.2f", sk),
    Ex_Kurtosis = sprintf("%.2f", ek),
    Gauss_VaR99 = sprintf("%.2f%%", g_var99 * 100),
    CF_VaR99 = sprintf("%.2f%%", cf_var99 * 100),
    Hist_CVaR99 = sprintf("%.2f%%", cvar99 * 100),
    Worst_Month = sprintf("%.2f%%", worst_m * 100)
  )
}

cat("\n===================================================================\n")
cat(" PART A: ASSET MOMENTS & HIGHER-ORDER TAIL RISK (MONTHLY RETURNS) \n")
cat("===================================================================\n\n")

df_moments <- rbind(
  summarize_asset(R_mat[, "IG_Bonds"], "IG Bonds"),
  summarize_asset(R_mat[, "High_Yield"], "High Yield"),
  summarize_asset(R_mat[, "Equities"], "Equities")
)
print(df_moments, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART B: Regime-Conditional Correlation & 60/40 Substitution Test
# ------------------------------------------------------------------------------

corr_all <- cor(R_mat[, "High_Yield"], R_mat[, "Equities"])
corr_norm <- cor(R_mat[!is_crisis, "High_Yield"], R_mat[!is_crisis, "Equities"])
corr_crisis <- cor(R_mat[is_crisis, "High_Yield"], R_mat[is_crisis, "Equities"])
corr_hy_ig_n <- cor(R_mat[!is_crisis, "High_Yield"], R_mat[!is_crisis, "IG_Bonds"])
corr_hy_ig_c <- cor(R_mat[is_crisis, "High_Yield"], R_mat[is_crisis, "IG_Bonds"])

cat("\n===================================================================\n")
cat(" PART B1: REGIME-CONDITIONAL CORRELATIONS WITH HIGH YIELD \n")
cat("===================================================================\n\n")

df_corr <- data.frame(
  Pair = c("High Yield vs. Equities", "High Yield vs. IG Bonds"),
  Full_Sample = sprintf("%+.2f", c(corr_all, cor(R_mat[, "High_Yield"], R_mat[, "IG_Bonds"]))),
  Normal_Regime = sprintf("%+.2f", c(corr_norm, corr_hy_ig_n)),
  Crisis_Regime = sprintf("%+.2f", c(corr_crisis, corr_hy_ig_c))
)
print(df_corr, row.names = FALSE)

# 60/40 Portfolio Substitution Test (Vanguard 2019 Experiment)
# Weights: c(IG, HY, EQ)
port_specs <- list(
  "1. Base 60/40 (60% EQ / 40% IG)"      = c(0.40, 0.00, 0.60),
  "2. HY Funded from Bonds (60/20/20)"   = c(0.20, 0.20, 0.60),
  "3. HY Funded from Equities (40/40/20)" = c(0.40, 0.20, 0.40)
)

df_ports <- do.call(rbind, lapply(names(port_specs), function(pnm) {
  w <- port_specs[[pnm]]
  rp <- as.numeric(R_mat %*% w)
  ann_r <- mean(rp) * 12
  ann_v <- sd(rp) * sqrt(12)
  sr <- (mean(rp) - rf_m) * 12 / ann_v
  sk <- calc_skew(rp)
  cvar <- hist_cvar(rp, 0.01)
  crisis_avg <- mean(rp[is_crisis])
  data.frame(
    Portfolio = pnm,
    Ann_Ret = ann_r * 100,
    Ann_Vol = ann_v * 100,
    Sharpe = sr,
    Skew = sk,
    Monthly_CVaR99 = cvar * 100,
    Crisis_Mean_Mo = crisis_avg * 100
  )
}))

cat("\n===================================================================\n")
cat(" PART B2: 60/40 PORTFOLIO SUBSTITUTION TEST (FUNDING SOURCE) \n")
cat("===================================================================\n\n")

df_ports_print <- data.frame(
  Portfolio = df_ports$Portfolio,
  Ann_Ret = sprintf("%.2f%%", df_ports$Ann_Ret),
  Ann_Vol = sprintf("%.2f%%", df_ports$Ann_Vol),
  Sharpe = sprintf("%.2f", df_ports$Sharpe),
  Skewness = sprintf("%+.2f", df_ports$Skew),
  Monthly_CVaR99 = sprintf("%.2f%%", df_ports$Monthly_CVaR99),
  Crisis_Mo_Avg = sprintf("%+.2f%%", df_ports$Crisis_Mean_Mo)
)
print(df_ports_print, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART C: 2-Panel Publication Chart
# ------------------------------------------------------------------------------

hy_m <- R_mat[, "High_Yield"] * 100
x_grid <- seq(min(hy_m) - 1, max(hy_m) + 1, length.out = 400)
df_norm_overlay <- data.frame(
  x = x_grid,
  y = dnorm(x_grid, mean = mean(hy_m), sd = sd(hy_m))
)

g_var_pct <- -(-(mean(hy_m) + qnorm(0.01) * sd(hy_m)))
cf_var_pct <- -cornish_fisher_var(hy_m, 0.01)

p1 <- ggplot(data.frame(ret = hy_m), aes(x = ret)) +
  geom_histogram(aes(y = after_stat(density), fill = "Simulated HY Monthly Returns"),
                 bins = 65, alpha = 0.65, color = "#FFFFFF", linewidth = 0.2) +
  geom_line(data = df_norm_overlay, aes(x = x, y = y, color = "Gaussian Normal Fit (Same Mean & SD)"),
            linewidth = 1.1, linetype = "dashed") +
  geom_vline(xintercept = g_var_pct, color = "#64748B", linetype = "dotted", linewidth = 0.9) +
  geom_vline(xintercept = cf_var_pct, color = "#DC2626", linetype = "solid", linewidth = 0.9) +
  annotate("text", x = g_var_pct + 0.4, y = 0.22,
           label = sprintf("Gaussian 99%% VaR:\n%.1f%%", g_var_pct),
           hjust = 0, size = 2.9, fontface = "bold", color = "#475569") +
  annotate("text", x = cf_var_pct - 0.4, y = 0.16,
           label = sprintf("Cornish-Fisher 99%% VaR:\n%.1f%%", cf_var_pct),
           hjust = 1, size = 2.9, fontface = "bold", color = "#DC2626") +
  scale_fill_manual(name = NULL, values = c("Simulated HY Monthly Returns" = "#2563EB")) +
  scale_color_manual(name = NULL, values = c("Gaussian Normal Fit (Same Mean & SD)" = "#111827")) +
  coord_cartesian(xlim = c(-22, 8)) +
  labs(
    title = "High-Yield Return Distribution: Why Standard Deviation Hides Left-Tail Risk",
    subtitle = sprintf("Negative skew (%+.2f) & excess kurtosis (%.1f) make 99%% tail losses far worse than Gaussian models imply",
                       calc_skew(hy_m), calc_ex_kurt(hy_m)),
    x = "Monthly Return (%)",
    y = "Density"
  ) +
  theme_quant()

df_p2 <- data.frame(
  Portfolio = factor(rep(df_ports$Portfolio, 3), levels = df_ports$Portfolio),
  Metric = factor(
    rep(c("Annualized Return (%)", "Annualized Volatility (%)", "Monthly 99% Tail Loss / CVaR (%)"),
        each = nrow(df_ports)),
    levels = c("Annualized Return (%)", "Annualized Volatility (%)", "Monthly 99% Tail Loss / CVaR (%)")
  ),
  Value = c(df_ports$Ann_Ret, df_ports$Ann_Vol, df_ports$Monthly_CVaR99)
)

p2 <- ggplot(df_p2, aes(x = Metric, y = Value, fill = Portfolio)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.72), width = 0.62) +
  geom_text(aes(label = sprintf("%.2f%%", Value)),
            position = position_dodge(width = 0.72), vjust = -0.4, size = 2.9,
            fontface = "bold", color = "#111827") +
  scale_fill_manual(name = NULL, values = c(
    "1. Base 60/40 (60% EQ / 40% IG)"      = "#64748B",
    "2. HY Funded from Bonds (60/20/20)"   = "#DC2626",
    "3. HY Funded from Equities (40/40/20)" = "#059669"
  )) +
  scale_y_continuous(limits = c(0, max(df_p2$Value) * 1.22)) +
  labs(
    title = "The 60/40 Funding Decision: Replacing Bonds vs. Replacing Equities with High Yield",
    subtitle = "Funding HY from IG bonds worsens tail loss; funding HY from equities cuts volatility and 99% CVaR",
    x = NULL,
    y = "Percentage (%)",
    caption = "Beyond Point Estimates #15 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(fill = guide_legend(nrow = 1))

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig17_high_yield_skew_crisis.png")
g_combined <- grid.arrange(p1, p2, ncol = 1, heights = c(1.05, 1.0))
ggsave(out_fig, plot = g_combined, width = 9.8, height = 8.6, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))
