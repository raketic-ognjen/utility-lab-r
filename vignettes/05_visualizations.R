#' =============================================================================
#' File: 05_visualizations.R
#' Module: Publication Visualizations (ggplot2)
#' Description: Generates 300-DPI publication-ready charts for the LinkedIn
#'              Newsletter "Beyond Point Estimates" (Articles #1 and #2).
#' =============================================================================

# Ensure required libraries are installed
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")
library(ggplot2)
library(scales)

# Source core engine modules
source("R/01_utility_functions.R")
source("R/02_arrow_pratt.R")
source("R/03_certainty_equiv.R")

# Ensure output directory exists
out_dir <- "vignettes"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Consistent editorial theme for LinkedIn
theme_quant <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = 14, color = "#111827", margin = margin(b = 5)),
      plot.subtitle    = element_text(size = 10.5, color = "#4B5563", margin = margin(b = 15)),
      plot.caption     = element_text(size = 8.5, color = "#9CA3AF", margin = margin(t = 12)),
      axis.title       = element_text(face = "bold", size = 10, color = "#374151"),
      axis.text        = element_text(color = "#4B5563", size = 9),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#F3F4F6", linewidth = 0.6),
      plot.background  = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.position  = "bottom",
      legend.title     = element_text(face = "bold", size = 9),
      legend.text      = element_text(size = 8.5)
    )
}

# ==============================================================================
# FIGURE 1: Jensen's Inequality & Certainty Equivalent (Article #1)
# ==============================================================================
cat("Generating Figure 1: Jensen's Inequality & Risk Premium...\n")

gamma_fig1 <- 2.0
w1 <- 400.0
w2 <- 1600.0
p1 <- 0.5
p2 <- 0.5

e_w  <- p1 * w1 + p2 * w2
u_w1 <- u_crra(w1, gamma = gamma_fig1)
u_w2 <- u_crra(w2, gamma = gamma_fig1)
eu_w <- p1 * u_w1 + p2 * u_w2
u_ew <- u_crra(e_w, gamma = gamma_fig1)

ce_val <- ce_crra_stable(c(w1, w2), probs = c(p1, p2), gamma = gamma_fig1) # 640 EUR
pi_val <- e_w - ce_val                                                   # 360 EUR

w_grid_fig1 <- seq(200, 1800, length.out = 600)
df_fig1 <- data.frame(
  Wealth  = w_grid_fig1,
  Utility = u_crra(w_grid_fig1, gamma = gamma_fig1)
)

y_min_f1   <- min(df_fig1$Utility)
y_span_f1  <- diff(range(df_fig1$Utility))
y_arrow_f1 <- y_min_f1 + 0.12 * y_span_f1

fig1 <- ggplot() +
  # 1. Utility Curve
  geom_line(data = df_fig1, aes(x = Wealth, y = Utility),
            color = "#1E3A8A", linewidth = 1.3) +
  # 2. Risk Chord connecting lottery endpoints
  geom_segment(aes(x = w1, y = u_w1, xend = w2, yend = u_w2),
               color = "#DC2626", linetype = "dashed", linewidth = 0.95) +
  # 3. Payoff points
  geom_point(aes(x = c(w1, w2), y = c(u_w1, u_w2)),
             color = "#DC2626", size = 3) +
  # 4. Expected utility on chord vs utility of expectation on curve
  geom_point(aes(x = e_w, y = eu_w), color = "#DC2626", size = 3.8) +
  geom_point(aes(x = e_w, y = u_ew), color = "#1E3A8A", size = 3.8) +
  geom_point(aes(x = ce_val, y = eu_w), color = "#059669", size = 3.8) +
  # 5. Connecting lines
  geom_segment(aes(x = ce_val, y = eu_w, xend = e_w, yend = eu_w),
               color = "#059669", linetype = "dotted", linewidth = 0.8) +
  geom_segment(aes(x = ce_val, y = y_min_f1, xend = ce_val, yend = eu_w),
               color = "#059669", linetype = "dotted", linewidth = 0.8) +
  geom_segment(aes(x = e_w, y = y_min_f1, xend = e_w, yend = u_ew),
               color = "#1E3A8A", linetype = "dotted", linewidth = 0.8) +
  # 6. Risk Premium double-headed arrow + clean white-backed label
  annotate("segment", x = ce_val, xend = e_w, y = y_arrow_f1, yend = y_arrow_f1,
           arrow = arrow(ends = "both", length = unit(0.2, "cm")),
           color = "#D97706", linewidth = 1) +
  annotate("label", x = (ce_val + e_w) / 2, y = y_arrow_f1 + 0.045 * y_span_f1,
           label = paste0("Risk Premium (\u03c0) = ", round(pi_val, 0), " EUR"),
           color = "#D97706", fill = "#FFFFFF", label.size = 0,
           fontface = "bold", size = 3.8) +
  # 7. Labels
  annotate("text", x = e_w + 35, y = u_ew - 0.00004,
           label = "u(E[W])", color = "#1E3A8A", fontface = "bold", hjust = 0, size = 3.6) +
  annotate("text", x = e_w + 35, y = eu_w - 0.03 * y_span_f1,
           label = "E[u(W)] (Lottery)", color = "#DC2626", fontface = "bold", hjust = 0, size = 3.6) +
  annotate("text", x = ce_val - 25, y = eu_w + 0.03 * y_span_f1,
           label = paste0("CE = ", round(ce_val, 0), " EUR"),
           color = "#059669", fontface = "bold", hjust = 1, size = 3.6) +
  labs(
    title    = "Jensen's Inequality: Why Expected Wealth Overstates Value",
    subtitle = "Isoelastic CRRA Utility (\u03b3 = 2): E[u(W)] < u(E[W]) creates the certainty equivalent discount",
    x        = "Terminal Wealth W (EUR)",
    y        = "von Neumann-Morgenstern Utility u(W)",
    caption  = "Beyond Point Estimates #1 | Ognjen Raketic"
  ) +
  scale_x_continuous(labels = dollar_format(prefix = "\u20ac", big.mark = ",")) +
  theme_quant()

ggsave(file.path(out_dir, "fig1_jensen_risk_premium.png"),
       plot = fig1, width = 9.5, height = 5.8, dpi = 300)

# ==============================================================================
# FIGURE 2: DARA Wealth Scaling — CRRA vs CARA (Article #1 & Wealth Experiment)
# ==============================================================================
cat("Generating Figure 2: DARA Wealth Scaling (CRRA vs CARA)...\n")

wealth_dense <- exp(seq(log(2000), log(1000000), length.out = 150))
gamma_dara   <- 3.0
alpha_dara   <- gamma_dara / 10000.0 # Calibrated at 10k EUR
stake        <- 1000.0

pi_crra_vec <- numeric(length(wealth_dense))
pi_cara_vec <- numeric(length(wealth_dense))

for (k in seq_along(wealth_dense)) {
  w0_val <- wealth_dense[k]
  st <- c(w0_val - stake, w0_val + stake)
  pi_crra_vec[k] <- w0_val - ce_crra_stable(st, gamma = gamma_dara)
  pi_cara_vec[k] <- w0_val - ce_cara_stable(st, alpha = alpha_dara)
}

df_fig2 <- data.frame(
  Wealth      = rep(wealth_dense, 2),
  RiskPremium = c(pi_crra_vec, pi_cara_vec),
  Model       = rep(c("CRRA (\u03b3 = 3.0, DARA)", "CARA (\u03b1 = 0.0003, Constant ARA)"),
                    each = length(wealth_dense))
)

fig2 <- ggplot(df_fig2, aes(x = Wealth, y = RiskPremium, color = Model, linetype = Model)) +
  geom_line(linewidth = 1.2) +
  scale_x_log10(
    labels = dollar_format(prefix = "\u20ac", big.mark = ","),
    breaks = c(2000, 5000, 10000, 50000, 100000, 500000, 1000000)
  ) +
  scale_y_continuous(labels = dollar_format(prefix = "\u20ac", big.mark = ",")) +
  scale_color_manual(values = c(
    "CRRA (\u03b3 = 3.0, DARA)"            = "#2563EB",
    "CARA (\u03b1 = 0.0003, Constant ARA)" = "#DC2626"
  )) +
  scale_linetype_manual(values = c(
    "CRRA (\u03b3 = 3.0, DARA)"            = "solid",
    "CARA (\u03b1 = 0.0003, Constant ARA)" = "dashed"
  )) +
  annotate("text", x = 3000, y = 620,
           label = "CRRA: High fear when\nwealth is low (Ruin Risk)",
           color = "#2563EB", fontface = "bold", size = 3.2, hjust = 0) +
  annotate("text", x = 200000, y = 195,
           label = "CARA: Unrealistic flat risk premium\n(\u20ac147.80 even for a billionaire)",
           color = "#DC2626", fontface = "bold", size = 3.2, hjust = 0) +
  annotate("text", x = 300000, y = 25,
           label = "CRRA: Decays to \u20ac1.50 at \u20ac1M",
           color = "#2563EB", fontface = "bold", size = 3.2, hjust = 0) +
  labs(
    title    = "The Wealth Scaling Paradox: Fixed \u00b1\u20ac1,000 Gamble Across Net Worth",
    subtitle = "Comparing Decreasing Absolute Risk Aversion (CRRA) against Invariant Absolute Risk Aversion (CARA)",
    x        = "Investor Baseline Wealth W0 (Log Scale)",
    y        = "Cash Risk Premium Demanded (\u03c0 in EUR)",
    caption  = "Beyond Point Estimates #1 | Ognjen Raketic"
  ) +
  theme_quant()

ggsave(file.path(out_dir, "fig2_dara_wealth_scaling.png"),
       plot = fig2, width = 9.5, height = 5.8, dpi = 300)

# ==============================================================================
# FIGURE 3: Pratt 2nd-Order Breakdown Under Volatility Scaling (Article #2 - Exp A)
# ==============================================================================
cat("Generating Figure 3: Pratt Taylor Breakdown as Volatility Scales...\n")

vol_grid <- seq(0.01, 0.22, by = 0.01)
w0_f3    <- 1000.0
gamma_f3 <- 3.0

set.seed(42)
exact_pi_vec <- numeric(length(vol_grid))
pratt_pi_vec <- numeric(length(vol_grid))

for (j in seq_along(vol_grid)) {
  s_sd   <- w0_f3 * vol_grid[j]
  shocks <- rnorm(150000, mean = 0, sd = s_sd)
  eval_res <- evaluate_ce_crra(w0_f3, shocks, gamma = gamma_f3)
  exact_pi_vec[j] <- eval_res$Pi_Exact
  pratt_pi_vec[j] <- eval_res$Pi_2nd
}

df_fig3 <- data.frame(
  Volatility  = rep(vol_grid, 2),
  RiskPremium = c(exact_pi_vec, pratt_pi_vec),
  Method      = rep(c("Exact Utility CE (\u03c0_Exact)",
                      "Pratt 2nd-Order Approx (\u03c0_Pratt = \u00bd \u03c3\u00b2 R_A)"),
                    each = length(vol_grid))
)

fig3 <- ggplot(df_fig3, aes(x = Volatility, y = RiskPremium, color = Method, linetype = Method)) +
  geom_line(linewidth = 1.25) +
  scale_x_continuous(labels = percent_format(accuracy = 1), breaks = seq(0.02, 0.22, 0.04)) +
  scale_y_continuous(labels = dollar_format(prefix = "\u20ac", big.mark = ",")) +
  scale_color_manual(values = c(
    "Exact Utility CE (\u03c0_Exact)"                         = "#1E3A8A",
    "Pratt 2nd-Order Approx (\u03c0_Pratt = \u00bd \u03c3\u00b2 R_A)" = "#DC2626"
  )) +
  scale_linetype_manual(values = c(
    "Exact Utility CE (\u03c0_Exact)"                         = "solid",
    "Pratt 2nd-Order Approx (\u03c0_Pratt = \u00bd \u03c3\u00b2 R_A)" = "dashed"
  )) +
  annotate("rect", xmin = 0.15, xmax = 0.22, ymin = 40, ymax = 75,
           alpha = 0.12, fill = "#DC2626") +
  annotate("text", x = 0.025, y = 72,
           label = "Taylor 2nd-Order Breakdown:\nUnderestimates risk by >13% at 20% vol",
           color = "#B91C1C", fontface = "bold", size = 3.3, hjust = 0) +
  annotate("segment", x = 0.115, xend = 0.175, y = 66, yend = 60,
           arrow = arrow(length = unit(0.2, "cm")),
           color = "#B91C1C", linewidth = 0.8) +
  labs(
    title    = "Limits of Taylor Approximation: Where Pratt's Formula Breaks",
    subtitle = "Baseline W0 = \u20ac1,000, CRRA \u03b3 = 3.0: 2nd-order variance approximation fails as volatility scales",
    x        = "Annualized / Horizon Volatility (\u03c3 / W0)",
    y        = "Risk Premium Demanded (\u03c0 in EUR)",
    caption  = "Beyond Point Estimates #2 | Ognjen Raketic"
  ) +
  theme_quant()

ggsave(file.path(out_dir, "fig3_pratt_volatility_breakdown.png"),
       plot = fig3, width = 9.5, height = 5.8, dpi = 300)

# ==============================================================================
# FIGURE 4: The Cost of Crash Risk — Variance vs Left-Tail Jump (Article #2 - Exp B)
# ==============================================================================
cat("Generating Figure 4: The Cost of Crash Risk (Symmetric vs Skewed)...\n")

df_fig4 <- data.frame(
  Scenario = factor(
    c("Symmetric Risk\n(Gaussian \u03c3 = 15%)", "Left-Tail Crash Risk\n(Negative Skew, \u03c3 = 15%)"),
    levels = c("Symmetric Risk\n(Gaussian \u03c3 = 15%)", "Left-Tail Crash Risk\n(Negative Skew, \u03c3 = 15%)")
  ),
  Mean_Wealth  = c(1000.0, 1000.0),
  Pratt_Model  = c(33.75, 33.75),   # Pratt 2nd order sees only variance
  Actual_Price = c(36.22, 128.89)   # Exact investor pricing
)

df_fig4_long <- data.frame(
  Scenario = rep(df_fig4$Scenario, 2),
  Metric   = rep(c("Pratt 2nd-Order Estimate (\u00bd \u03c3\u00b2 R_A)",
                   "True Investor Risk Premium (\u03c0_Exact)"), each = 2),
  Premium  = c(df_fig4$Pratt_Model, df_fig4$Actual_Price)
)

fig4 <- ggplot(df_fig4_long, aes(x = Scenario, y = Premium, fill = Metric)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.75), width = 0.65) +
  geom_text(aes(label = paste0("\u20ac", sprintf("%.2f", Premium))),
            position = position_dodge(width = 0.75), vjust = -0.4, fontface = "bold", size = 3.6) +
  scale_fill_manual(values = c(
    "Pratt 2nd-Order Estimate (\u00bd \u03c3\u00b2 R_A)" = "#94A3B8",
    "True Investor Risk Premium (\u03c0_Exact)"         = "#DC2626"
  )) +
  scale_y_continuous(labels = dollar_format(prefix = "\u20ac"), limits = c(0, 158)) +
  annotate("segment", x = 1.82, xend = 2.18, y = 141, yend = 141,
           linewidth = 0.8, color = "#111827") +
  annotate("text", x = 2.0, y = 148,
           label = "Nearly 4x Jump in Risk Compensation!",
           fontface = "bold", color = "#B91C1C", size = 3.5) +
  labs(
    title    = "Why Variance Is Not Enough: The Cost of Crash Risk",
    subtitle = "Identical Mean (\u20ac1,000) & Identical Std Dev (\u20ac150). Mean-variance models treat both as equal.",
    x        = NULL,
    y        = "Risk Premium Charged (\u03c0 in EUR)",
    caption  = "Beyond Point Estimates #2 | Ognjen Raketic"
  ) +
  theme_quant() +
  theme(legend.position = "top")

ggsave(file.path(out_dir, "fig4_crash_risk_vs_variance.png"),
       plot = fig4, width = 9.5, height = 5.8, dpi = 300)

cat("\n===================================================================\n")
cat(" ALL 4 FIGURES SUCCESSFULLY EXPORTED TO 'vignettes/' (300 DPI) \n")
cat("===================================================================\n")