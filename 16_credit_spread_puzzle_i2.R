#' =============================================================================
#' File: 16_credit_spread_puzzle_i2.R
#' Module: Beyond PD x LGD — Credit-Spread Puzzle & Incomplete Information (I2)
#' Description:
#'   1. Contrasts empirical BBB (3-5Y) credit spreads (170 bps) against realized
#'      default losses (20 bps) from Amato & Remolona (2003) / Norges Bank.
#'   2. Implements Merton (1974), Known-Barrier First-Passage, and an I2-style
#'      Incomplete-Information (uncertain default barrier) model via numerical
#'      integration across maturities T in [0.10, 5.0] years.
#'   3. Highlights the short end of the curve (T < 2 years), where Merton and
#'      known-barrier spreads collapse toward 0 while I2 stays strictly positive.
#'   4. Exports 2-panel chart 'vignettes/fig15_credit_spread_puzzle_i2.png'.
#' =============================================================================

if (!requireNamespace("ggplot2", quietly = TRUE))   install.packages("ggplot2")
if (!requireNamespace("scales", quietly = TRUE))    install.packages("scales")
if (!requireNamespace("gridExtra", quietly = TRUE)) install.packages("gridExtra")
library(ggplot2)
library(scales)
library(gridExtra)

theme_quant <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = 13.5, color = "#111827", margin = margin(b = 5)),
      plot.subtitle    = element_text(size = 10, color = "#4B5563", margin = margin(b = 12)),
      plot.caption     = element_text(size = 8.5, color = "#9CA3AF", margin = margin(t = 10)),
      axis.title       = element_text(face = "bold", size = 10, color = "#374151"),
      axis.text        = element_text(color = "#4B5563", size = 9),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#F3F4F6", linewidth = 0.6),
      plot.background  = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.position  = "bottom"
    )
}

# ------------------------------------------------------------------------------
# 1. Credit Spread Models: Merton (1974), First-Passage, and I2 Uncertain Barrier
# ------------------------------------------------------------------------------

# A. Merton (1974) Zero-Coupon Credit Spread (exact closed form)
merton_spread_bps <- function(T_mat, V0 = 100, F_debt = 60, r = 0.04, sigma = 0.22) {
  d1 <- (log(V0 / F_debt) + (r + 0.5 * sigma^2) * T_mat) / (sigma * sqrt(T_mat))
  d2 <- d1 - sigma * sqrt(T_mat)
  # Debt value D0 = F*e^{-rT}*N(d2) + V0*N(-d1)
  debt_val <- F_debt * exp(-r * T_mat) * pnorm(d2) + V0 * pnorm(-d1)
  spread   <- -(1 / T_mat) * log(debt_val / (F_debt * exp(-r * T_mat)))
  spread * 10000
}

# B. First-Passage Survival Probability given KNOWN barrier D < V0
fp_surv_prob <- function(T_mat, V0, D, r, sigma) {
  if (D >= V0) return(0.0)
  if (D <= 0)  return(1.0)
  mu_q <- r - 0.5 * sigma^2
  x    <- log(V0 / D)
  p1   <- pnorm((x + mu_q * T_mat) / (sigma * sqrt(T_mat)))
  p2   <- exp((2 * mu_q / sigma^2) * log(D / V0)) *
    pnorm((-x + mu_q * T_mat) / (sigma * sqrt(T_mat)))
  pmax(0.0, pmin(1.0, p1 - p2))
}

fp_known_spread_bps <- function(T_mat, V0 = 100, D_bar = 60, r = 0.04,
                                sigma = 0.22, rec = 0.50) {
  ps <- fp_surv_prob(T_mat, V0, D_bar, r, sigma)
  pd_rn <- 1.0 - ps
  # Zero-coupon bond price under recovery-of-treasury: 1 - (1 - rec) * PD_Q
  spread <- -(1 / T_mat) * log(pmax(1e-8, 1.0 - (1.0 - rec) * pd_rn))
  spread * 10000
}

# C. Incomplete-Information (I2) Model: Barrier D = u * V0 is UNCERTAIN on (0, V0)
# Prior over u = D / V0 ~ Beta(alpha, beta)
# - Low opacity (transparent):  Beta(6.0, 4.0) -> E[D]=60, low mass near u=1
# - High opacity (opaque/distress): Beta(2.2, 1.2) -> E[D]=64.7, substantial tail near u=1
i2_uncertain_spread_bps <- function(T_mat, V0 = 100, alpha_b = 6.0, beta_b = 4.0,
                                    r = 0.04, sigma = 0.22, rec = 0.50) {
  integrand <- function(u) {
    sapply(u, function(ui) {
      fp_surv_prob(T_mat, V0, ui * V0, r, sigma) * dbeta(ui, alpha_b, beta_b)
    })
  }
  ps_bar <- integrate(integrand, lower = 1e-4, upper = 1 - 1e-4,
                      rel.tol = 1e-6, subdivisions = 200)$value
  pd_rn  <- 1.0 - ps_bar
  spread <- -(1 / T_mat) * log(pmax(1e-8, 1.0 - (1.0 - rec) * pd_rn))
  spread * 10000
}

# ------------------------------------------------------------------------------
# PART A: Empirical Credit-Spread Puzzle Benchmark (BBB 3-5Y, 1997-2003)
# ------------------------------------------------------------------------------
df_puzzle <- data.frame(
  Component = factor(c("Realized Default Loss\n(PD x LGD)",
                       "Non-Default Premia\n(Risk Aversion, Liquidity, Opacity)"),
                     levels = c("Realized Default Loss\n(PD x LGD)",
                                "Non-Default Premia\n(Risk Aversion, Liquidity, Opacity)")),
  Bps       = c(20, 150),
  Share_Pct = c(20 / 170, 150 / 170) * 100
)

cat("\n===================================================================\n")
cat(" PART A: THE CREDIT-SPREAD PUZZLE (BBB 3-5Y, 1997-2003 BENCHMARK)  \n")
cat("===================================================================\n\n")
print(data.frame(
  Component = gsub("\n", " ", df_puzzle$Component),
  Spread_bps = df_puzzle$Bps,
  Share_of_Total = sprintf("%.1f%%", df_puzzle$Share_Pct)
), row.names = FALSE)

# ------------------------------------------------------------------------------
# PART B: Term Structure Comparison — Focus on the Short End (T < 2 Years)
# ------------------------------------------------------------------------------
V0_base  <- 100
F_base   <- 60    # 60% initial quasi-leverage
r_base   <- 0.04
sig_base <- 0.22
rec_base <- 0.50

T_grid <- c(0.10, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00, 4.00, 5.00)

df_ts <- do.call(rbind, lapply(T_grid, function(Tm) {
  s_mert   <- merton_spread_bps(Tm, V0_base, F_base, r_base, sig_base)
  s_fp     <- fp_known_spread_bps(Tm, V0_base, F_base, r_base, sig_base, rec_base)
  s_i2_low <- i2_uncertain_spread_bps(Tm, V0_base, alpha_b = 5.0, beta_b = 3.3,
                                      r_base, sig_base, rec_base)
  s_i2_hi  <- i2_uncertain_spread_bps(Tm, V0_base, alpha_b = 2.0, beta_b = 1.2,
                                      r_base, sig_base, rec_base)
  data.frame(
    Maturity_Y = Tm,
    Merton     = s_mert,
    FP_Known   = s_fp,
    I2_LowUnc  = s_i2_low,
    I2_HighUnc = s_i2_hi
  )
}))

cat("\n===================================================================\n")
cat(" PART B: CREDIT SPREAD TERM STRUCTURE IN BPS (V0=100, D=60, sig=22%)\n")
cat("===================================================================\n\n")
df_ts_print <- data.frame(
  Maturity   = sprintf("%.2fY", df_ts$Maturity_Y),
  Merton_74  = sprintf("%.1f bps", df_ts$Merton),
  FP_Known   = sprintf("%.1f bps", df_ts$FP_Known),
  I2_Transp  = sprintf("%.1f bps", df_ts$I2_LowUnc),
  I2_Opaque  = sprintf("%.1f bps", df_ts$I2_HighUnc)
)
print(df_ts_print, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART C: 2-Panel Publication Chart
# ------------------------------------------------------------------------------
T_dense <- seq(0.10, 5.00, by = 0.10)
df_plot1 <- do.call(rbind, lapply(T_dense, function(Tm) {
  data.frame(
    Maturity = Tm,
    Model = factor(c(
      "Merton (1974) - Known Debt at T",
      "First-Passage - Known Barrier (D = 60)",
      "I2 Incomplete Info (Low Uncertainty)",
      "I2 Incomplete Info (High Opacity)"
    ), levels = c(
      "Merton (1974) - Known Debt at T",
      "First-Passage - Known Barrier (D = 60)",
      "I2 Incomplete Info (Low Uncertainty)",
      "I2 Incomplete Info (High Opacity)"
    )),
    Spread_bps = c(
      merton_spread_bps(Tm, V0_base, F_base, r_base, sig_base),
      fp_known_spread_bps(Tm, V0_base, F_base, r_base, sig_base, rec_base),
      i2_uncertain_spread_bps(Tm, V0_base, 5.0, 3.3, r_base, sig_base, rec_base),
      i2_uncertain_spread_bps(Tm, V0_base, 2.0, 1.2, r_base, sig_base, rec_base)
    )
  )
}))

p1 <- ggplot(df_plot1, aes(x = Maturity, y = Spread_bps, color = Model, linetype = Model)) +
  annotate("rect", xmin = 0, xmax = 2.0, ymin = -Inf, ymax = Inf,
           fill = "#FEF3C7", alpha = 0.45) +
  annotate("text", x = 1.0, y = max(df_plot1$Spread_bps) * 0.94,
           label = "Short End (T < 2Y):\nMerton -> 0 vs. I2 > 0",
           size = 3.1, fontface = "bold", color = "#92400E") +
  geom_line(linewidth = 1.15) +
  scale_color_manual(name = NULL, values = c(
    "Merton (1974) - Known Debt at T"        = "#64748B",
    "First-Passage - Known Barrier (D = 60)" = "#2563EB",
    "I2 Incomplete Info (Low Uncertainty)"   = "#059669",
    "I2 Incomplete Info (High Opacity)"      = "#DC2626"
  )) +
  scale_linetype_manual(name = NULL, values = c(
    "Merton (1974) - Known Debt at T"        = "dotted",
    "First-Passage - Known Barrier (D = 60)" = "dashed",
    "I2 Incomplete Info (Low Uncertainty)"   = "solid",
    "I2 Incomplete Info (High Opacity)"      = "solid"
  )) +
  labs(
    title    = "Short-End Credit Spreads: Merton (1974) vs. Incomplete Information (I2)",
    subtitle = "Complete-information diffusion models collapse to 0 bps as T -> 0; uncertain barriers keep short spreads positive",
    x        = "Maturity T (Years)",
    y        = "Credit Spread (bps)"
  ) +
  theme_quant() +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

p2 <- ggplot(df_puzzle, aes(x = "BBB Corporate Bonds (3-5Y, 1997-2003)", y = Bps, fill = Component)) +
  geom_bar(stat = "identity", width = 0.42) +
  coord_flip() +
  geom_text(aes(label = sprintf("%d bps (%.1f%%)", Bps, Share_Pct)),
            position = position_stack(vjust = 0.5),
            color = "#FFFFFF", fontface = "bold", size = 3.5) +
  scale_fill_manual(name = NULL, values = c(
    "Realized Default Loss\n(PD x LGD)"                        = "#1E3A8A",
    "Non-Default Premia\n(Risk Aversion, Liquidity, Opacity)" = "#DC2626"
  )) +
  labs(
    title    = "The Credit-Spread Puzzle: Total BBB Spread (170 bps) vs. Default Loss (20 bps)",
    subtitle = "Actual default losses account for only 11.8% of the spread; 88.2% reflects risk premia & frictions",
    x        = NULL,
    y        = "Annualized Spread (bps)",
    caption  = "Beyond Point Estimates #13 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(fill = guide_legend(nrow = 1))

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig15_credit_spread_puzzle_i2.png")
g_combined <- grid.arrange(p1, p2, ncol = 1, heights = c(1.35, 0.75))
ggsave(out_fig, plot = g_combined, width = 9.8, height = 8.4, dpi = 300)

cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))
