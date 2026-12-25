#' =============================================================================
#' File: 15_tips_dual_duration.R
#' Module: Beyond Nominal Duration — TIPS, Dual Duration & Real-Rate Risk
#' Description:
#'   1. Computes exact Fisher-consistent Dual Durations (D_n, D_r, D_i) for
#'      par Nominal Treasuries and par TIPS across 2Y to 30Y maturities
#'      (Siegel & Waring, 2004).
#'   2. Solves a 2D Liability-Driven Investing (LDI) hedging problem for a
#'      partial-COLA pension liability (D_r = 12.0, D_i = 5.0), contrasting a
#'      Naive Nominal-Only hedge against an unlevered 2D Dual-Duration hedge.
#'   3. Stress-tests portfolios across Pure Inflation, Real-Rate + Liquidity
#'      Crunch, and Stagflation shocks to show why TIPS are not short-term
#'      risk-free.
#'   4. Exports 2-panel chart 'vignettes/fig14_tips_dual_duration.png'.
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
# 1. Exact Bond Pricing & Fisher Dual-Duration Functions (Semi-Annual, f = 2)
# ------------------------------------------------------------------------------

bond_price_sa <- function(T_mat, coupon_rate, yld, face = 100.0) {
  n_per <- round(2 * T_mat)
  t_seq <- 1:n_per
  cf <- rep(face * coupon_rate / 2.0, n_per)
  cf[n_per] <- cf[n_per] + face
  disc <- (1.0 + yld / 2.0)^(-t_seq)
  sum(cf * disc)
}

bond_mod_dur_sa <- function(T_mat, coupon_rate, yld, face = 100.0) {
  n_per <- round(2 * T_mat)
  t_seq <- 1:n_per
  cf <- rep(face * coupon_rate / 2.0, n_per)
  cf[n_per] <- cf[n_per] + face
  disc <- (1.0 + yld / 2.0)^(-t_seq)
  P <- sum(cf * disc)
  mac_d <- sum((t_seq / 2.0) * cf * disc) / P
  mac_d / (1.0 + yld / 2.0)
}

# Fisher equation (semi-annual): 1 + n/2 = (1 + r/2) * (1 + i/2)
fisher_nom_yield <- function(r, i) {
  2.0 * ((1.0 + r / 2.0) * (1.0 + i / 2.0) - 1.0)
}

# ------------------------------------------------------------------------------
# PART A: Dual Durations Across Maturities (Nominal vs. TIPS)
# ------------------------------------------------------------------------------

r_base <- 0.0180 # 1.80% base real yield
i_base <- 0.0240 # 2.40% base expected inflation
n_base <- fisher_nom_yield(r_base, i_base) # ~4.2216% nominal yield
mat_grid <- c(2, 5, 10, 20, 30)

df_dual <- do.call(rbind, lapply(mat_grid, function(T_m) {
  # Par Nominal Bond (coupon = n_base)
  Dn_nom <- bond_mod_dur_sa(T_m, n_base, n_base)
  Dr_nom <- Dn_nom * (1.0 + i_base / 2.0)
  Di_nom <- Dn_nom * (1.0 + r_base / 2.0)
  
  # Par TIPS Bond (coupon = r_base; inflation sensitivity Di = 0 ignoring lag/floor)
  Dr_tips <- bond_mod_dur_sa(T_m, r_base, r_base)
  Di_tips <- 0.0
  
  rbind(
    data.frame(
      Maturity = paste0(T_m, "Y"), Tenor_Y = T_m, Type = "Nominal Treasury",
      ModDur_Nom = Dn_nom, Dr_Real = Dr_nom, Di_Infl = Di_nom
    ),
    data.frame(
      Maturity = paste0(T_m, "Y"), Tenor_Y = T_m, Type = "TIPS (Real Bond)",
      ModDur_Nom = NA_real_, Dr_Real = Dr_tips, Di_Infl = Di_tips
    )
  )
}))

cat("\n===================================================================\n")
cat(" PART A: DUAL DURATIONS BY MATURITY (r = 1.80%, i = 2.40%) \n")
cat("===================================================================\n\n")

df_dual_print <- data.frame(
  Maturity = df_dual$Maturity,
  Instrument = df_dual$Type,
  ModDur_Dn = ifelse(is.na(df_dual$ModDur_Nom), "—", sprintf("%.2f", df_dual$ModDur_Nom)),
  Real_Dr = sprintf("%.2f", df_dual$Dr_Real),
  Infl_Di = sprintf("%.2f", df_dual$Di_Infl)
)
print(df_dual_print, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART B: 2D LDI Liability Hedging (Partial-COLA Pension Plan)
# ------------------------------------------------------------------------------

# Target Liability: Partial-COLA pension obligation with Dr_L = 12.0, Di_L = 5.0
Dr_L <- 12.0
Di_L <- 5.0

# Hedging Instruments: 20Y Par Nominal Bond & 20Y Par TIPS (+ Cash with Dr=0, Di=0)
nom20 <- subset(df_dual, Tenor_Y == 20 & Type == "Nominal Treasury")
tips20 <- subset(df_dual, Tenor_Y == 20 & Type == "TIPS (Real Bond)")

# 1. Naive Nominal-Only Hedge (matches Dr_L using 20Y Nominal + Cash)
w_nom_naive <- Dr_L / nom20$Dr_Real
w_cash_naive <- 1.0 - w_nom_naive
Dr_naive <- w_nom_naive * nom20$Dr_Real
Di_naive <- w_nom_naive * nom20$Di_Infl

# 2. Exact 2D Dual-Duration Hedge (20Y Nominal + 20Y TIPS + Cash)
# Solve: w_nom * Di_nom = Di_L and w_nom * Dr_nom + w_tips * Dr_tips = Dr_L
w_nom_2d <- Di_L / nom20$Di_Infl
w_tips_2d <- (Dr_L - w_nom_2d * nom20$Dr_Real) / tips20$Dr_Real
w_cash_2d <- 1.0 - w_nom_2d - w_tips_2d
Dr_2d <- w_nom_2d * nom20$Dr_Real + w_tips_2d * tips20$Dr_Real
Di_2d <- w_nom_2d * nom20$Di_Infl + w_tips_2d * tips20$Di_Infl

cat("\n===================================================================\n")
cat(" PART B: 2D LDI HEDGING (TARGET LIABILITY: Dr = 12.0, Di = 5.0) \n")
cat("===================================================================\n\n")

df_ldi <- data.frame(
  Strategy = c(
    "Target Pension Liability",
    "1. Naive Nominal-Only Hedge",
    "2. 2D Dual-Duration Hedge",
    "3. 100% 20Y TIPS (All-TIPS)"
  ),
  Wt_20Y_Nom = c("—", sprintf("%.1f%%", w_nom_naive * 100), sprintf("%.1f%%", w_nom_2d * 100), "0.0%"),
  Wt_20Y_TIPS = c("—", "0.0%", sprintf("%.1f%%", w_tips_2d * 100), "100.0%"),
  Wt_Cash = c("—", sprintf("%.1f%%", w_cash_naive * 100), sprintf("%.1f%%", w_cash_2d * 100), "0.0%"),
  Port_Dr = sprintf("%.2f", c(Dr_L, Dr_naive, Dr_2d, tips20$Dr_Real)),
  Port_Di = sprintf("%.2f", c(Di_L, Di_naive, Di_2d, tips20$Di_Infl))
)
print(df_ldi, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART C: Exact Repricing Stress-Tests Across 3 Macro Shocks
# ------------------------------------------------------------------------------

# Exact repricing of 20Y Nominal & 20Y TIPS under (dr, di, d_liq)
# Note: TIPS yield = r + d_liq (liquidity spread widening hurts TIPS price!)
reprice_20y_nom <- function(dr, di) {
  n_new <- fisher_nom_yield(r_base + dr, i_base + di)
  p0 <- bond_price_sa(20, n_base, n_base)
  p1 <- bond_price_sa(20, n_base, n_new)
  (p1 - p0) / p0
}

reprice_20y_tips <- function(dr, d_liq) {
  r_new <- r_base + dr + d_liq
  p0 <- bond_price_sa(20, r_base, r_base)
  p1 <- bond_price_sa(20, r_base, r_new)
  (p1 - p0) / p0
}

shocks <- list(
  "1. Pure Inflation (+150bp i)"          = c(dr = 0.0000, di = 0.0150, d_liq = 0.0000),
  "2. Real-Rate + Liq (+100bp r, +50bp L)" = c(dr = 0.0100, di = 0.0000, d_liq = 0.0050),
  "3. Stagflation (+150bp i, +75bp r)"     = c(dr = 0.0075, di = 0.0150, d_liq = 0.0035)
)

df_stress <- do.call(rbind, lapply(names(shocks), function(sh_name) {
  s <- shocks[[sh_name]]
  r_nom <- reprice_20y_nom(s["dr"], s["di"])
  r_tips <- reprice_20y_tips(s["dr"], s["d_liq"])
  
  # Liability return (first-order linear dual duration approximation)
  ret_liab <- -(Dr_L * s["dr"] + Di_L * s["di"])
  ret_naive <- w_nom_naive * r_nom
  ret_2d <- w_nom_2d * r_nom + w_tips_2d * r_tips
  ret_alltips <- r_tips
  
  data.frame(
    Shock = sh_name,
    Liab_Ret = ret_liab,
    Naive_Nom_Ret = ret_naive,
    Dual_2D_Ret = ret_2d,
    All_TIPS_Ret = ret_alltips,
    Surplus_Naive = ret_naive - ret_liab,
    Surplus_Dual2D = ret_2d - ret_liab
  )
}))

cat("\n===================================================================\n")
cat(" PART C: STRESS-TEST P&L AND FUNDING SURPLUS IMPACT \n")
cat("===================================================================\n\n")

df_stress_print <- data.frame(
  Scenario = df_stress$Shock,
  Liability = sprintf("%+.2f%%", df_stress$Liab_Ret * 100),
  Naive_Nominal = sprintf("%+.2f%%", df_stress$Naive_Nom_Ret * 100),
  Dual_2D_Hedge = sprintf("%+.2f%%", df_stress$Dual_2D_Ret * 100),
  All_20Y_TIPS = sprintf("%+.2f%%", df_stress$All_TIPS_Ret * 100),
  Surplus_Naive = sprintf("%+.2f%%", df_stress$Surplus_Naive * 100),
  Surplus_Dual2D = sprintf("%+.2f%%", df_stress$Surplus_Dual2D * 100)
)
print(df_stress_print, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART D: 2-Panel Publication Chart
# ------------------------------------------------------------------------------

# Panel 1: 2D Siegel & Waring Dual-Duration Map (Dr vs Di)
df_pts <- data.frame(
  Label = c("Target Liability / 2D Hedge", "Naive Nominal Hedge", "100% 20Y TIPS"),
  Dr = c(Dr_L, Dr_naive, tips20$Dr_Real),
  Di = c(Di_L, Di_naive, tips20$Di_Infl),
  Group = c(
    "2D Dual-Duration Hedge (Matches Both)",
    "Naive Nominal Hedge (Dr Match Only)",
    "100% 20Y TIPS (Zero Di, High Dr)"
  )
)

p1 <- ggplot() +
  geom_line(
    data = subset(df_dual, Type == "Nominal Treasury"),
    aes(x = Dr_Real, y = Di_Infl, linetype = "Nominal Treasuries (45-deg Line)"),
    color = "#64748B", linewidth = 0.95
  ) +
  geom_line(
    data = subset(df_dual, Type == "TIPS (Real Bond)"),
    aes(x = Dr_Real, y = Di_Infl, linetype = "TIPS Curve (Horizontal x-Axis, Di = 0)"),
    color = "#059669", linewidth = 1.1
  ) +
  geom_point(
    data = subset(df_dual, Type == "Nominal Treasury"),
    aes(x = Dr_Real, y = Di_Infl), color = "#64748B", size = 2.2
  ) +
  geom_point(
    data = subset(df_dual, Type == "TIPS (Real Bond)"),
    aes(x = Dr_Real, y = Di_Infl), color = "#059669", size = 2.2
  ) +
  geom_segment(
    aes(x = Dr_naive, y = Di_naive, xend = Dr_L, yend = Di_L),
    arrow = arrow(length = unit(0.22, "cm")),
    color = "#DC2626", linetype = "dotted", linewidth = 0.9
  ) +
  geom_point(data = df_pts, aes(x = Dr, y = Di, color = Group), size = 4.2) +
  annotate(
    "text", x = Dr_L + 0.5, y = Di_L + 0.6,
    label = "Target Liability & 2D Hedge\n(Dr = 12.0, Di = 5.0)",
    hjust = 0, size = 3.1, fontface = "bold", color = "#1E3A8A"
  ) +
  annotate(
    "text", x = Dr_naive + 0.5, y = Di_naive - 0.3,
    label = sprintf("Unhedged Inflation Gap\n(Di = %.1f vs 5.0)", Di_naive),
    hjust = 0, size = 3.0, fontface = "bold", color = "#DC2626"
  ) +
  scale_color_manual(name = NULL, values = c(
    "2D Dual-Duration Hedge (Matches Both)" = "#1E3A8A",
    "Naive Nominal Hedge (Dr Match Only)" = "#DC2626",
    "100% 20Y TIPS (Zero Di, High Dr)" = "#059669"
  )) +
  scale_linetype_manual(name = NULL, values = c(
    "Nominal Treasuries (45-deg Line)" = "dashed",
    "TIPS Curve (Horizontal x-Axis, Di = 0)" = "solid"
  )) +
  coord_cartesian(xlim = c(0, 22), ylim = c(-1.5, 19)) +
  labs(
    title = "Siegel-Waring Dual-Duration Map: Real-Rate (Dr) vs. Inflation (Di) Duration",
    subtitle = "Nominal bonds sit on the 45-deg diagonal; adding TIPS unlocks the interior to match any liability",
    x = "Real-Rate Duration (Dr)",
    y = "Inflation Duration (Di)"
  ) +
  theme_quant() +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

# Panel 2: Surplus Impact & All-TIPS Drawdown Under 3 Shocks
df_p2 <- data.frame(
  Shock = factor(rep(df_stress$Shock, 3), levels = df_stress$Shock),
  Strategy = factor(
    rep(c(
      "Naive Nominal Hedge (Surplus Impact)",
      "2D Dual-Duration Hedge (Surplus Impact)",
      "100% 20Y TIPS (Standalone Return)"
    ), each = nrow(df_stress)),
    levels = c(
      "Naive Nominal Hedge (Surplus Impact)",
      "2D Dual-Duration Hedge (Surplus Impact)",
      "100% 20Y TIPS (Standalone Return)"
    )
  ),
  Value = c(df_stress$Surplus_Naive, df_stress$Surplus_Dual2D, df_stress$All_TIPS_Ret) * 100
)

p2 <- ggplot(df_p2, aes(x = Shock, y = Value, fill = Strategy)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.72), width = 0.62) +
  geom_hline(yintercept = 0, color = "#111827", linewidth = 0.6) +
  geom_text(
    aes(label = sprintf("%+.1f%%", Value), vjust = ifelse(Value >= 0, -0.4, 1.3)),
    position = position_dodge(width = 0.72), size = 2.9, fontface = "bold", color = "#111827"
  ) +
  scale_fill_manual(name = NULL, values = c(
    "Naive Nominal Hedge (Surplus Impact)" = "#DC2626",
    "2D Dual-Duration Hedge (Surplus Impact)" = "#1E3A8A",
    "100% 20Y TIPS (Standalone Return)" = "#059669"
  )) +
  scale_y_continuous(limits = c(min(df_p2$Value) * 1.25, max(c(df_p2$Value, 2)) * 1.3)) +
  labs(
    title = "Why Single-Duration & 'Risk-Free Real Bond' Assumptions Fail Under Shocks",
    subtitle = "Naive Nominal Hedge bleeds on inflation shocks; 100% 20Y TIPS drops sharply on real-rate + liquidity shocks",
    x = NULL,
    y = "Return / Funding Surplus Impact (%)",
    caption = "Beyond Point Estimates #12 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(fill = guide_legend(nrow = 2))

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig14_tips_dual_duration.png")
g_combined <- grid.arrange(p1, p2, ncol = 1, heights = c(1.05, 1.0))
ggsave(out_fig, plot = g_combined, width = 9.8, height = 8.8, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))
