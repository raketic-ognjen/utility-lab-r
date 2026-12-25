#' =============================================================================
#' File: 17_fallen_angels_fire_sales.R
#' Module: Fallen Angels, Regulatory Fire Sales & Entry-Timing Uncertainty
#' Description:
#'   1. Models the event-time Cumulative Abnormal Return (CAR) around a
#'      Fallen Angel downgrade (Weeks -20 to +35) using:
#'      - Pre-downgrade anticipation drift (Weeks -15 to 0)
#'      - Regulatory fire-sale liquidity shock at Week 0 (Ellul et al. 2011)
#'      - AR(1) mean-reverting recovery (exponential decay) with stochastic
#'        market/liquidity shocks & secondary-downgrade tail risk.
#'   2. Runs 1,500 Monte Carlo paths across two regimes:
#'      - Pure Fire-Sale Regime (temporary ~4% discount, full mean reversion)
#'      - Mixed Info / 2nd-Downgrade Risk Regime (chance of second shock)
#'   3. Evaluates Entry-Timing Strategies (Week -4, Week 0, Week +4, Week +8, +12)
#'      on Expected Rebound, Win Rate, and 5th-Percentile Worst Drawdown.
#'   4. Exports 2-panel chart 'vignettes/fig16_fallen_angels_fire_sales.png'.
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
# PART A: AR(1) Fire-Sale Recovery + Stochastic Shock Simulation (Weeks -20..+35)
# ------------------------------------------------------------------------------

set.seed(2011)
weeks <- -20:35
n_weeks <- length(weeks)
n_sim <- 1500

# AR(1) persistence of temporary liquidity discount (phi = 0.89 -> half-life ~6 wks)
phi_ar1 <- 0.89
sig_wk <- 0.0065 # 65 bps weekly idiosyncratic/liquidity noise

simulate_fa_paths <- function(n_paths = 1500, allow_2nd_downgrade = TRUE) {
  car_mat <- matrix(0.0, nrow = n_paths, ncol = n_weeks)
  for (i in 1:n_paths) {
    liq_disc <- numeric(n_weeks) # temporary fire-sale discount
    fund_imp <- numeric(n_weeks) # permanent fundamental impairment
    
    # Randomize 2nd downgrade / negative info shock in weeks [+1, +10]
    has_2nd <- allow_2nd_downgrade && (runif(1) < 0.35)
    wk_2nd <- if (has_2nd) sample(which(weeks >= 1 & weeks <= 10), 1) else NA
    
    for (t in 2:n_weeks) {
      w <- weeks[t]
      eps <- rnorm(1, mean = 0, sd = sig_wk)
      
      # 1. Pre-downgrade anticipation & constrained-insurer selling (Weeks -15..-1)
      if (w >= -15 && w <= -1) {
        shock <- -0.0020 + eps
        liq_disc[t] <- phi_ar1 * liq_disc[t - 1] + shock
      } else if (w == 0) {
        # 2. Downgrade event week: forced selling spike (~ -2.0% extra)
        liq_disc[t] <- phi_ar1 * liq_disc[t - 1] - 0.0200 + rnorm(1, 0, 0.009)
      } else if (w >= 1 && w <= 4) {
        # 3. Post-downgrade index rebalance & RBC selling overhang
        liq_disc[t] <- phi_ar1 * liq_disc[t - 1] - 0.0030 + eps
      } else if (w >= 5) {
        # 4. AR(1) exponential decay back toward fundamental value
        liq_disc[t] <- phi_ar1 * liq_disc[t - 1] + eps * 0.75
      } else {
        liq_disc[t] <- phi_ar1 * liq_disc[t - 1] + eps * 0.50
      }
      
      # Permanent fundamental / 2nd-downgrade shock (does NOT mean-revert!)
      if (!is.na(wk_2nd) && t == wk_2nd) {
        fund_imp[t] <- fund_imp[t - 1] - runif(1, 0.035, 0.075)
        liq_disc[t] <- liq_disc[t] - 0.0150
      } else {
        fund_imp[t] <- fund_imp[t - 1]
      }
    }
    car_mat[i, ] <- liq_disc + fund_imp
  }
  car_mat
}

mat_pure <- simulate_fa_paths(n_sim, allow_2nd_downgrade = FALSE)
mat_mixed <- simulate_fa_paths(n_sim, allow_2nd_downgrade = TRUE)

summarize_paths <- function(mat, regime_name) {
  data.frame(
    Week = weeks,
    Regime = regime_name,
    Median = apply(mat, 2, median) * 100,
    P10 = apply(mat, 2, quantile, probs = 0.10) * 100,
    P25 = apply(mat, 2, quantile, probs = 0.25) * 100,
    P75 = apply(mat, 2, quantile, probs = 0.75) * 100,
    P90 = apply(mat, 2, quantile, probs = 0.90) * 100
  )
}

df_pure <- summarize_paths(mat_pure, "Pure Fire-Sale (AR(1) Decay)")
df_mixed <- summarize_paths(mat_mixed, "With 2nd-Downgrade / Info Risk")

# Print Event-Window Checkpoint Table
chk_wks <- c(-15, -5, 0, 4, 10, 20, 35)
chk_idx <- match(chk_wks, weeks)

cat("\n===================================================================\n")
cat(" PART A: EVENT-TIME MCAR & MONTE CARLO BANDS (WEEKS -20 TO +35) \n")
cat("===================================================================\n\n")

df_chk <- data.frame(
  Event_Week = sprintf("%+d", chk_wks),
  Pure_FS_Median = sprintf("%+.2f%%", df_pure$Median[chk_idx]),
  Pure_FS_P10_P90 = sprintf("[%+.2f%%, %+.2f%%]", df_pure$P10[chk_idx], df_pure$P90[chk_idx]),
  Mixed_Median = sprintf("%+.2f%%", df_mixed$Median[chk_idx]),
  Mixed_P10_P90 = sprintf("[%+.2f%%, %+.2f%%]", df_mixed$P10[chk_idx], df_mixed$P90[chk_idx])
)
print(df_chk, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART B: Entry-Timing Strategy Evaluation (Holding Through Week +35)
# ------------------------------------------------------------------------------

entry_weeks <- c(-4, 0, 4, 8, 12)
exit_idx <- which(weeks == 35)

eval_entry <- function(mat, regime_label) {
  do.call(rbind, lapply(entry_weeks, function(ew) {
    e_idx <- which(weeks == ew)
    # Cumulative excess return from entry week to Week +35
    ret_hold <- (mat[, exit_idx] - mat[, e_idx]) * 100
    # Worst drawdown experienced between entry week and Week +35
    max_dd <- apply(mat[, e_idx:exit_idx, drop = FALSE] - mat[, e_idx], 1, min) * 100
    data.frame(
      Regime = regime_label,
      Entry_Week = sprintf("Week %+d", ew),
      Entry_Num = ew,
      Mean_Ret = mean(ret_hold),
      Median_Ret = median(ret_hold),
      Win_Rate_Pct = mean(ret_hold > 0) * 100,
      P05_Ret = as.numeric(quantile(ret_hold, 0.05)),
      P05_Drawdown = as.numeric(quantile(max_dd, 0.05))
    )
  }))
}

df_entry_pure <- eval_entry(mat_pure, "1. Pure Fire-Sale Regime")
df_entry_mixed <- eval_entry(mat_mixed, "2. Mixed Info / 2nd-Downgrade Regime")
df_entry_all <- rbind(df_entry_pure, df_entry_mixed)

cat("\n===================================================================\n")
cat(" PART B: ENTRY TIMING RISK-RETURN (HOLDING TO WEEK +35) \n")
cat("===================================================================\n\n")

df_entry_print <- data.frame(
  Regime = df_entry_all$Regime,
  Entry_Timing = df_entry_all$Entry_Week,
  Mean_Ret = sprintf("%+.2f%%", df_entry_all$Mean_Ret),
  Win_Rate = sprintf("%.1f%%", df_entry_all$Win_Rate_Pct),
  P05_Hold_Ret = sprintf("%+.2f%%", df_entry_all$P05_Ret),
  P05_Max_DD = sprintf("%+.2f%%", df_entry_all$P05_Drawdown)
)
print(df_entry_print, row.names = FALSE)

# ------------------------------------------------------------------------------
# PART C: 2-Panel Publication Chart
# ------------------------------------------------------------------------------

p1 <- ggplot(df_mixed, aes(x = Week)) +
  annotate("rect", xmin = -5, xmax = 5, ymin = -Inf, ymax = Inf, fill = "#FEE2E2", alpha = 0.45) +
  geom_ribbon(aes(ymin = P10, ymax = P90, fill = "10th-90th Pct (With 2nd-Downgrade Tail Risk)"), alpha = 0.25) +
  geom_ribbon(aes(ymin = P25, ymax = P75, fill = "25th-75th Pct (Interquartile Band)"), alpha = 0.35) +
  geom_hline(yintercept = 0, color = "#374151", linetype = "dotted", linewidth = 0.7) +
  geom_vline(xintercept = 0, color = "#DC2626", linetype = "dashed", linewidth = 0.8) +
  annotate("label", x = 0, y = 2.6, label = "Fire-Sale Window\n(Weeks -5 to +5)",
           size = 2.9, fontface = "bold", color = "#991B1B",
           fill = "#FFFFFF", alpha = 0.9, label.size = NA) +
  geom_line(data = df_pure, aes(y = Median, color = "Pure Fire-Sale Median (AR(1) Decay)"), linewidth = 1.15) +
  geom_line(aes(y = Median, color = "Mixed Regime Median (Incl. 2nd-Downgrade Risk)"), linewidth = 1.1, linetype = "dotdash") +
  scale_color_manual(name = NULL, values = c(
    "Pure Fire-Sale Median (AR(1) Decay)" = "#1E3A8A",
    "Mixed Regime Median (Incl. 2nd-Downgrade Risk)" = "#DC2626"
  )) +
  scale_fill_manual(name = NULL, values = c(
    "10th-90th Pct (With 2nd-Downgrade Tail Risk)" = "#94A3B8",
    "25th-75th Pct (Interquartile Band)" = "#3B82F6"
  )) +
  scale_x_continuous(breaks = seq(-20, 35, by = 5)) +
  labs(
    title = "Fallen Angels Event Path: AR(1) Fire-Sale Recovery & Early-Entry Uncertainty",
    subtitle = "1,500 Monte Carlo paths (Weeks -20 to +35): entering too early risks severe 2nd-downgrade tail drawdowns",
    x = "Event Week Relative to Downgrade (Week 0)",
    y = "Cumulative Abnormal Return (%)"
  ) +
  theme_quant() +
  guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

df_entry_all$Entry_f <- factor(df_entry_all$Entry_Week, levels = paste0("Week ", sprintf("%+d", entry_weeks)))

p2 <- ggplot(df_entry_all, aes(x = Entry_f, y = Mean_Ret, fill = Regime)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.76), width = 0.64) +
  geom_errorbar(aes(ymin = P05_Drawdown, ymax = Mean_Ret),
                position = position_dodge(width = 0.76), width = 0.22, color = "#111827", linewidth = 0.65) +
  geom_hline(yintercept = 0, color = "#111827", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%+.1f%%\n(%.1f%%)", Mean_Ret, P05_Drawdown)),
            position = position_dodge(width = 0.76),
            vjust = ifelse(df_entry_all$Mean_Ret >= 0, -0.35, -1.0),
            size = 2.5, fontface = "bold", color = "#111827") +
  scale_fill_manual(name = NULL, values = c(
    "1. Pure Fire-Sale Regime" = "#059669",
    "2. Mixed Info / 2nd-Downgrade Regime" = "#DC2626"
  )) +
  scale_y_continuous(limits = c(min(df_entry_all$P05_Drawdown) * 1.18, max(df_entry_all$Mean_Ret) * 1.70)) +
  labs(
    title = "Entry-Timing Trade-Off (Hold to Week +35): Mean Rebound vs. 5th-Pct Drawdown",
    subtitle = "Labels show Mean Return (5th-Pct Max Drawdown in parentheses); Week +4 balances rebound vs. tail risk",
    x = "Entry Timing",
    y = "Return / 5th-Pct Drawdown (%)",
    caption = "Beyond Point Estimates #14 | Ognjen Raketic"
  ) +
  theme_quant()

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig16_fallen_angels_fire_sales.png")
g_combined <- grid.arrange(p1, p2, ncol = 1, heights = c(1.18, 0.95))
ggsave(out_fig, plot = g_combined, width = 9.8, height = 9.0, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))
