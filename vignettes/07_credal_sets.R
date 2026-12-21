# ==============================================================================
# File: 07_credal_sets.R
# Module: Imprecise Probabilities, Credal Bounds & Gamma-Maximin CPPI
# Description: Computes Wilson score credal bounds, Imprecise Dirichlet Model
#              (IDM) regime bounds, and simulates CPPI gap-breach probabilities
#              under epistemic jump-parameter uncertainty for Article #4.
# ==============================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")
library(ggplot2)
library(scales)

theme_quant <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = 13.5, color = "#111827", margin = margin(b = 5)),
      plot.subtitle = element_text(size = 10, color = "#4B5563", margin = margin(b = 15)),
      plot.caption = element_text(size = 8.5, color = "#9CA3AF", margin = margin(t = 12)),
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
# 1. Wilson Score Credal Interval (Binary Tail Events)
# ------------------------------------------------------------------------------
wilson_credal_bound <- function(k, n, conf_level = 0.95) {
  z <- qnorm(1 - (1 - conf_level) / 2)
  p_hat <- k / n
  denom <- 1 + (z^2 / n)
  center <- (p_hat + (z^2 / (2 * n))) / denom
  half_width <- (z / denom) * sqrt((p_hat * (1 - p_hat) / n) + (z^2 / (4 * n^2)))
  c(lower = center - half_width, point = p_hat, upper = center + half_width)
}

cat("\n===================================================================\n")
cat("  1. WILSON SCORE CREDAL BOUND (SPY DAILY DROPS < -5%, N = 1,758)  \n")
cat("===================================================================\n\n")

spy_tail <- wilson_credal_bound(k = 6, n = 1758, conf_level = 0.95)
cat(sprintf(
  "Point Estimate: %.4f%% | 95%% Wilson Credal Interval: [%.4f%%, %.4f%%]\n",
  spy_tail["point"] * 100, spy_tail["lower"] * 100, spy_tail["upper"] * 100
))
cat(sprintf("Asymmetry Ratio (Upper / Lower): %.2fx\n", spy_tail["upper"] / spy_tail["lower"]))

# ------------------------------------------------------------------------------
# 2. Imprecise Dirichlet Model (IDM) for Small-Sample Regimes
# ------------------------------------------------------------------------------
idm_credal_bound <- function(counts, s = 2.0) {
  N <- sum(counts)
  data.frame(
    State = names(counts),
    Count = as.numeric(counts),
    Point_Est = sprintf("%.2f%%", (counts / N) * 100),
    Credal_Lower = sprintf("%.2f%%", (counts / (N + s)) * 100),
    Credal_Upper = sprintf("%.2f%%", ((counts + s) / (N + s)) * 100)
  )
}

cat("\n===================================================================\n")
cat("  2. IMPRECISE DIRICHLET MODEL (N = 60 MONTHS, UNSEEN CRASH STATE) \n")
cat("===================================================================\n\n")

regime_counts <- c(Calm = 52, Volatile = 8, Extreme_Crash = 0)
print(idm_credal_bound(regime_counts, s = 2.0), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. CPPI Gap-Breach Simulation Under Epistemic Jump Uncertainty
# ------------------------------------------------------------------------------
# Credal parameter box: lambda in [0.30, 1.20], mu_J in [-0.32, -0.15]
simulate_cppi_breach <- function(m_grid, lambda_val, mu_j, sigma_j = 0.08,
                                 n_paths = 20000, n_days = 252, floor_pct = 0.85,
                                 mu_asset = 0.08, sigma_asset = 0.16, rf = 0.02,
                                 seed = 42) {
  set.seed(seed)
  dt <- 1 / n_days
  breach_probs <- numeric(length(m_grid))
  
  z_diff <- matrix(rnorm(n_paths * n_days), nrow = n_paths, ncol = n_days)
  n_jumps <- matrix(rpois(n_paths * n_days, lambda = lambda_val * dt), nrow = n_paths, ncol = n_days)
  
  jump_shock <- matrix(0, nrow = n_paths, ncol = n_days)
  jump_idx <- which(n_jumps > 0)
  if (length(jump_idx) > 0) {
    for (idx in jump_idx) {
      k_j <- n_jumps[idx]
      jump_shock[idx] <- sum(rnorm(k_j, mean = mu_j, sd = sigma_j))
    }
  }
  
  drift_step <- (mu_asset - 0.5 * sigma_asset^2) * dt
  vol_step <- sigma_asset * sqrt(dt)
  r_risky <- pmax(exp(drift_step + vol_step * z_diff + jump_shock) - 1.0, -0.99)
  r_safe <- rf * dt
  
  for (k in seq_along(m_grid)) {
    m <- m_grid[k]
    V <- rep(1.0, n_paths)
    F_floor <- rep(floor_pct, n_paths)
    breached <- rep(FALSE, n_paths)
    
    for (t in 1:n_days) {
      cushion <- pmax(V - F_floor, 0.0)
      expo <- pmin(m * cushion, V) # No leverage cap > 100%
      w_risky <- expo / V
      V <- V * (1.0 + w_risky * r_risky[, t] + (1.0 - w_risky) * r_safe)
      F_floor <- F_floor * (1.0 + r_safe)
      breached <- breached | (V < F_floor)
    }
    breach_probs[k] <- mean(breached)
  }
  
  return(breach_probs)
}

cat("\nRunning CPPI Gap-Breach Monte Carlo across multipliers m...\n")
m_grid <- seq(1.5, 4.5, by = 0.2)

prob_midpoint <- simulate_cppi_breach(m_grid, lambda_val = 0.75, mu_j = -0.235, seed = 101)
prob_worst    <- simulate_cppi_breach(m_grid, lambda_val = 1.20, mu_j = -0.32,  seed = 101)

df_cppi <- data.frame(
  Multiplier = m_grid,
  Midpoint   = prob_midpoint,
  Worst_Case = prob_worst
)

cat("\n===================================================================\n")
cat("  3. CPPI 1Y GAP-BREACH PROBABILITY (5% SOLVENCY TOLERANCE)        \n")
cat("===================================================================\n\n")

print(data.frame(
  m                 = df_cppi$Multiplier,
  Midpoint_Breach   = sprintf("%.2f%%", df_cppi$Midpoint * 100),
  Worst_Case_Breach = sprintf("%.2f%%", df_cppi$Worst_Case * 100)
), row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Plot: Midpoint Illusion vs. Credal Worst-Case Envelope
# ------------------------------------------------------------------------------
lbl_mid   <- "Midpoint Point Estimate (\u03bb=0.75, \u03bc_J=-0.235)"
lbl_worst <- "Upper Credal Boundary (\u03bb=1.20, \u03bc_J=-0.32)"

df_plot <- data.frame(
  Multiplier = rep(m_grid, 2),
  BreachProb = c(prob_midpoint, prob_worst),
  Calibration = factor(
    rep(c(lbl_mid, lbl_worst), each = length(m_grid)),
    levels = c(lbl_worst, lbl_mid)
  )
)

m_mid_5   <- approx(x = prob_midpoint, y = m_grid, xout = 0.05)$y
m_worst_5 <- approx(x = prob_worst,    y = m_grid, xout = 0.05)$y

p_credal <- ggplot() +
  geom_ribbon(data = df_cppi, aes(x = Multiplier, ymin = Midpoint, ymax = Worst_Case),
              fill = "#DC2626", alpha = 0.12) +
  geom_line(data = df_plot, aes(x = Multiplier, y = BreachProb, color = Calibration, linetype = Calibration),
            linewidth = 1.25) +
  geom_hline(yintercept = 0.05, color = "#111827", linetype = "dotted", linewidth = 0.9) +
  annotate("text", x = 1.55, y = 0.068,
           label = "5% Annual Gap-Breach Tolerance",
           color = "#111827", fontface = "bold", size = 3.3, hjust = 0) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, max(prob_worst) * 1.08)) +
  scale_x_continuous(breaks = seq(1.5, 4.5, by = 0.5)) +
  scale_color_manual(values = setNames(c("#DC2626", "#2563EB"), c(lbl_worst, lbl_mid))) +
  scale_linetype_manual(values = setNames(c("solid", "dashed"), c(lbl_worst, lbl_mid))) +
  labs(
    title = "Epistemic Uncertainty in Tail Risk: Midpoint vs. Credal Calibration",
    subtitle = "CPPI 1-Year Gap-Breach Probability across multipliers (m): shaded area shows parameter ambiguity",
    x = "CPPI Risk Multiplier (m)",
    y = "1-Year Floor Breach Probability",
    caption = "Beyond Point Estimates #4 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(color = guide_legend(nrow = 2, byrow = TRUE))

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig6_credal_cppi_breach.png")
ggsave(out_fig, plot = p_credal, width = 9.5, height = 5.8, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))

