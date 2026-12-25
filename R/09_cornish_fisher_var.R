#' =============================================================================
#' File: 09_cornish_fisher_var.R
#' Module: Fat Tails, Higher Moments & 4th-Order Cornish-Fisher VaR
#' Description:
#'   1. Implements exact 4th-order Cornish-Fisher quantile adjustment (skew + kurtosis).
#'   2. Simulates fat-tailed, negatively skewed daily returns via a 2-regime
#'      Normal Mixture + Jump-Shock DGP calibrated to equity/credit tail moments.
#'   3. Compares Gaussian VaR, Cornish-Fisher VaR, Historical VaR, and Expected
#'      Shortfall (CVaR) at 95% and 99% confidence levels, including breach rates.
#'   4. Checks polynomial monotonicity edge cases for extreme kurtosis.
#'   5. Exports 'vignettes/fig8_cornish_fisher_var.png'.
#' =============================================================================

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
# 1. Sample Higher Moments & 4th-Order Cornish-Fisher Expansion
# ------------------------------------------------------------------------------

sample_moments <- function(r) {
  n <- length(r)
  mu <- mean(r)
  s <- sd(r)
  z <- (r - mu) / s
  skew <- mean(z^3)
  kurt_total <- mean(z^4)
  kurt_excess <- kurt_total - 3.0
  c(mean = mu, sd = s, skew = skew, kurt_total = kurt_total, kurt_excess = kurt_excess)
}

#' 4th-Order Cornish-Fisher Adjusted Quantile
#' @param alpha Lower tail probability (e.g., 0.05 for 95% VaR, 0.01 for 99% VaR)
#' @param skew Sample skewness (S)
#' @param kurt_ex Sample excess kurtosis (K - 3)
cornish_fisher_z <- function(alpha, skew, kurt_ex) {
  z <- qnorm(alpha)
  z_cf <- z +
    (1 / 6) * (z^2 - 1) * skew +
    (1 / 24) * (z^3 - 3 * z) * kurt_ex -
    (1 / 36) * (2 * z^3 - 5 * z) * (skew^2)
  return(z_cf)
}

#' Compute VaR & ES Suite (reported as positive loss percentages)
compute_risk_metrics <- function(r, conf_levels = c(0.95, 0.99)) {
  m <- sample_moments(r)
  mu <- m["mean"]
  sd_r <- m["sd"]
  S <- m["skew"]
  K_ex <- m["kurt_excess"]
  
  out_list <- list()
  
  for (cl in conf_levels) {
    alpha <- 1 - cl
    
    # 1. Gaussian (Normal) VaR & ES
    z_norm <- qnorm(alpha)
    var_norm <- -(mu + z_norm * sd_r)
    es_norm <- -(mu - sd_r * dnorm(z_norm) / alpha)
    
    # 2. 4th-Order Cornish-Fisher VaR
    z_cf <- cornish_fisher_z(alpha, S, K_ex)
    var_cf <- -(mu + z_cf * sd_r)
    
    # 3. Historical (Empirical) VaR & Expected Shortfall (CVaR)
    q_hist <- as.numeric(quantile(r, probs = alpha, type = 7))
    var_hist <- -q_hist
    es_hist <- -mean(r[r <= q_hist])
    
    # Empirical breach rates (how often actual loss exceeded VaR)
    breach_norm <- mean(r < -var_norm)
    breach_cf <- mean(r < -var_cf)
    
    out_list[[length(out_list) + 1]] <- data.frame(
      Confidence = sprintf("%.0f%%", cl * 100),
      Target_Alpha = sprintf("%.2f%%", alpha * 100),
      Gaussian_VaR = sprintf("%.2f%%", var_norm * 100),
      CF_VaR_4th = sprintf("%.2f%%", var_cf * 100),
      Historical_VaR = sprintf("%.2f%%", var_hist * 100),
      Gaussian_ES = sprintf("%.2f%%", es_norm * 100),
      Historical_ES = sprintf("%.2f%%", es_hist * 100),
      Norm_Breach = sprintf("%.2f%%", breach_norm * 100),
      CF_Breach = sprintf("%.2f%%", breach_cf * 100)
    )
  }
  
  list(moments = m, metrics = do.call(rbind, out_list))
}

# ------------------------------------------------------------------------------
# 2. Simulate Fat-Tailed Markets (2-Regime Mixture + Negative Crash Shocks)
# ------------------------------------------------------------------------------

simulate_fat_tail_returns <- function(n_days = 5000,
                                      p_stress = 0.04,
                                      mu_calm = 0.00045,
                                      sd_calm = 0.0075,
                                      mu_stress = -0.016,
                                      sd_stress = 0.032,
                                      seed = 42) {
  set.seed(seed)
  is_stress <- rbinom(n_days, size = 1, prob = p_stress)
  r <- ifelse(
    is_stress == 1,
    rnorm(n_days, mean = mu_stress, sd = sd_stress),
    rnorm(n_days, mean = mu_calm, sd = sd_calm)
  )
  return(r)
}

# A) Equity-like fat-tailed series (target excess kurtosis ~12-15, negative skew)
r_equity <- simulate_fat_tail_returns(
  n_days = 5000,
  p_stress = 0.035,
  mu_calm = 0.0005,
  sd_calm = 0.0080,
  mu_stress = -0.018,
  sd_stress = 0.034,
  seed = 101
)

# B) High-Yield Credit-like series (target excess kurtosis ~22-25, sharper left tail)
r_credit <- simulate_fat_tail_returns(
  n_days = 5000,
  p_stress = 0.025,
  mu_calm = 0.0003,
  sd_calm = 0.0035,
  mu_stress = -0.012,
  sd_stress = 0.020,
  seed = 202
)

res_eq <- compute_risk_metrics(r_equity)
res_cr <- compute_risk_metrics(r_credit)

cat("\n===================================================================\n")
cat(" 1. SIMULATED EQUITY SERIES (EMPIRICAL MOMENTS & RISK METRICS) \n")
cat("===================================================================\n")
cat(sprintf(
  "Mean: %.4f%% | Daily Vol: %.3f%% | Skewness: %.2f | Excess Kurtosis: %.2f\n\n",
  res_eq$moments["mean"] * 100,
  res_eq$moments["sd"] * 100,
  res_eq$moments["skew"],
  res_eq$moments["kurt_excess"]
))
print(res_eq$metrics, row.names = FALSE)

cat("\n===================================================================\n")
cat(" 2. SIMULATED HY CREDIT SERIES (EMPIRICAL MOMENTS & RISK METRICS) \n")
cat("===================================================================\n")
cat(sprintf(
  "Mean: %.4f%% | Daily Vol: %.3f%% | Skewness: %.2f | Excess Kurtosis: %.2f\n\n",
  res_cr$moments["mean"] * 100,
  res_cr$moments["sd"] * 100,
  res_cr$moments["skew"],
  res_cr$moments["kurt_excess"]
))
print(res_cr$metrics, row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Practitioner Caveat: Monotonicity Check of Cornish-Fisher Polynomial
# ------------------------------------------------------------------------------

cat("\n===================================================================\n")
cat(" 3. CORNISH-FISHER MONOTONICITY CHECK (90% -> 99.9%) \n")
cat("===================================================================\n\n")

alphas_check <- c(0.10, 0.05, 0.025, 0.01, 0.005, 0.001)
z_cf_eq <- sapply(alphas_check, cornish_fisher_z,
                  skew = res_eq$moments["skew"],
                  kurt_ex = res_eq$moments["kurt_excess"])
z_cf_cr <- sapply(alphas_check, cornish_fisher_z,
                  skew = res_cr$moments["skew"],
                  kurt_ex = res_cr$moments["kurt_excess"])

df_mono <- data.frame(
  Confidence = sprintf("%.1f%%", (1 - alphas_check) * 100),
  z_Normal = round(qnorm(alphas_check), 3),
  z_CF_Eq = round(z_cf_eq, 3),
  z_CF_Cred = round(z_cf_cr, 3)
)
print(df_mono, row.names = FALSE)
cat("\nNote: Because CF is a polynomial approximation, extreme kurtosis can cause\n")
cat("z_CF to over-expand or lose monotonicity in very deep tails (<0.1%).\n")

# ------------------------------------------------------------------------------
# 4. Visualization: Left Tail Reality vs. Gaussian Illusion (Equity Series)
# ------------------------------------------------------------------------------

mu_eq <- res_eq$moments["mean"]
sd_eq <- res_eq$moments["sd"]
S_eq <- res_eq$moments["skew"]
K_eq <- res_eq$moments["kurt_excess"]

var99_norm <- -(mu_eq + qnorm(0.01) * sd_eq)
var99_cf <- -(mu_eq + cornish_fisher_z(0.01, S_eq, K_eq) * sd_eq)
q99_hist <- as.numeric(quantile(r_equity, 0.01))
es99_hist <- -mean(r_equity[r_equity <= q99_hist])

df_dist <- data.frame(Return = r_equity)
x_grid <- seq(min(r_equity), max(r_equity), length.out = 1000)
df_norm_curve <- data.frame(
  Return = x_grid,
  Density = dnorm(x_grid, mean = mu_eq, sd = sd_eq)
)

# Zoom onto the left tail and core (-8.5% to +4.5%)
p_tail <- ggplot() +
  geom_histogram(
    data = df_dist,
    aes(x = Return, y = after_stat(density)),
    bins = 110, fill = "#94A3B8", alpha = 0.55, color = NA
  ) +
  geom_line(
    data = df_norm_curve,
    aes(x = Return, y = Density, color = "Gaussian Fit (Same Mean & SD)"),
    linewidth = 1.1, linetype = "dashed"
  ) +
  # Vertical Risk Thresholds
  geom_vline(aes(xintercept = -var99_norm, color = "99% Gaussian VaR"), linewidth = 1.1, linetype = "solid") +
  geom_vline(aes(xintercept = -var99_cf, color = "99% Cornish-Fisher VaR (4th Order)"), linewidth = 1.1, linetype = "solid") +
  geom_vline(aes(xintercept = -es99_hist, color = "99% Historical Expected Shortfall (CVaR)"), linewidth = 1.1, linetype = "dotted") +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(-0.085, 0.045)) +
  scale_color_manual(
    name = NULL,
    values = c(
      "Gaussian Fit (Same Mean & SD)" = "#2563EB",
      "99% Gaussian VaR" = "#F59E0B",
      "99% Cornish-Fisher VaR (4th Order)" = "#DC2626",
      "99% Historical Expected Shortfall (CVaR)" = "#7F1D1D"
    )
  ) +
  annotate("text", x = -var99_norm + 0.0015, y = 38,
           label = sprintf("Normal 99%% VaR\n(%.2f%%)", -var99_norm * 100),
           color = "#B45309", fontface = "bold", size = 3.1, hjust = 0) +
  annotate("text", x = -var99_cf - 0.0015, y = 32,
           label = sprintf("Cornish-Fisher 99%% VaR\n(%.2f%%)", -var99_cf * 100),
           color = "#DC2626", fontface = "bold", size = 3.1, hjust = 1) +
  annotate("text", x = -es99_hist + 0.0015, y = 20,
           label = sprintf("99%% ES / CVaR\n(%.2f%%)", -es99_hist * 100),
           color = "#7F1D1D", fontface = "bold", size = 3.1, hjust = 0) +
  labs(
    title = "Why Gaussian VaR Lies About Tail Risk: Skewness & Excess Kurtosis",
    subtitle = sprintf(
      "Daily Returns (Skew = %.2f, Excess Kurtosis = %.2f): 4th-Order Cornish-Fisher captures fat-tail exposure",
      S_eq, K_eq
    ),
    x = "Daily Return (%)",
    y = "Probability Density",
    caption = "Beyond Point Estimates #6 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(color = guide_legend(nrow = 2, byrow = TRUE))

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig8_cornish_fisher_var.png")
ggsave(out_fig, plot = p_tail, width = 9.8, height = 5.8, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))

