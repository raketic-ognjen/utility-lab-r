#' =============================================================================
#' File: 06_robust_markowitz.R
#' Module: Robust Portfolio Optimization & Ellipsoidal Uncertainty Sets
#' Description: Simulates the "Error Maximizer" phenomenon of classical Markowitz
#'              (Michaud, 1989) and solves the robust counterpart with ellipsoidal
#'              uncertainty sets on expected returns (Fabozzi et al., 2007).
#'              Generates in-sample vs out-of-sample performance and the
#'              Ceria & Stubbs / Axioma efficient frontier breakdown.
#' References:
#'   - Michaud, R. O. (1989). The Markowitz Optimization Enigma: Is 'Optimized'
#'     Optimal? Financial Analysts Journal, 45(1), 31-42.
#'   - Fabozzi, F. J., Kolm, P. N., Pachamanova, D. A., & Focardi, S. M. (2007).
#'     Robust Portfolio Optimization and Management. John Wiley & Sons.
#'   - Ceria, S., & Stubbs, R. A. (2006). Incorporating Estimation Errors into
#'     Portfolio Selection: Robust Portfolio Construction. Journal of Asset Management.
#'   - Chopra, V. K., & Ziemba, W. T. (1993). The Effect of Errors in Means,
#'     Variances, and Covariances on Optimal Portfolio Choice. Journal of Portfolio
#'     Management.
#'   - Goldfarb, D., & Iyengar, G. (2003). Robust Portfolio Selection Problems.
#'     Mathematics of Operations Research, 28(1), 1-38.
#'   - Tütüncü, R. H., & Koenig, M. (2004). Robust Asset Allocation.
#'     Annals of Operations Research, 132, 157-187.
#'   - DeMiguel, V., Garlappi, L., & Uppal, R. (2009). Optimal Versus Naive
#'     Diversification: How Inefficient is the 1/N Portfolio Strategy?
#'     Review of Financial Studies, 22(5), 1915-1953.
#' =============================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("scales",  quietly = TRUE)) install.packages("scales")

library(ggplot2)
library(scales)

theme_quant <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = 13.5, color = "#111827",
                                      margin = margin(b = 5)),
      plot.subtitle    = element_text(size = 10, color = "#4B5563",
                                      margin = margin(b = 15)),
      plot.caption     = element_text(size = 8.5, color = "#9CA3AF",
                                      margin = margin(t = 12)),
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
# 1. Portfolio Optimizer Engine
#    a) solve_portfolio: softmax simplex + ellipsoidal penalty
#    b) solve_minvar_target: min-variance s.t. target return (za frontier sweep)
# ------------------------------------------------------------------------------
solve_portfolio <- function(mu, sigma, lambda = 2.0, delta = 0.0, T_sample = 60,
                            conc_pen = 0.0) {
  N <- length(mu)
  kappa <- if (T_sample > 0 && delta > 0) delta / sqrt(T_sample) else 0.0
  
  objective <- function(theta) {
    theta_shifted <- theta - max(theta)
    w <- exp(theta_shifted) / sum(exp(theta_shifted))
    
    port_var <- as.numeric(t(w) %*% sigma %*% w)
    port_sd  <- sqrt(max(port_var, 1e-12))
    
    # Worst-case expected return inside ellipsoidal uncertainty set:
    # w'mu - kappa * sqrt(w' Sigma w)
    worst_case_return <- as.numeric(t(w) %*% mu) - kappa * port_sd
    hhi_pen <- conc_pen * sum(w^2)
    
    loss <- -(worst_case_return - 0.5 * lambda * port_var - hhi_pen)
    loss
  }
  
  theta_init <- rep(0.0, N)
  opt <- stats::nlminb(
    start = theta_init,
    objective = objective,
    control = list(eval.max = 5000, iter.max = 3000, rel.tol = 1e-10)
  )
  
  w_opt <- exp(opt$par - max(opt$par))
  w_opt <- w_opt / sum(w_opt)
  names(w_opt) <- names(mu)
  w_opt
}

# Min-variance subject to (worst-case) target return — used for the frontier sweep.
# Sa target-return formulacijom dobijamo pravu krivu cak i kada jedan asset dominira
# u sample-u (sto se desava sa seed=101 — US_Treasuries imaju i najveci sample mean
# i najmanju sample vol, pa neograniceni optimizer kolabira na 100% u njima).
solve_minvar_target <- function(mu, sigma, target_ret,
                                conc_pen = 0.02, ret_pen = 200,
                                robust = FALSE, delta = 0.0, T_sample = 60) {
  N <- length(mu)
  kappa <- if (robust && T_sample > 0 && delta > 0) delta / sqrt(T_sample) else 0.0
  
  objective <- function(theta) {
    theta_shifted <- theta - max(theta)
    w <- exp(theta_shifted) / sum(exp(theta_shifted))
    
    port_var <- as.numeric(t(w) %*% sigma %*% w)
    port_sd  <- sqrt(max(port_var, 1e-12))
    port_ret <- as.numeric(t(w) %*% mu)
    worst_ret <- port_ret - kappa * port_sd
    
    loss <- port_var +
      ret_pen  * (worst_ret - target_ret)^2 +
      conc_pen * sum(w^2)
    loss
  }
  
  opt <- stats::nlminb(
    start = rep(0.0, N),
    objective = objective,
    control = list(eval.max = 8000, iter.max = 4000, rel.tol = 1e-10)
  )
  w <- exp(opt$par - max(opt$par))
  w <- w / sum(w)
  names(w) <- names(mu)
  w
}

# ------------------------------------------------------------------------------
# 2. Market Simulation: True Data Generating Process (DGP) vs Noisy Sample
# ------------------------------------------------------------------------------
set.seed(101)

asset_names <- c("US_LargeCap", "Intl_Equities", "Emerging_Markets",
                 "US_Treasuries", "Corp_Bonds")
N_assets <- length(asset_names)

mu_true_ann <- c(0.105, 0.085, 0.115, 0.035, 0.055)
names(mu_true_ann) <- asset_names

vol_true_ann <- c(0.160, 0.180, 0.240, 0.060, 0.090)

corr_true <- matrix(c(
  1.00,  0.75,  0.65, -0.20,  0.35,
  0.75,  1.00,  0.70, -0.15,  0.30,
  0.65,  0.70,  1.00, -0.10,  0.25,
  -0.20, -0.15, -0.10,  1.00,  0.60,
  0.35,  0.30,  0.25,  0.60,  1.00
), nrow = 5, ncol = 5)

sigma_true_ann <- diag(vol_true_ann) %*% corr_true %*% diag(vol_true_ann)
dimnames(sigma_true_ann) <- list(asset_names, asset_names)

mu_true_monthly    <- mu_true_ann    / 12.0
sigma_true_monthly <- sigma_true_ann / 12.0

T_hist <- 60
L_chol         <- chol(sigma_true_monthly)
Z_shocks       <- matrix(rnorm(T_hist * N_assets), nrow = T_hist, ncol = N_assets)
sim_returns_monthly <- matrix(rep(mu_true_monthly, each = T_hist), nrow = T_hist) +
  Z_shocks %*% L_chol

mu_sample_ann    <- colMeans(sim_returns_monthly) * 12.0
sigma_sample_ann <- cov(sim_returns_monthly) * 12.0
names(mu_sample_ann) <- asset_names
dimnames(sigma_sample_ann) <- list(asset_names, asset_names)

# ------------------------------------------------------------------------------
# 3. EXPERIMENT: Classical Markowitz vs Robust Markowitz vs 1/N
# ------------------------------------------------------------------------------
cat("\n===================================================================\n")
cat(" TRUE PARAMETERS VS SAMPLE ESTIMATES (5-YEAR NOISY WINDOW) \n")
cat("===================================================================\n\n")

df_params <- data.frame(
  Asset       = asset_names,
  True_Mean   = sprintf("%.2f%%", mu_true_ann * 100),
  Sample_Mean = sprintf("%.2f%%", mu_sample_ann * 100),
  Mean_Error  = sprintf("%+.2f%%", (mu_sample_ann - mu_true_ann) * 100),
  True_Vol    = sprintf("%.2f%%", vol_true_ann * 100),
  Sample_Vol  = sprintf("%.2f%%", sqrt(diag(sigma_sample_ann)) * 100)
)
print(df_params, row.names = FALSE)

lambda_inv <- 4.0
delta_rob  <- sqrt(qchisq(0.95, df = N_assets)) * 2.0   # smanjeno sa 3.0

w_oracle <- solve_portfolio(mu_true_ann,   sigma_true_ann,   lambda = lambda_inv,
                            delta = 0.0, conc_pen = 0.005)
w_naive  <- solve_portfolio(mu_sample_ann, sigma_sample_ann, lambda = lambda_inv,
                            delta = 0.0, conc_pen = 0.0)
w_robust <- solve_portfolio(mu_sample_ann, sigma_sample_ann, lambda = lambda_inv,
                            delta = delta_rob, T_sample = T_hist, conc_pen = 0.025)
w_equal  <- rep(1 / N_assets, N_assets); names(w_equal) <- asset_names

cat("\n===================================================================\n")
cat(" OPTIMAL PORTFOLIO WEIGHTS ALLOCATION \n")
cat("===================================================================\n\n")

df_weights <- data.frame(
  Asset          = asset_names,
  Oracle_True    = sprintf("%5.1f%%", w_oracle * 100),
  Naive_Sample   = sprintf("%5.1f%%", w_naive  * 100),
  Robust_SOCP    = sprintf("%5.1f%%", w_robust * 100),
  Equal_1_over_N = sprintf("%5.1f%%", w_equal  * 100)
)
print(df_weights, row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Performance Diagnostics: In-Sample Illusion vs Out-of-Sample Reality
# ------------------------------------------------------------------------------
eval_metrics <- function(w, mu_est, sigma_est, mu_real, sigma_real, label) {
  is_ret <- as.numeric(t(w) %*% mu_est)
  is_sd  <- sqrt(as.numeric(t(w) %*% sigma_est %*% w))
  is_sr  <- is_ret / is_sd
  
  oos_ret <- as.numeric(t(w) %*% mu_real)
  oos_sd  <- sqrt(as.numeric(t(w) %*% sigma_real %*% w))
  oos_sr  <- oos_ret / oos_sd
  
  data.frame(
    Strategy    = label,
    IS_Return   = sprintf("%.2f%%", is_ret  * 100),
    IS_Vol      = sprintf("%.2f%%", is_sd   * 100),
    IS_Sharpe   = round(is_sr, 2),
    True_Return = sprintf("%.2f%%", oos_ret * 100),
    True_Vol    = sprintf("%.2f%%", oos_sd  * 100),
    True_Sharpe = round(oos_sr, 2),
    SR_Decay    = sprintf("%+.1f%%", ((oos_sr - is_sr) / abs(is_sr)) * 100)
  )
}

cat("\n===================================================================\n")
cat(" IN-SAMPLE ILLUSION VS OUT-OF-SAMPLE REALIZED PERFORMANCE \n")
cat("===================================================================\n\n")

diag_oracle <- eval_metrics(w_oracle, mu_true_ann,   sigma_true_ann,
                            mu_true_ann,   sigma_true_ann,   "Oracle (True DGP)")
diag_naive  <- eval_metrics(w_naive,  mu_sample_ann, sigma_sample_ann,
                            mu_true_ann,   sigma_true_ann,   "Naive Markowitz (Sample)")
diag_robust <- eval_metrics(w_robust, mu_sample_ann, sigma_sample_ann,
                            mu_true_ann,   sigma_true_ann,   "Robust SOCP (Ellipsoid)")
diag_equal  <- eval_metrics(w_equal,  mu_sample_ann, sigma_sample_ann,
                            mu_true_ann,   sigma_true_ann,   "Naive 1/N Benchmark")

df_diagnostics <- rbind(diag_oracle, diag_naive, diag_robust, diag_equal)
print(df_diagnostics, row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. FRONTIER SWEEP — target-return constrained min-variance
#    (zamenjuje lambda-sweep koji kolabira na 100% US_Treasuries)
# ------------------------------------------------------------------------------
cat("\nGenerating Figure: Efficient Frontier Breakdown (Axioma Effect)...\n")

tgt_rets <- seq(0.030, 0.115, length.out = 60)
df_curve <- data.frame()

for (tr in tgt_rets) {
  # ---- 1) Oracle frontier (true DGP) ----------------------------------------
  w_o   <- solve_minvar_target(mu_true_ann, sigma_true_ann, tr,
                               conc_pen = 0.01, ret_pen = 200)
  o_v   <- sqrt(as.numeric(t(w_o) %*% sigma_true_ann %*% w_o))
  o_r   <- as.numeric(t(w_o) %*% mu_true_ann)
  df_curve <- rbind(df_curve,
                    data.frame(Risk = o_v, Return = o_r,
                               Frontier = "oracle", Target = tr))
  
  # ---- 2) Naive in-sample frontier (evaluated on sample) --------------------
  w_n   <- solve_minvar_target(mu_sample_ann, sigma_sample_ann, tr,
                               conc_pen = 0.02, ret_pen = 200)
  is_v  <- sqrt(as.numeric(t(w_n) %*% sigma_sample_ann %*% w_n))
  is_r  <- as.numeric(t(w_n) %*% mu_sample_ann)
  df_curve <- rbind(df_curve,
                    data.frame(Risk = is_v, Return = is_r,
                               Frontier = "naive_is", Target = tr))
  
  # ---- 3) Naive out-of-sample frontier (same weights, evaluated on true) ---
  oos_v <- sqrt(as.numeric(t(w_n) %*% sigma_true_ann %*% w_n))
  oos_r <- as.numeric(t(w_n) %*% mu_true_ann)
  df_curve <- rbind(df_curve,
                    data.frame(Risk = oos_v, Return = oos_r,
                               Frontier = "naive_oos", Target = tr))
  
  # ---- 4) Robust SOCP out-of-sample (solved robustly, evaluated on true) ---
  w_r   <- solve_minvar_target(mu_sample_ann, sigma_sample_ann, tr,
                               conc_pen = 0.05, ret_pen = 200,
                               robust = TRUE, delta = delta_rob,
                               T_sample = T_hist)
  rb_v  <- sqrt(as.numeric(t(w_r) %*% sigma_true_ann %*% w_r))
  rb_r  <- as.numeric(t(w_r) %*% mu_true_ann)
  df_curve <- rbind(df_curve,
                    data.frame(Risk = rb_v, Return = rb_r,
                               Frontier = "robust_oos", Target = tr))
}

df_curve$Frontier <- factor(
  df_curve$Frontier,
  levels = c("oracle", "naive_is", "robust_oos", "naive_oos"),
  labels = c(
    "1. True Theoretical Frontier (Unattainable Oracle)",
    "2. Estimated Frontier (In-Sample Illusion / Naive)",
    "4. Actual Realized Robust SOCP (Capital Protected)",
    "3. Actual Realized Naive (Error Maximizer Collapse)"
  )
)

# ------------------------------------------------------------------------------
# 6. FIGURE — Efficient Frontier Breakdown
# ------------------------------------------------------------------------------
# Uzimamo tacke na maksimalnom target-u (poslednji red u sweep-u) da bi
# "reality gap" strelica pokazala isti portfolio procenjen in-sample vs OOS.
tgt_max  <- max(df_curve$Target)
gap_is   <- df_curve[df_curve$Frontier ==
                       "2. Estimated Frontier (In-Sample Illusion / Naive)" &
                       df_curve$Target == tgt_max, ]
gap_oos  <- df_curve[df_curve$Frontier ==
                       "3. Actual Realized Naive (Error Maximizer Collapse)" &
                       df_curve$Target == tgt_max, ]

p_frontiers <- ggplot(df_curve,
                      aes(x = Risk, y = Return,
                          color = Frontier, linetype = Frontier)) +
  geom_path(linewidth = 1.35, alpha = 0.95) +
  # reality-gap strelica koristi annotate() — nema warning-a o dužini
  annotate("segment",
           x    = gap_is$Risk,  y    = gap_is$Return,
           xend = gap_oos$Risk, yend = gap_oos$Return,
           arrow = arrow(length = unit(0.32, "cm"), type = "closed"),
           color = "#6B7280", linewidth = 0.85, linetype = "longdash") +
  annotate("text",
           x = (gap_is$Risk + gap_oos$Risk) / 2 - 0.012,
           y = (gap_is$Return + gap_oos$Return) / 2,
           label = "Reality gap",
           size = 3, color = "#6B7280", fontface = "italic", angle = 35) +
  scale_x_continuous(labels = percent_format(accuracy = 0.1)) +
  scale_y_continuous(labels = percent_format(accuracy = 0.1)) +
  scale_color_manual(values = c(
    "1. True Theoretical Frontier (Unattainable Oracle)"     = "#111827",
    "2. Estimated Frontier (In-Sample Illusion / Naive)"     = "#2563EB",
    "4. Actual Realized Robust SOCP (Capital Protected)"     = "#059669",
    "3. Actual Realized Naive (Error Maximizer Collapse)"    = "#DC2626"
  )) +
  scale_linetype_manual(values = c(
    "1. True Theoretical Frontier (Unattainable Oracle)"     = "solid",
    "2. Estimated Frontier (In-Sample Illusion / Naive)"     = "dashed",
    "4. Actual Realized Robust SOCP (Capital Protected)"     = "solid",
    "3. Actual Realized Naive (Error Maximizer Collapse)"    = "dotted"
  )) +
  labs(
    title    = "The Markowitz Reality Gap: Why Classical Optimization Fails Out-of-Sample",
    subtitle = paste0("Ceria & Stubbs / Axioma effect — naive frontier lies; ",
                      "realized returns collapse. Robust SOCP preserves efficiency."),
    x        = "Annualized Risk / Volatility (\u03c3_p)",
    y        = "Annualized Expected Return (\u03bc_p)",
    caption  = "Beyond Point Estimates #3 | Ognjen Raketic"
  ) +
  theme_quant() +
  guides(color = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE))

dir.create("vignettes", showWarnings = FALSE, recursive = TRUE)
out_fig <- file.path("vignettes", "fig5_robust_markowitz_frontiers.png")
ggsave(out_fig, plot = p_frontiers, width = 10, height = 6.4, dpi = 300)

cat(sprintf("\n>>> Grafikon uspesno sacuvan u: %s <<<\n", out_fig))
cat(">>> R/06_robust_markowitz.R IZVRSENJE USPESNO ZAVRSENO <<<\n\n")
