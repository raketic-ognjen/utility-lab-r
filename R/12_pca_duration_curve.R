#' =============================================================================
#' File: 12_pca_duration_curve.R
#' Module: Beyond Duration — Yield Curve PCA & Factor-Neutral Hedging
#' Description:
#'   1. Uses the empirical US Treasury par-yield change correlation matrix
#'      from Munk (2011, Table 8.1 / Canabarro 1995) across 8 tenors
#'      (0.25Y to 30Y).
#'   2. Performs eigen-decomposition to extract PC1 (Level), PC2 (Slope), and
#'      PC3 (Curvature) loadings and variance explained.
#'   3. Constructs a duration-matched Bullet (5Y) vs. Barbell (1Y + 20Y) pair
#'      and evaluates P&L under Parallel, Slope (PC2), and Curvature (PC3) shocks.
#'   4. Computes exact 2-factor PCA hedge ratios neutralizing both PC1 and PC2.
#'   5. Exports 2-panel chart 'vignettes/fig11_pca_yield_curve.png'.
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
      strip.text = element_text(face = "bold", size = 10.5, color = "#111827", hjust = 0),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#F3F4F6", linewidth = 0.6),
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.position = "bottom"
    )
}

# ------------------------------------------------------------------------------
# 1. Empirical Correlation Matrix (Munk Table 8.1 / Canabarro 1995)
# ------------------------------------------------------------------------------

tenors <- c(0.25, 0.5, 1, 2, 5, 10, 20, 30)
tenor_labels <- c("3M", "6M", "1Y", "2Y", "5Y", "10Y", "20Y", "30Y")
N <- length(tenors)

R_emp <- matrix(c(
  1.00, 0.85, 0.80, 0.72, 0.61, 0.52, 0.46, 0.46,
  0.85, 1.00, 0.90, 0.85, 0.76, 0.68, 0.63, 0.62,
  0.80, 0.90, 1.00, 0.94, 0.87, 0.79, 0.73, 0.73,
  0.72, 0.85, 0.94, 1.00, 0.95, 0.88, 0.82, 0.82,
  0.61, 0.76, 0.87, 0.95, 1.00, 0.96, 0.92, 0.91,
  0.52, 0.68, 0.79, 0.88, 0.96, 1.00, 0.97, 0.96,
  0.46, 0.63, 0.73, 0.82, 0.92, 0.97, 1.00, 0.97,
  0.46, 0.62, 0.73, 0.82, 0.91, 0.96, 0.97, 1.00
), nrow = N, ncol = N, byrow = TRUE,
dimnames = list(tenor_labels, tenor_labels))

# Realistic annualized yield change volatilities (in decimal yield units)
# Short-to-belly yields typically exhibit slightly higher vol than the 30Y anchor
vol_bps <- c(95, 98, 105, 112, 108, 96, 86, 80) / 10000

Sigma_yield <- diag(vol_bps) %*% R_emp %*% diag(vol_bps)
dimnames(Sigma_yield) <- list(tenor_labels, tenor_labels)

# ------------------------------------------------------------------------------
# 2. Eigen-Decomposition (PCA on Covariance Matrix of Yield Changes)
# ------------------------------------------------------------------------------

eig <- eigen(Sigma_yield, symmetric = TRUE)
var_exp <- eig$values / sum(eig$values)
cum_exp <- cumsum(var_exp)

# Enforce consistent sign conventions:
# PC1 (Level): all positive
# PC2 (Slope): negative short end, positive long end
# PC3 (Curvature): positive wings (3M, 30Y), negative belly (2Y-10Y)
V <- eig$vectors
if (mean(V[, 1]) < 0) V[, 1] <- -V[, 1]
if (V[N, 2] < V[1, 2]) V[, 2] <- -V[, 2]
if (V[5, 3] > 0) V[, 3] <- -V[, 3] # Ensure 5Y belly is negative for butterfly convention

colnames(V) <- paste0("PC", 1:N)
rownames(V) <- tenor_labels

# Scaled factor shocks (1 standard deviation move of each PC in basis points)
sd_pc <- sqrt(eig$values)
shock_1sd_bps <- sweep(V[, 1:3], 2, sd_pc[1:3], "*") * 10000

cat("\n===================================================================\n")
cat(" 1. PCA VARIANCE EXPLAINED (US TREASURY EMPIRICAL STRUCTURE) \n")
cat("===================================================================\n\n")

df_var <- data.frame(
  Component = c("PC1 (Level)", "PC2 (Slope)", "PC3 (Curvature)", "PC4 (Higher Order)"),
  Eigenvalue = sprintf("%.2e", eig$values[1:4]),
  Factor_SD = sprintf("%.1f bps", sd_pc[1:4] * 10000),
  Var_Expl = sprintf("%.2f%%", var_exp[1:4] * 100),
  Cum_Var = sprintf("%.2f%%", cum_exp[1:4] * 100)
)
print(df_var, row.names = FALSE)

cat("\n===================================================================\n")
cat(" 2. FACTOR LOADINGS (UNIT EIGENVECTORS) & 1-SD YIELD SHOCKS (BPS) \n")
cat("===================================================================\n\n")

df_load <- data.frame(
  Tenor = tenor_labels,
  PC1_Load = round(V[, 1], 3),
  PC2_Load = round(V[, 2], 3),
  PC3_Load = round(V[, 3], 3),
  PC1_1SD_bp = round(shock_1sd_bps[, 1], 1),
  PC2_1SD_bp = round(shock_1sd_bps[, 2], 1),
  PC3_1SD_bp = round(shock_1sd_bps[, 3], 1)
)
print(df_load, row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Bullet vs. Barbell (Duration-Matched) Under Non-Parallel Shocks
# ------------------------------------------------------------------------------

# Base upward-sloping zero-coupon yield curve
y_curve <- c(0.036, 0.037, 0.038, 0.040, 0.042, 0.045, 0.047, 0.048)
names(y_curve) <- tenor_labels

# Semi-annual compounding so ModDur = T / (1 + y/2)
mod_dur <- tenors / (1 + y_curve / 2)
names(mod_dur) <- tenor_labels

# Bullet Portfolio: 100% in 5Y zero-coupon bond
w_bullet <- rep(0, N); names(w_bullet) <- tenor_labels
w_bullet["5Y"] <- 1.0
D_target <- as.numeric(sum(w_bullet * mod_dur))

# Barbell Portfolio: 1Y and 20Y matched to EXACTLY the same Modified Duration as 5Y Bullet
w_1Y <- (mod_dur["20Y"] - D_target) / (mod_dur["20Y"] - mod_dur["1Y"])
w_20Y <- 1.0 - w_1Y
w_barbell <- rep(0, N); names(w_barbell) <- tenor_labels
w_barbell["1Y"] <- w_1Y
w_barbell["20Y"] <- w_20Y

# Exact zero-coupon repricing
price_zcb <- function(T_mat, y) 100 / (1 + y / 2)^(2 * T_mat)

calc_port_ret <- function(weights, dy_vec) {
  p0 <- price_zcb(tenors, y_curve)
  p1 <- price_zcb(tenors, y_curve + dy_vec)
  asset_rets <- (p1 - p0) / p0
  sum(weights * asset_rets)
}

# Scenarios:
dy_parallel <- rep(0.0050, N)          # +50 bps parallel shift
dy_pc2_1sd  <- V[, 2] * sd_pc[2] * 1.5 # 1.5 SD Slope Steepening shock
dy_pc3_1sd  <- V[, 3] * sd_pc[3] * 2.0 # 2.0 SD Curvature (Butterfly) shock

scenarios <- list(
  "Parallel (+50 bps)"      = dy_parallel,
  "Slope Twist (1.5 SD PC2)" = dy_pc2_1sd,
  "Curvature (2.0 SD PC3)"   = dy_pc3_1sd
)

cat("\n===================================================================\n")
cat(" 3. DURATION-MATCHED BULLET (5Y) VS. BARBELL (1Y + 20Y) \n")
cat("===================================================================\n")
cat(sprintf("Bullet Weights : 100.0%% in 5Y | ModDur = %.3f\n", sum(w_bullet * mod_dur)))
cat(sprintf("Barbell Weights: %.1f%% in 1Y + %.1f%% in 20Y | ModDur = %.3f\n\n",
            w_1Y * 100, w_20Y * 100, sum(w_barbell * mod_dur)))

df_scen <- do.call(rbind, lapply(names(scenarios), function(sc_name) {
  dy <- scenarios[[sc_name]]
  r_bul <- calc_port_ret(w_bullet, dy)
  r_bar <- calc_port_ret(w_barbell, dy)
  data.frame(
    Scenario = sc_name,
    Bullet_5Y_Ret = sprintf("%+.2f%%", r_bul * 100),
    Barbell_1_20_Ret = sprintf("%+.2f%%", r_bar * 100),
    Spread_Bar_Bul = sprintf("%+.2f%%", (r_bar - r_bul) * 100)
  )
}))
print(df_scen, row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. 2-Factor PCA Neutrality: Hedging 5Y Bullet with 2Y + 10Y Bonds
# ------------------------------------------------------------------------------

# Factor durations: FD_k = sum_i w_i * ModDur_i * V_{i, k}
fd_bullet <- c(
  PC1 = sum(w_bullet * mod_dur * V[, 1]),
  PC2 = sum(w_bullet * mod_dur * V[, 2])
)

# Hedge instruments: 2Y and 10Y zero-coupon bonds (dollar weights h_2Y, h_10Y per $1 of Bullet)
H_mat <- matrix(c(
  mod_dur["2Y"] * V["2Y", 1], mod_dur["10Y"] * V["10Y", 1],
  mod_dur["2Y"] * V["2Y", 2], mod_dur["10Y"] * V["10Y", 2]
), nrow = 2, ncol = 2, byrow = TRUE)

h_pca <- solve(H_mat, -fd_bullet)
names(h_pca) <- c("h_2Y", "h_10Y")

# Compare with naive Duration-Only hedge using just 10Y bond:
w_hedged_naive <- w_bullet
w_hedged_naive["10Y"] <- -D_target / mod_dur["10Y"]

w_hedged_pca <- w_bullet
w_hedged_pca["2Y"]  <- h_pca["h_2Y"]
w_hedged_pca["10Y"] <- h_pca["h_10Y"]

# Out-of-sample variance reduction across 1,000 random empirical yield shocks
set.seed(123)
L_cov <- chol(Sigma_yield)
Z_sim <- matrix(rnorm(1000 * N), nrow = 1000, ncol = N)
dY_sim <- Z_sim %*% L_cov

ret_unhedged  <- apply(dY_sim, 1, function(dy) -sum(w_bullet * mod_dur * dy))
ret_dur_hedge <- apply(dY_sim, 1, function(dy) -sum(w_hedged_naive * mod_dur * dy))
ret_pca_hedge <- apply(dY_sim, 1, function(dy) -sum(w_hedged_pca * mod_dur * dy))

cat("\n===================================================================\n")
cat(" 4. HEDGING 5Y BULLET: NAIVE DURATION HEDGE VS. 2-FACTOR PCA HEDGE \n")
cat("===================================================================\n")
cat(sprintf("Naive Duration Hedge (10Y only) : %.3f in 10Y\n", w_hedged_naive["10Y"]))
cat(sprintf("2-Factor PCA Hedge (2Y + 10Y)   : %.3f in 2Y, %.3f in 10Y\n\n", h_pca["h_2Y"], h_pca["h_10Y"]))

df_hedge <- data.frame(
  Portfolio = c(
    "Unhedged 5Y Bullet",
    "Naive Duration Hedge (10Y only)",
    "2-Factor PCA Hedge (2Y + 10Y)"
  ),
  Ann_Return_Vol = sprintf("%.2f%%", c(sd(ret_unhedged), sd(ret_dur_hedge), sd(ret_pca_hedge)) * 100),
  Var_Reduction = c(
    "0.0%",
    sprintf("%.1f%%", (1 - var(ret_dur_hedge) / var(ret_unhedged)) * 100),
    sprintf("%.1f%%", (1 - var(ret_pca_hedge) / var(ret_unhedged)) * 100)
  )
)
print(df_hedge, row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Visualization: 2-Panel Publication Chart
# ------------------------------------------------------------------------------

df_load_plot <- data.frame(
  Tenor = factor(rep(tenor_labels, 3), levels = tenor_labels),
  Component = factor(
    rep(c(
      sprintf("PC1: Level (%.1f%% var)", var_exp[1] * 100),
      sprintf("PC2: Slope (%.1f%% var)", var_exp[2] * 100),
      sprintf("PC3: Curvature (%.1f%% var)", var_exp[3] * 100)
    ), each = N),
    levels = c(
      sprintf("PC1: Level (%.1f%% var)", var_exp[1] * 100),
      sprintf("PC2: Slope (%.1f%% var)", var_exp[2] * 100),
      sprintf("PC3: Curvature (%.1f%% var)", var_exp[3] * 100)
    )
  ),
  Loading = c(V[, 1], V[, 2], V[, 3])
)

df_scen_plot <- data.frame(
  Scenario = factor(rep(names(scenarios), each = 2), levels = names(scenarios)),
  Portfolio = factor(
    rep(c("Bullet (100% 5Y)", "Barbell (1Y + 20Y)"), times = 3),
    levels = c("Bullet (100% 5Y)", "Barbell (1Y + 20Y)")
  ),
  Return = c(
    calc_port_ret(w_bullet, scenarios[[1]]) * 100, calc_port_ret(w_barbell, scenarios[[1]]) * 100,
    calc_port_ret(w_bullet, scenarios[[2]]) * 100, calc_port_ret(w_barbell, scenarios[[2]]) * 100,
    calc_port_ret(w_bullet, scenarios[[3]]) * 100, calc_port_ret(w_barbell, scenarios[[3]]) * 100
  )
)

p1 <- ggplot(df_load_plot, aes(x = Tenor, y = Loading, color = Component, group = Component)) +
  geom_hline(yintercept = 0, color = "#9CA3AF", linetype = "dotted") +
  geom_line(linewidth = 1.15) +
  geom_point(size = 2.4) +
  scale_color_manual(values = c("#1E3A8A", "#DC2626", "#059669")) +
  labs(
    title = "Beyond Duration: Yield Curve PCA (Munk / Canabarro Empirical Structure)",
    subtitle = sprintf(
      "First 3 PCs explain %.1f%% of total yield variance (Level %.1f%%, Slope %.1f%%, Curvature %.1f%%)",
      cum_exp[3] * 100, var_exp[1] * 100, var_exp[2] * 100, var_exp[3] * 100
    ),
    x = "Treasury Tenor",
    y = "Eigenvector Loading",
    color = NULL
  ) +
  theme_quant()

p2 <- ggplot(df_scen_plot, aes(x = Scenario, y = Return, fill = Portfolio)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.72), width = 0.62) +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.6) +
  scale_fill_manual(values = c("Bullet (100% 5Y)" = "#1E3A8A", "Barbell (1Y + 20Y)" = "#DC2626")) +
  labs(
    title = "Same Modified Duration, Opposite Exposure to Slope & Curvature",
    subtitle = sprintf(
      "Both portfolios have exact ModDur = %.2f, yet diverge sharply under non-parallel shifts",
      D_target
    ),
    x = NULL,
    y = "Portfolio Return (%)",
    fill = NULL,
    caption = "Beyond Point Estimates #9 | Ognjen Raketic"
  ) +
  theme_quant()

if (!dir.exists("vignettes")) dir.create("vignettes", recursive = TRUE)
out_fig <- file.path("vignettes", "fig11_pca_yield_curve.png")
g_combined <- grid.arrange(p1, p2, ncol = 1, heights = c(1.05, 1.0))
ggsave(out_fig, plot = g_combined, width = 9.5, height = 8.2, dpi = 300)
cat(sprintf("\n>>> Grafikon sacuvan u: %s <<<\n", out_fig))

