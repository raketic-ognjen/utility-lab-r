# utility-lab-r
**Computational Laboratory for Expected Utility, Quantitative Portfolio Risk, and Fixed-Income Market Frictions in R**

`utility-lab-r` is a self-contained analytical and numerical R framework accompanying the *Beyond Point Estimates* quantitative finance research series. It progresses from foundational von Neumann–Morgenstern (vNM) utility theory and Arrow–Pratt risk aversion through robust portfolio optimization, jump-diffusion option pricing, and multi-dimensional fixed-income and credit-risk modeling.

The repository is designed for quantitative finance, actuarial solvency modeling, and stochastic optimal control under non-Gaussian (skewed, heavy-tailed, and regime-dependent) return distributions.

---

## Repository Structure

```text
utility-lab-r/
├── R/
│   ├── 01_utility_functions.R          # Core vNM utility specifications (CRRA, CARA, HARA, quadratic) & derivatives
│   ├── 02_arrow_pratt.R                # Absolute (ARA) & Relative Risk Aversion (RRA) coefficients and curvature diagnostics
│   ├── 03_certainty_equiv.R            # Exact numerical certainty equivalents, Jensen risk premiums & Pratt approximations
│   ├── 04_wealth_experiment.R          # Wealth-scaling simulations under DARA/CRRA preferences & skewed/jump shocks
│   ├── 06_robust_markowitz.R           # Ambiguity-averse / robust Markowitz efficient frontiers
│   ├── 08_shrinkage_black_litterman.R  # Covariance shrinkage & Black–Litterman posterior allocation
│   ├── 09_cornish_fisher_var.R         # Higher-moment tail risk & Cornish–Fisher VaR expansion
│   ├── 10_dynamic_cppi_vs_60_40.R      # Dynamic CPPI floor protection vs. static 60/40 allocation
│   ├── 11_bsm_pde_vs_merton_jumps.R    # Black–Scholes–Merton PDE vs. Merton jump-diffusion crash skew
│   ├── 12_pca_duration_curve.R         # Yield-curve PCA decomposition & multi-factor duration risk
│   ├── 13_duration_targeting_ytm.R     # Duration targeting vs. YTM reinvestment illusions across horizons
│   ├── 14_nelson_siegel_term_premium.R # Nelson–Siegel term structure regimes & term premia
│   ├── 15_tips_dual_duration.R         # TIPS dual duration (real-rate Dr vs. inflation Di) & 2D LDI hedging
│   ├── 16_credit_spread_puzzle_i2.R    # Credit-spread puzzle, Merton (1974), First-Passage & I² incomplete info
│   ├── 17_fallen_angels_fire_sales.R   # Fallen Angels downgrade paths, AR(1) fire-sale decay & entry-timing MC
│   ├── 18_high_yield_skew_crisis.R     # High-Yield skewness/kurtosis, Cornish–Fisher VaR & 60/40 funding tests
│   └── 19_em_bonds_fx_sovereign.R      # EM Local (unhedged vs. FX-hedged) vs. Hard Currency & spread drivers
├── tests/
│   └── test_derivations.R              # Analytical vs. finite-difference verification of u'(W), u''(W), ARA, RRA & CE
└── vignettes/
    ├── 05_visualizations.R             # Reproducible script generating foundational utility diagnostics
    ├── 07_credal_sets.R                # Credal-set uncertainty & CPPI breach probability visualization
    ├── fig1_jensen_risk_premium.png
    ├── fig2_dara_wealth_scaling.png
    ├── fig3_pratt_volatility_breakdown.png
    ├── fig4_crash_risk_vs_variance.png
    ├── fig5_robust_markowitz_frontiers.png
    ├── fig6_credal_cppi_breach.png
    ├── fig7_shrinkage_bl.png
    ├── fig8_cornish_fisher_var.png
    ├── fig9_cppi_vs_60_40.png
    ├── fig10_crash_skew_merton_bsm.png
    ├── fig11_pca_yield_curve.png
    ├── fig12_duration_targeting_ytm.png
    ├── fig13_nelson_siegel_term_premium.png
    ├── fig14_tips_dual_duration.png
    ├── fig15_credit_spread_puzzle_i2.png
    ├── fig16_fallen_angels_fire_sales.png
    ├── fig17_high_yield_skew_crisis.png
    └── fig18_em_bonds_fx_sovereign.png
```

Methodological Scope
1. Foundational Utility & Risk Aversion (01–04, 05)
 * Utility Specifications & Derivatives (R/01_utility_functions.R): Parameterized CRRA (power & logarithmic), CARA (exponential), HARA, and quadratic utility functions alongside exact marginal derivatives $u'(W)$ and $u''(W)$.
 * Arrow–Pratt Measures (R/02_arrow_pratt.R): Absolute Risk Aversion $A(W) = -u''(W)/u'(W)$ and Relative Risk Aversion $R(W) = -W u''(W)/u'(W)$ across wealth regimes (DARA, CARA, IARA).
 * Certainty Equivalents (R/03_certainty_equiv.R): Exact nonlinear inversion $CE = u^{-1}(\mathbb{E}[u(W)])$ and exact risk premium $\pi = \mathbb{E}[W] - CE$ benchmarked against the local Arrow–Pratt approximation $\pi_{\text{Pratt}} \approx \frac{1}{2} A(\mathbb{E}[W]) \operatorname{Var}(W)$.
 * Wealth Scaling & Crash Regimes (R/04_wealth_experiment.R): Quantifies how variance-based risk approximations break down under high volatility and negative jump skewness.
2. Robust Portfolios, Tail Risk & Jump Diffusion (06–11)
 * Ambiguity-Averse Allocation (R/06_robust_markowitz.R, vignettes/07_credal_sets.R): Robust Markowitz frontiers and credal-set breach diagnostics for CPPI strategies under parameter uncertainty.
 * Estimation Error & Dynamic Allocation (R/08_shrinkage_black_litterman.R, R/10_dynamic_cppi_vs_60_40.R): Covariance shrinkage, Black–Litterman posterior weights, and dynamic floor-protected CPPI vs. static 60/40 portfolios.
 * Higher Moments & Crash Pricing (R/09_cornish_fisher_var.R, R/11_bsm_pde_vs_merton_jumps.R): Cornish–Fisher VaR under skewness/kurtosis and Black–Scholes–Merton PDE vs. Merton jump-diffusion implied volatility skew.
3. Fixed Income — Rates & Yield Curves (12–15)
 * Term Structure & Duration (R/12_pca_duration_curve.R, R/13_duration_targeting_ytm.R, R/14_nelson_siegel_term_premium.R): PCA decomposition of yield-curve shifts, horizon-dependent total return vs. YTM illusions, and Nelson–Siegel regime modeling.
 * Inflation & Real-Rate Hedging (R/15_tips_dual_duration.R): Dual duration ($D_r$ vs. $D_i$) for nominal Treasuries vs. TIPS and 2D LDI surplus stress-testing under stagflation and liquidity shocks.
4. Fixed Income — Credit Risk & Market Frictions (16–19)
 * Incomplete Information (R/16_credit_spread_puzzle_i2.R): Credit-Spread Puzzle (BBB 170 bps vs. 20 bps realized default loss) and short-end spread comparison across Merton (1974), known-barrier First-Passage, and $I^2$ uncertain-barrier models.
 * Fallen Angels & Fire Sales (R/17_fallen_angels_fire_sales.R): 1,500 Monte Carlo event paths (Weeks $-20$ to $+35$) with AR(1) liquidity recovery and secondary-downgrade tail risk across entry timings.
 * High-Yield Skew & 60/40 Funding (R/18_high_yield_skew_crisis.R): Two-regime monthly simulation (Normal vs. Crisis) evaluating negative skewness, excess kurtosis, Cornish–Fisher 99% VaR / CVaR, and funding HY from bonds vs. equities.
 * Emerging Market Debt (R/19_em_bonds_fx_sovereign.R): Local-currency (unhedged vs. FX-hedged with CIP negative carry) vs. USD hard-currency sovereign bonds and asymmetric spread sensitivities to VIX, domestic inflation, and GDP slowdowns.

Diagnostic Gallery
Foundational Utility	Tail Risk & Robust Allocation
	
	
	
	
Rates & Yield Curves	Credit Risk & Market Frictions
	
	
	
	
Quick Start & Reproducibility

Requires R (≥ 4.1) with ggplot2, scales, and gridExtra:
```bash
git clone [https://github.com/raketic-ognjen/utility-lab-r.git](https://github.com/raketic-ognjen/utility-lab-r.git)
cd utility-lab-r
# 1. Verify analytical derivatives and certainty-equivalent identities
source("tests/test_derivations.R")
```
# 2. Run foundational utility & risk-aversion modules
```R
source("R/01_utility_functions.R")
source("R/02_arrow_pratt.R")
source("R/03_certainty_equiv.R")
source("R/04_wealth_experiment.R")
source("vignettes/05_visualizations.R")
```
# 3. Run robust allocation, tail-risk & jump-diffusion modules
```R
source("R/06_robust_markowitz.R")
source("vignettes/07_credal_sets.R")
source("R/08_shrinkage_black_litterman.R")
source("R/09_cornish_fisher_var.R")
source("R/10_dynamic_cppi_vs_60_40.R")
source("R/11_bsm_pde_vs_merton_jumps.R")
```
# 4. Run fixed-income rates & credit-risk modules (Season 2)
```R
source("R/12_pca_duration_curve.R")
source("R/13_duration_targeting_ytm.R")
source("R/14_nelson_siegel_term_premium.R")
source("R/15_tips_dual_duration.R")
source("R/16_credit_spread_puzzle_i2.R")
source("R/17_fallen_angels_fire_sales.R")
source("R/18_high_yield_skew_crisis.R")
source("R/19_em_bonds_fx_sovereign.R")
```
Ognjen Raketić

M.Sc. in Computational Finance | Quantitative Risk & Stochastic Control Researcher
