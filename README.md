# utility-lab-r

**Computational Laboratory for Expected Utility Theory, Arrow–Pratt Risk Aversion, and Tail-Risk Sensitivity in R**

`utility-lab-r` is a self-contained analytical and numerical R framework for studying von Neumann–Morgenstern (vNM) utility functions, local and global risk aversion measures, certainty equivalents, and the breakdown of mean-variance approximations under asymmetric crash risk.

The library is designed for quantitative finance, actuarial solvency modeling, and stochastic optimal control under non-Gaussian (jump/crash) return distributions.

---

## Repository Structure

```text
utility-lab-r/
├── R/
│   ├── 01_utility_functions.R      # Core vNM utility specifications (CRRA, CARA, HARA, quadratic) & derivatives
│   ├── 02_arrow_pratt.R            # Absolute (ARA) & Relative Risk Aversion (RRA) coefficients and curvature diagnostics
│   ├── 03_certainty_equiv.R        # Exact numerical certainty equivalents, Jensen risk premiums, and Pratt approximations
│   └── 04_wealth_experiment.R      # Wealth-scaling simulations under DARA/CRRA preferences and skewed/jump shocks
├── tests/
│   └── test_derivations.R          # Analytical vs. finite-difference verification of u'(W), u''(W), ARA, RRA, and CE identities
└── vignettes/
    ├── 05_visualizations.R         # Reproducible script generating all diagnostic figures
    ├── fig1_jensen_risk_premium.png
    ├── fig2_dara_wealth_scaling.png
    ├── fig3_pratt_volatility_breakdown.png
    └── fig4_crash_risk_vs_variance.png
```
## Methodological Scope

1. **Utility Specifications & Derivatives (`R/01_utility_functions.R`)**
   - Parameterized implementations of Constant Relative Risk Aversion (CRRA / power & logarithmic), Constant Absolute Risk Aversion (CARA / exponential), Hyperbolic Absolute Risk Aversion (HARA), and quadratic utility functions alongside exact first- and second-order marginal derivatives $u'(W)$ and $u''(W)$.

2. **Arrow–Pratt Risk Aversion Measures (`R/02_arrow_pratt.R`)**
   - Computation of Absolute Risk Aversion $A(W) = -u''(W)/u'(W)$ and Relative Risk Aversion $R(W) = -W u''(W)/u'(W)$ across wealth regimes, characterizing Decreasing, Constant, and Increasing Absolute Risk Aversion (DARA, CARA, IARA).

3. **Certainty Equivalents & Risk Premiums (`R/03_certainty_equiv.R`)**
   - Exact nonlinear inversion $CE = u^{-1}(\mathbb{E}[u(W)])$ and exact risk premium $\pi = \mathbb{E}[W] - CE$ compared against the local second-order Arrow–Pratt approximation $\pi_{\text{Pratt}} \approx \frac{1}{2} A(\mathbb{E}[W]) \mathrm{Var}(W)$.

4. **Wealth Scaling & Non-Gaussian Crash Regimes (`R/04_wealth_experiment.R`)**
   - Numerical experiments quantifying how local variance-based risk approximations break down under high volatility and negative jump/crash skewness—a critical failure mode in fixed-income credit contagion and actuarial ruin modeling.

---

## Key Diagnostic Results

Running `vignettes/05_visualizations.R` reproduces the four core empirical/numerical diagnostics:

| Jensen's Inequality & Risk Premium | DARA Wealth Scaling |
| :---: | :---: |
| ![Jensen Risk Premium](vignettes/fig1_jensen_risk_premium.png) | ![DARA Wealth Scaling](vignettes/fig2_dara_wealth_scaling.png) |

| Pratt Approximation Breakdown under Volatility | Crash Risk vs. Symmetric Variance |
| :---: | :---: |
| ![Pratt Volatility Breakdown](vignettes/fig3_pratt_volatility_breakdown.png) | ![Crash Risk vs Variance](vignettes/fig4_crash_risk_vs_variance.png) |

---

## Quick Start & Reproducibility

Clone the repository and run the analytical verification tests and figure generation pipeline in R ($\ge 4.1$):

```bash
git clone [https://github.com/raketic-ognjen/utility-lab-r.git](https://github.com/raketic-ognjen/utility-lab-r.git)
cd utility-lab-r
```

# 1. Verify analytical derivatives and certainty-equivalent identities
source("tests/test_derivations.R")

# 2. Run core modules and regenerate all figures in vignettes
* source("R/01_utility_functions.R")
* source("R/02_arrow_pratt.R")
* source("R/03_certainty_equiv.R")
* source("R/04_wealth_experiment.R")
* source("vignettes/05_visualizations.R")

Ognjen Raketić
- M.Sc. in Computational Finance | Quantitative Risk & Stochastic Control Researcher
