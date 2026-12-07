#'===============================================================================
#' File: 01_utility_functions.R
#' Descriptions: Exact CRRA & CARA utility functions,
#' analytical inverses, first/second derivatives,
# and numericaly stable Certainty Equivalents (CE)

#' References:
#'     - Huang, C.F., & Lintzenberger, R.H. (1988). Foundations for financial
#'    Economics. Chapter 1: Preferences Representation and Risk aversion
#'     - Pratt, J.W. (1964). Risk Aversion in Small and in the Large.
#'     Econometrica, 32(1/2), 122-136
#'     - Arrow, K.J. (1971). Essays in the Theory of Risk-Bearing.
#===============================================================================

#----
# 1. Constant Relative Risk Aversion (CRRA) Family
#----
#' Constant Relative Risk Aversion (CRRA) Utility Function

#' @description: Computes the von Neuman-Morgenstern utility for wealth levels
# under isoelastic (power / logarithimc) preferences:

#' Formally:

#'   u(w) = (w^(1- gamma)-1) / (1-gamma) if gamma != 1
#'   u(w) = log(w)                       if gamma == 1
# Note substracting 1 in numerator ensures lim_{gama -> 1} u(w) = log(w)

#' @params w Numeric Vector of strictly positive wealth levels (w>0).
#' @params gamma Relative risk aversion coefficient (gamma >= 0) Defaults to 2
#' @return Numerc vector of utility values.
#' @export

u_crra <- function(w,gamma= 2.0) {
  if (any(w<= 0, na.rm = TRUE)) {
    stop("CRRA utility requires strictly positve wealth (w > 0.")
  }
  if (gamma < 0) {
    stop("Risk aversion coefficient gamma must be non-negative (gamma >= 0")
  }
  if (abs(gamma - 1.0) < .Machine$double.eps^0.5) {
    return(log(w))
  } else {
    return((w^(1.0 - gamma)- 1.0) /(1.0 - gamma))
  }
}

#' First and Second Derivatives of CRRA Utility
#' u'(w) = w^(-gamma)
#' u''(w) = -gamma * w^(-gamma -1)
#' @param w Numeric vector of strictly positive wealth levels.
#' @param gamma Relative risk aversion coefficient.
#' return A list containing elements `u_prime` and `u_prime2`.
#' @export
u_crra_derivs <- function(w, gamma = 2.0) {
  if (any(w <= 0, na.rm = T)) {
    stop("Wealth must be strictly positive (w > 0")
  }
  u_prime <- w^(-gamma)
  u_prime2 <- - gamma * w^(-gamma - 1.0)
  return(list(u_prime = u_prime, u_prime2 = u_prime2))
}

#----
# 2. Constant Absolute Risk Aversion (CARA) Family
#----

#' Constant Absolute Risk Aversion (CARA) Utility Function

#' @description Computes negative exponential utility.

#' Formally:

#'   u(w) = -exp(-alpha*w)/alpha, if alpha > 0
#'   u(w) = w,                     if alpha == 0 (risk neutrality)

#' @param w Numeric vector of wealth levels (can be positive, zero, or negative).
#' @param alpha Absolute risk aversion parameter (alpha &gt;= 0). Defaults to 0.001.
#' @return Numeric vector of utility values.
#' @export
u_cara <- function(w, alpha = 1e-3) {
  if (alpha < 0) {
    stop("Risk aversion parameter alpha must be non negative (alpha>=0).")
  }
  if (abs(alpha) < .Machine$double.eps^0.5) {
    return(w)
  }
  return(-exp(-alpha * w) / alpha)
}

#Inverse of CARA Utility Function
#' @description Maps utility values back to wealth space for CARA preferences. 
#' @param u Numeric vector of utility values (must be strictly negative if alpha < 0). 
#' @param alpha Absolute risk aversion parameter (alpha > 0). 
#' @return Numeric vector of wealth levels. 
#' @export
u_cara_inv <- function(u, alpha = 1e-3) {
  if (abs(alpha) < .Machine$double.eps^0.5) {
    return(u)
  }
  if (any(u>=0, na.rm = T)) {
    stop("CARA utility values must be strictly negative for alpha > 0.")
  }
  return(-log(-alpha * u) / alpha)
}

#' First and Second Derivatives of CARA Utility
#' @description Analytical derivatives:
#' u'(w) = exp(-alpha * w)
# u''(w) = - alpha * exp(- alpha * w)
#' @param w Numeric vector of wealth levels.
#' @param alpha Absolute risk aversion parameter.
#' @return A list containing elements \`u_prime` and \`u_prime2`.
#' @export
u_cara_derivs <- function(w, alpha = 1e-3) {
  u_prime <- exp(-alpha *w)
  u_prime2 <- - alpha * u_prime
  return(list(u_prime = u_prime, u_prime2 = u_prime2))
}

# ----
# 3. Numerically Stable Certainty Equivalents (CE)
# ----

#' Numerically Stable Certainty Equivalent for CARA Utility
#' 
#' @description Computes CE = -1/alpha \* log( E[exp(-alpha \* W)] ) using the
#' Log-Sum-Exp (LSE) shift trick to prevent numerical underflow/overflow.
#' 
#' Mathematical Trick
#'    log( sum(p_i * exp(-alpha * w_i)) )
#'    = -alpha * w_min + log( sum(p_i * exp(-alpha * (w_i - w_min))) )
#'
#' @param w Vector of simulated terminal wealth outcomes.
#' @param probs Probability weights (optional; defaults to equal weights 1/N).
#' @param alpha Absolute risk aversion parameter.
#' @return Scalar Certainty Equivalent (CE).
#' @export
ce_cara_stable <- function(w, probs = NULL, alpha = 1e-3) {
  if (is.null(probs)) {
    probs <-rep(1.0 / length(w), length(w))
  } else {
    probs <- probs / sum(probs)
  }
  if (abs(alpha) < .Machine$double.eps^0.5) {
    return(sum(probs * w)) #Risk-neural: CE == E[W]
  }
  # Shift by minimum wealth to stabilize Exponent argumets
  w_min <- min(w)
  shifted_expoonents <- -alpha * (w - w_min)
  
  #Log-Sum-Exp evaluation
  log_expectation <- log(sum(probs * exp(shifted_expoonents))) - alpha * w_min
  ce <-  -log_expectation / alpha
  
  return(ce)
}

#' Numerically Stable Certainty Equivalent for CRRA Utility
#' @description Computes CE = u^(-1)( E[u(W)] ) with shift normalization
#' to avoid loss of precision in power calculations when gamma is large.
#' 
#' @param w Vector of strictly positive wealth outcomes (w &gt; 0).
#' @param probs Probability weights (optional; defaults to equal weights 1/N).
#' @param gamma Relative risk aversion coefficient.
#' @return Scalar Certainty Equivalent (CE).
#' @export
ce_crra_stable <- function(w, probs = NULL, gamma = 2.0) {
  if (any(w <= 0)) {
    stop("CRRA requires strictly positive wealth states.")
  }
  if (is.null(probs)) {
    probs <- rep(1.0/length(w), length(w))
  } else {
    probs <- probs / sum(probs)
  }
  if (abs(gamma - 1.0) < .Machine$double.eps^0.5) {
    #Geometric mean: exp( e[log(W)] )
    return(exp(sum(probs * log(w))))
  }
  
  #Scale-invariant normalization: Factor out median wealth w_0
  w_scale <- stats::median(w)
  w_norm <- w / w_scale
  
  #Expectation of normalized power: E[(W / w_scale)^(1-gamma) ]
  scaled_power_mean <- sum(probs * (w_norm^(1.0 - gamma)))
  
  #Invert and rescale back to wealth units:
  ce <- w_scale * (scaled_power_mean^(1.0/(1.0-gamma)))
  return(ce)
}