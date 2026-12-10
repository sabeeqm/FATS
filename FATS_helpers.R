###############################################################################
# FATS Group Project - Topic 10: helper functions
# Loaded by FATS_Topic10_Macro_Nifty.R with source("FATS_helpers.R").
#
# Why these helpers exist: our Python notebook and this R script must give the
# same numbers. Three steps need a small function for that:
#   1. stl_corrected() - robust STL seasonal adjustment. R's built-in stl() uses the
#      original 1990 Fortran code, which has a known bug in the median used for the
#      robustness weights (fixed in Python's statsmodels). This is a line-by-line R
#      translation of the corrected algorithm (Cleveland et al., 1990).
#   2. adf_aic()  - ADF test with the lag length chosen by AIC (0 to 12 lags),
#      p-value from MacKinnon (1994), as in Python's adfuller(autolag = "AIC").
#   3. kpss_auto() - KPSS test with the automatic lag of Hobijn et al. (1998),
#      statistic from urca::ur.kpss, as in Python's kpss(nlags = "auto").
###############################################################################


# ---- 1. Robust STL (seasonal-trend decomposition by loess) --------------------
# Degree-1 smoothers and jumps of 1, the statsmodels defaults.
stl_corrected <- function(y, period = 12, seasonal = 35, trend = 19, low_pass = 13,
                          inner = 2, outer = 15) {
  n <- length(y)

  # local linear regression (tricube weights) at position xs, using points nleft..nright
  est <- function(v, len, xs, nleft, nright, userw, rw) {
    m <- length(v)
    h <- max(xs - nleft, nright - xs)
    if (len > m) h <- h + (len - m) %/% 2
    j <- nleft:nright
    r <- abs(j - xs)
    w <- ifelse(r <= 0.999 * h, ifelse(r <= 0.001 * h, 1, (1 - (r / h)^3)^3), 0)
    if (userw) w <- w * rw[j]
    if (sum(w) <= 0) return(NA)
    w <- w / sum(w)
    if (h > 0) {
      a <- sum(w * j)
      cc <- sum(w * (j - a)^2)
      if (sqrt(cc) > 0.001 * (m - 1)) w <- w * ((xs - a) / cc * (j - a) + 1)
    }
    sum(w * v[j])
  }

  # loess smoothing of a whole series with window len
  ess <- function(v, len, userw, rw) {
    m <- length(v)
    if (m < 2) return(v)
    out <- numeric(m)
    if (len >= m) {
      for (i in 1:m) out[i] <- est(v, len, i, 1, m, userw, rw)
    } else {
      nsh <- (len + 2) %/% 2; nleft <- 1; nright <- len
      for (i in 1:m) {
        if (i > nsh && nright != m) { nleft <- nleft + 1; nright <- nright + 1 }
        out[i] <- est(v, len, i, nleft, nright, userw, rw)
      }
    }
    ifelse(is.na(out), v, out)
  }

  # moving average of length len
  ma <- function(v, len) {
    cs <- cumsum(v)
    c(cs[len], cs[(len + 1):length(v)] - cs[1:(length(v) - len)]) / len
  }

  # smooth each cycle-subseries (all Januaries, all Februaries, ...) and extend one cycle each side
  ss <- function(v, userw, rw) {
    out <- numeric(n + 2 * period)
    for (j in 1:period) {
      idx <- seq(j, n, by = period)
      k <- length(idx)
      w1 <- v[idx]
      w3 <- if (userw) rw[idx] else NULL
      w2 <- numeric(k + 2)
      w2[2:(k + 1)] <- ess(w1, seasonal, userw, w3)
      first <- est(w1, seasonal, 0, 1, min(seasonal, k), userw, w3)
      last  <- est(w1, seasonal, k + 1, max(1, k - seasonal + 1), k, userw, w3)
      w2[1] <- ifelse(is.na(first), w2[2], first)
      w2[k + 2] <- ifelse(is.na(last), w2[k + 1], last)
      out[j + period * (0:(k + 1))] <- w2
    }
    out
  }

  season <- trnd <- numeric(n)
  rw <- rep(1, n)
  userw <- FALSE
  iter <- 0
  repeat {
    for (it in 1:inner) {                                   # inner loop
      s_ext <- ss(y - trnd, userw, rw)
      lowp  <- ess(ma(ma(ma(s_ext, period), period), 3), low_pass, FALSE, NULL)
      season <- s_ext[(period + 1):(period + n)] - lowp
      trnd   <- ess(y - season, trend, userw, rw)
    }
    iter <- iter + 1
    if (iter > outer) break
    r <- abs(y - trnd - season)                             # robustness weights (bisquare)
    cmad <- 6 * median(r)
    rw <- if (cmad == 0) rep(1, n) else ifelse(r <= 0.001 * cmad, 1, ifelse(r <= 0.999 * cmad, (1 - (r / cmad)^2)^2, 0))
    userw <- TRUE
  }
  list(seasonal = season, trend = trnd, remainder = y - season - trnd, weights = rw)
}


# ---- 2. ADF test, lag length by AIC --------------------------------------------
mackinnon_p <- function(stat, trend) {
  # MacKinnon (1994) approximate p-value for the ADF t-statistic (one series)
  k <- if (trend == "c") list(max = 2.74, min = -18.83, star = -1.61,
                              small = c(2.1659, 1.4412, 0.038269), large = c(1.7339, 0.93202, -0.12745, -0.010368))
       else list(max = 0.7, min = -16.18, star = -2.89,
                 small = c(3.2512, 1.6047, 0.049588), large = c(2.5261, 0.61654, -0.37956, -0.060285))
  if (stat > k$max) return(1)
  if (stat < k$min) return(0)
  b <- if (stat <= k$star) k$small else k$large
  pnorm(sum(b * stat^(seq_along(b) - 1)))
}

adf_aic <- function(x, trend = "c", maxlag = 12) {
  dx <- diff(x)
  build <- function(L, start) {                  # regression of dx_t on y_(t-1), L lagged dx, constant (+ trend)
    rows <- start:length(dx)
    Z <- data.frame(dy = dx[rows], ylag = x[rows])
    if (L > 0) for (i in 1:L) Z[[paste0("dlag", i)]] <- dx[rows - i]
    if (trend == "ct") Z$tt <- seq_along(rows)
    Z
  }
  aic <- sapply(0:maxlag, function(L) AIC(lm(dy ~ ., data = build(L, maxlag + 1))))   # same sample for all lags
  L <- which.min(aic) - 1
  fit <- lm(dy ~ ., data = build(L, L + 1))                                           # re-estimate on all data
  stat <- coef(summary(fit))["ylag", "t value"]
  list(stat = stat, lag = L, p = mackinnon_p(stat, trend))
}


# ---- 3. KPSS test, automatic lag (Hobijn et al., 1998) ---------------------------
kpss_auto <- function(x, trend = "c") {
  n <- length(x)
  e <- if (trend == "ct") residuals(lm(x ~ seq_len(n))) else x - mean(x)
  covlags <- floor(n^(2 / 9))
  s0 <- sum(e^2) / n; s1 <- 0
  for (i in 1:covlags) {
    pr <- sum(e[(i + 1):n] * e[1:(n - i)]) / (n / 2)
    s0 <- s0 + pr; s1 <- s1 + i * pr
  }
  lags <- min(floor(1.1447 * ((s1 / s0)^2)^(1 / 3) * n^(1 / 3)), n - 1)
  stat <- ur.kpss(x, type = ifelse(trend == "ct", "tau", "mu"), use.lag = lags)@teststat
  cv <- if (trend == "ct") c(0.119, 0.146, 0.176, 0.216) else c(0.347, 0.463, 0.574, 0.739)
  list(stat = stat, lag = lags, p = approx(cv, c(0.10, 0.05, 0.025, 0.01), xout = stat, rule = 2)$y)
}
