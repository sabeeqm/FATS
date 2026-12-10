###############################################################################
# FATS Group Project - Topic 10
# Impact of macroeconomic variables on the Indian stock market (Nifty 50)
# Course : Financial Analytics & Trading Strategies (FATS), IIM Visakhapatnam
# Faculty: Prof. M Shameem Jawed
# Group  : __   (add names and roll numbers)
#
# Question: Do interest rates (RBI repo rate, 10-year G-Sec yield), inflation
# (CPI) and the exchange rate (USD/INR) move the Nifty 50? Does the Nifty move
# before them?
#
# Data (monthly, Apr 2013 - Oct 2026), downloaded by us from the official
# portals and kept exactly as downloaded in the folder input/ :
#   input/nifty/    NSE Indices (niftyindices.com) - 2 CSV files, daily close
#   input/cpi/      MoSPI eSankhyiki - CPI Combined (General), 3 Excel files
#   input/usdinr/   RBI reference-rate archive (BankWise.xls) + FBIL (CSV)
#   input/gsec10y/  10-year G-Sec yield, OECD series via FRED (source: RBI)
#   input/repo/     RBI policy repo rate, BIS policy-rate database (daily)
#
# How to run: open FATS_Topic10.Rproj in RStudio (this sets the working
# directory), then run this script line by line with Ctrl + Enter
# (Cmd + Enter on Mac), one Step at a time. Tables print in the Console,
# charts appear in the Plots pane and are also saved in the folder output/.
# Tip: make the Plots pane large (or use Zoom) before the chart lines. If R says
# "figure margins too large", enlarge the pane and run the chart line again.
###############################################################################


# ---- Step 0: Packages and working directory ----------------------------------

rm(list = ls())     # start with a clean workspace

# install.packages(c("tseries", "urca", "vars", "lmtest", "sandwich", "car",
#                    "MASS", "stargazer", "readxl", "rvest"))   # run only once

library(tseries)     # adf.test, kpss.test, jarque.bera.test
library(urca)        # ur.df, punitroot, ca.jo (Johansen test)
library(vars)        # VARselect, VAR, causality, irf, fevd, serial.test, arch.test
library(lmtest)      # bptest, dwtest, bgtest, coeftest, coefci
library(sandwich)    # vcovHC (HC3) and NeweyWest standard errors
library(car)         # vif, linearHypothesis (Wald tests)
library(MASS)        # rlm (robust regression)
library(stargazer)   # regression table
library(readxl)      # read the MoSPI CPI Excel files
library(rvest)       # read the RBI file (an HTML table saved with .xls extension)
source("FATS_helpers.R")   # stl_corrected(), adf_aic(), kpss_auto(): see the notes in that file

# setwd("E:/FATS/FATS_Topic10_R")   # use this only if you did not open the .Rproj file
if (!dir.exists("input")) stop("Set the working directory to the folder that contains input/")

Sys.setlocale("LC_TIME", "C")       # read month names such as "09 Dec 2026" in English
dir.create("output", showWarnings = FALSE)
SAMPLE_START <- as.Date("2013-04-01")   # first month of our study

save_plot <- function(name, width = 1500, height = 850) {
  # keep a copy of the chart that is on screen, for the slides and the report
  dev.copy(png, file.path("output", paste0(name, ".png")), width = width, height = height, res = 130)
  dev.off()
}
month_of <- function(d) as.Date(format(d, "%Y-%m-01"))   # first day of the month


# ---- Step 1a: Nifty 50 - niftyindices.com --------------------------------------
# Columns: Index Name, Date, Open, High, Low, Close | dates look like "09 Dec 2026"

nifty_files <- list.files("input/nifty", pattern = "\\.csv$", full.names = TRUE)
nifty_raw <- do.call(rbind, lapply(nifty_files, read.csv))
head(nifty_raw)

nifty_d <- data.frame(date  = as.Date(nifty_raw$Date, format = "%d %b %Y"),
                      close = as.numeric(nifty_raw$Close))
nifty_d <- nifty_d[!duplicated(nifty_d$date), ]       # the two files overlap
nifty_d <- nifty_d[order(nifty_d$date), ]             # files are newest-first
cat("Nifty 50:", nrow(nifty_d), "trading days,", format(min(nifty_d$date), "%d %b %Y"), "to",
    format(max(nifty_d$date), "%d %b %Y"), "\n")

# Largest one-day falls (check they are real events)
nifty_d$ret <- c(NA, 100 * diff(nifty_d$close) / head(nifty_d$close, -1))
head(nifty_d[order(nifty_d$ret), c("date", "ret")], 3)

plot(nifty_d$date, nifty_d$close, type = "l", col = "navy", xlab = "", ylab = "Index",
     main = "Nifty 50 - daily close (source: NSE Indices)")
save_plot("1a_nifty_daily")


# ---- Step 1b: USD/INR - RBI reference-rate archive and FBIL --------------------
# RBI archive: an .xls file that is really an HTML table; columns Date (dd/mm/yyyy)
# and "USD (INR / 1 USD)"

rbi_raw <- html_table(read_html("input/usdinr/BankWise.xls"), header = TRUE)[[1]]
rbi <- data.frame(date   = as.Date(rbi_raw$Date, format = "%d/%m/%Y"),
                  usdinr = suppressWarnings(as.numeric(rbi_raw[["USD (INR / 1 USD)"]])))
rbi <- na.omit(rbi)

# FBIL: two title rows, then one row per currency pair -> keep the dollar rate
# (FBIL writes the label both as "INR / 1 USD" and "INR/1 USD", so remove the spaces first)
fbil_raw <- read.csv("input/usdinr/Reference Rates.csv", skip = 2)
fbil_raw <- fbil_raw[gsub(" ", "", fbil_raw$Currency.Pairs) == "INR/1USD", ]
fbil <- data.frame(date   = as.Date(fbil_raw$Date, format = "%d %b %Y"),
                   usdinr = suppressWarnings(as.numeric(fbil_raw$Rate)))
fbil <- na.omit(fbil)

# FBIL publishes from July 2018; the RBI archive has a gap from 2018 to 2022
both <- merge(rbi, fbil, by = "date", suffixes = c("_rbi", "_fbil"))
cat("RBI file:", nrow(rbi), "days | FBIL file:", nrow(fbil), "days | dates in both files:", nrow(both),
    "| largest difference:", max(abs(both$usdinr_rbi - both$usdinr_fbil)), "\n")

usdinr_d <- rbind(rbi, fbil)                              # RBI value kept where both exist
usdinr_d <- usdinr_d[!duplicated(usdinr_d$date), ]
usdinr_d <- usdinr_d[order(usdinr_d$date), ]
cat("USD/INR combined:", nrow(usdinr_d), "days | longest gap:", max(diff(usdinr_d$date)), "days\n")

rbi <- rbi[order(rbi$date), ]; fbil <- fbil[order(fbil$date), ]
plot(rbi$date, rbi$usdinr, type = "l", col = "steelblue", xlab = "", ylab = "Rupees per dollar",
     ylim = range(usdinr_d$usdinr), main = "USD/INR reference rate")
lines(fbil$date, fbil$usdinr, col = "darkorange")
legend("topleft", c("RBI archive", "FBIL"), col = c("steelblue", "darkorange"), lty = 1, bty = "n")
save_plot("1b_usdinr_daily")


# ---- Step 1c: CPI - MoSPI eSankhyiki --------------------------------------------
# MoSPI moved the CPI to base 2024 = 100 in Feb 2026 and published an official back
# series for 2013-2024. We use back series + current series. The old base-2012 file
# is used only to check MoSPI's linking factor (0.5267).

read_cpi <- function(path) {
  d <- as.data.frame(read_excel(path))
  names(d) <- tolower(trimws(names(d)))
  d <- d[which(d$state == "All India" & d$sector == "Combined"), ]
  if ("division" %in% names(d)) d <- d[which(d$division == "CPI (General)"), ] else d <- d[which(d$group == "General"), ]
  base   <- as.character(d[[grep("base", names(d))[1]]][1])        # 'base_year' or 'baseyear'
  series <- if ("series" %in% names(d)) as.character(d$series[1]) else "Current"
  month  <- as.Date(paste("01", substr(d$month, 1, 3), d$year), format = "%d %b %Y")
  s <- data.frame(month = month, index = as.numeric(d$index))
  list(name = paste(base, series), data = s[order(s$month), ])
}

cpi_files <- lapply(list.files("input/cpi", pattern = "\\.xls", full.names = TRUE), read_cpi)
names(cpi_files) <- sapply(cpi_files, function(x) x$name)
sapply(cpi_files, function(x) paste(format(range(x$data$month), "%b %Y"), collapse = " to "))

back    <- cpi_files[["2024 Back"]]$data
current <- cpi_files[["2024 Current"]]$data
old     <- cpi_files[["2012 Current"]]$data
cpi <- rbind(back[back$month < as.Date("2025-01-01"), ], current[current$month >= as.Date("2025-01-01"), ])

# Checks on MoSPI's linking factor
LF <- 0.5267
cur25 <- current[format(current$month, "%Y") == "2025", ]
old25 <- old[format(old$month, "%Y") == "2025", ]
lf_ours <- exp(mean(log(cur25$index)) - mean(log(old25$index)))
chk <- merge(back, old, by = "month")
cat("Linking factor from the 2025 overlap:", round(lf_ours, 4), "(MoSPI official:", LF, ")\n")
cat("Back series vs base-2012 x", LF, ": mean absolute difference",
    round(mean(abs(chk$index.x - chk$index.y * LF)), 3), "index points\n")

plot(cpi$month, cpi$index, type = "l", lwd = 2, col = "navy", xlab = "", ylab = "Index",
     main = "CPI Combined (General), All India")
lines(old$month, old$index * LF, lty = 2, col = "darkorange")
abline(v = as.Date("2025-01-01"), lty = 3, col = "grey")
legend("topleft", c("CPI used (base 2024 = 100)", "Old base-2012 series x 0.5267"),
       col = c("navy", "darkorange"), lty = c(1, 2), bty = "n")
save_plot("1c_cpi")


# ---- Step 1d: 10-year G-Sec yield - FRED (OECD series, source RBI) --------------

g <- read.csv("input/gsec10y/INDIRLTLT01STM.csv")
gsec10 <- data.frame(month = as.Date(g$observation_date), GSEC10 = as.numeric(g[, 2]))
cat("10Y yield:", nrow(gsec10), "months,", format(min(gsec10$month), "%b %Y"), "to", format(max(gsec10$month), "%b %Y"), "\n")


# ---- Step 1e: RBI policy repo rate - BIS (source RBI) ---------------------------

b <- read.csv(list.files("input/repo", pattern = "\\.csv$", full.names = TRUE)[1])
b <- b[b$REF_AREA == "IN" & !is.na(b$OBS_VALUE), ]                # weekend / holiday rows are blank
repo_d <- data.frame(date = as.Date(b$TIME_PERIOD), repo = as.numeric(b$OBS_VALUE))
repo_d <- repo_d[order(repo_d$date), ]

changes <- repo_d[c(TRUE, diff(repo_d$repo) != 0), ]
changes$change_bp <- round(100 * c(NA, diff(changes$repo)))
changes <- changes[changes$date >= SAMPLE_START, ]
cat("Repo rate in force in Apr 2013:", tail(repo_d$repo[repo_d$date <= SAMPLE_START], 1), "% |",
    nrow(changes), "changes since then\n")
tail(changes, 8)

par(mfrow = c(2, 1), mar = c(3, 4, 2.5, 1))
plot(repo_d$date[repo_d$date >= as.Date("2013-01-01")], repo_d$repo[repo_d$date >= as.Date("2013-01-01")],
     type = "s", col = "navy", lwd = 2, xlab = "", ylab = "%", ylim = c(3.5, 9.5), main = "Interest rates (%)")
lines(gsec10$month, gsec10$GSEC10, col = "darkorange", lwd = 2)
legend("topright", c("RBI repo rate", "10-year G-Sec yield"), col = c("navy", "darkorange"), lwd = 2, bty = "n")
plot(changes$date, changes$change_bp, type = "h", lwd = 6, xlab = "", ylab = "basis points",
     col = ifelse(changes$change_bp > 0, "firebrick", "forestgreen"),
     main = "RBI repo rate decisions (red = hike, green = cut)")
abline(h = 0)
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
save_plot("1e_interest_rates", height = 1000)


# ---- Step 2: Build the monthly dataset ------------------------------------------
# * Daily -> monthly averages for the Nifty and USD/INR (the CPI is itself a monthly
#   average of prices). Month-end values are kept for a robustness check in Step 7.
# * Repo rate: hold each rate until the next decision and average over the days of
#   the month (a cut on the 20th counts for a third of that month).
# * CPI seasonal adjustment: food prices give the CPI a seasonal pattern -> STL.
# * Logs of the Nifty, CPI and USD/INR, so that monthly changes are % changes.

nifty_d$month  <- month_of(nifty_d$date)
usdinr_d$month <- month_of(usdinr_d$date)
nifty_m   <- aggregate(close ~ month, data = nifty_d, FUN = mean)
nifty_me  <- aggregate(close ~ month, data = nifty_d, FUN = function(x) tail(x, 1))
usdinr_m  <- aggregate(usdinr ~ month, data = usdinr_d, FUN = mean)
usdinr_me <- aggregate(usdinr ~ month, data = usdinr_d, FUN = function(x) tail(x, 1))

days <- seq(min(repo_d$date), max(max(repo_d$date), max(nifty_d$date)), by = "day")
repo_daily <- data.frame(date = days, repo = repo_d$repo[findInterval(days, repo_d$date)])  # carry forward
repo_daily$month <- month_of(repo_daily$date)
repo_m  <- aggregate(repo ~ month, data = repo_daily, FUN = mean)
repo_me <- aggregate(repo ~ month, data = repo_daily, FUN = function(x) tail(x, 1))

# STL seasonal adjustment of log CPI (12-month seasonality, robust to outliers)
lcpi_nsa <- log(cpi$index)
cpi_stl <- stl_corrected(lcpi_nsa, period = 12, seasonal = 35)
# Built-in alternative (gives slightly different numbers, see FATS_helpers.R):
# cpi_stl <- stl(ts(lcpi_nsa, start = c(2013, 1), frequency = 12), s.window = 35, robust = TRUE)
cpi$LCPI_NSA <- lcpi_nsa
cpi$LCPI     <- lcpi_nsa - cpi_stl$seasonal

df <- merge(setNames(nifty_m, c("month", "NIFTY")), setNames(usdinr_m, c("month", "USDINR")), by = "month")
df <- merge(df, setNames(cpi, c("month", "CPI", "LCPI_NSA", "LCPI")), by = "month")
df <- merge(df, gsec10, by = "month")
df <- merge(df, setNames(repo_m, c("month", "REPO")), by = "month")
df <- merge(df, setNames(nifty_me, c("month", "NIFTY_END")), by = "month")
df <- merge(df, setNames(usdinr_me, c("month", "USDINR_END")), by = "month")
df <- merge(df, setNames(repo_me, c("month", "REPO_END")), by = "month")
df <- df[df$month >= SAMPLE_START, ]
df$LNIFTY  <- log(df$NIFTY)
df$LUSDINR <- log(df$USDINR)
write.csv(df, "output/nifty_macro_monthly.csv", row.names = FALSE)

cat("Sample:", format(min(df$month), "%b %Y"), "to", format(max(df$month), "%b %Y"), "| N =", nrow(df), "months\n")
str(df)
tail(df[, c("month", "NIFTY", "CPI", "REPO", "GSEC10", "USDINR")])

par(mfrow = c(2, 3), mar = c(3, 3, 2.5, 1))
plot(df$month, df$NIFTY, type = "l", col = "navy", xlab = "", ylab = "", main = "Nifty 50 (monthly average)")
plot(df$month, df$CPI, type = "l", col = "navy", xlab = "", ylab = "", main = "CPI (2024 = 100)")
lines(df$month, exp(df$LCPI), col = "darkorange")
plot(df$month, df$USDINR, type = "l", col = "navy", xlab = "", ylab = "", main = "USD/INR")
plot(df$month, df$REPO, type = "s", col = "navy", xlab = "", ylab = "", main = "RBI repo rate (%)")
plot(df$month, df$GSEC10, type = "l", col = "navy", xlab = "", ylab = "", main = "10Y G-Sec yield (%)")
cpi_yoy <- 100 * (cpi$index / c(rep(NA, 12), head(cpi$index, -12)) - 1)
plot(cpi$month, cpi_yoy, type = "l", col = "navy", xlab = "", ylab = "", main = "CPI inflation, % year-on-year")
abline(h = c(2, 6), lty = 2, col = "forestgreen")                  # RBI band 2-6%
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
save_plot("2a_levels", width = 1800, height = 950)

# Variables used in the models. Logs are multiplied by 100, so monthly changes are
# % changes; the two interest rates stay in % points, so their changes are pp changes.
# The column order is also the ordering used later for impulse responses:
# slow-moving variables first, the Nifty last.
Y <- data.frame(CPI = 100 * df$LCPI, REPO = df$REPO, YIELD10 = df$GSEC10,
                INR = 100 * df$LUSDINR, NIFTY = 100 * df$LNIFTY)
dY <- as.data.frame(apply(Y, 2, diff))
months_d <- df$month[-1]
MACRO <- c("CPI", "REPO", "YIELD10", "INR")
LABEL <- c(CPI = "CPI inflation (%)", REPO = "Change in repo rate (pp)", YIELD10 = "Change in 10Y yield (pp)",
           INR = "INR depreciation (%)", NIFTY = "Nifty return (%)")

skew <- function(x) { n <- length(x); z <- (x - mean(x)) / sd(x); n / ((n - 1) * (n - 2)) * sum(z^3) }
exkurt <- function(x) { n <- length(x); z <- (x - mean(x)) / sd(x)
  n * (n + 1) / ((n - 1) * (n - 2) * (n - 3)) * sum(z^4) - 3 * (n - 1)^2 / ((n - 2) * (n - 3)) }
desc <- t(sapply(dY, function(x) c(count = length(x), mean = mean(x), sd = sd(x), min = min(x), max = max(x),
                                   skewness = skew(x), excess_kurtosis = exkurt(x),
                                   JB_p = jarque.bera.test(x)$p.value)))
rownames(desc) <- LABEL[rownames(desc)]
round(desc, 3)

par(mfrow = c(2, 3), mar = c(3, 3, 2.5, 1))
for (v in names(dY)) {
  plot(months_d, dY[[v]], type = "h", col = "steelblue", xlab = "", ylab = "", main = LABEL[v]); abline(h = 0)
}
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
save_plot("2b_monthly_changes", width = 1800, height = 950)

round(cor(dY), 2)                                  # correlation of monthly changes

par(mfrow = c(1, 4), mar = c(4, 4, 2.5, 1))
for (v in MACRO) {
  plot(dY[[v]], dY$NIFTY, pch = 19, cex = 0.6, col = "steelblue", xlab = LABEL[v], ylab = "Nifty return (%)",
       main = paste("corr =", round(cor(dY[[v]], dY$NIFTY), 2)))
  abline(lm(dY$NIFTY ~ dY[[v]]), col = "firebrick", lwd = 2)
}
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
save_plot("2d_scatter", width = 1900, height = 600)


# ---- Step 3: Hypotheses ----------------------------------------------------------

hypotheses <- data.frame(
  H  = paste0("H", 1:7),
  Ha = c("Higher CPI inflation lowers Nifty returns (Fama's proxy hypothesis)",
         "A higher repo rate lowers Nifty returns (monetary policy channel)",
         "A higher 10Y yield lowers Nifty returns (discount-rate channel)",
         "A weaker rupee lowers Nifty returns (foreign investor outflows)",
         "Macro changes help predict next month's Nifty (market inefficiency)",
         "The Nifty moves before the macro variables",
         "The Nifty and the macro variables share a long-run relationship"),
  H0 = c("beta_CPI = 0", "beta_REPO = 0", "beta_10Y = 0", "beta_INR = 0", "their lags = 0", "Nifty lags = 0", "rank = 0"),
  Test = c("one-sided t-test", "t-test; VAR impulse response", "t-test; VAR impulse response",
           "t-test; VAR impulse response", "Granger causality, predictive regression", "Granger causality", "Johansen test"))
print(hypotheses, right = FALSE)
# We reject H0 when p < 0.05 (|t| > about 2).


# ---- Step 4: Stationarity (ADF and KPSS) ----------------------------------------
# Regressing one trending series on another gives a spurious regression (high R2,
# meaningless t-values). So we first test each series:
#   ADF  - H0: unit root (non-stationary); lag length chosen by AIC (0 to 12 lags)
#   KPSS - H0: stationary; automatic lag length
# Logs of the Nifty, CPI and USD/INR are tested with a constant and trend ("ct"); the
# interest rates with a constant only ("c"). Changes are tested with a constant.
# Class one-liners for any single series give the same verdicts, e.g.:
#   adf.test(Y$NIFTY); kpss.test(Y$NIFTY, null = "Trend"); summary(ur.df(Y$NIFTY, type = "trend", selectlags = "AIC"))

TREND <- c(CPI = "ct", REPO = "c", YIELD10 = "c", INR = "ct", NIFTY = "ct")
verdict <- function(a, k) ifelse(a < 0.05 & k >= 0.05, "stationary", ifelse(a >= 0.05, "unit root", "tests disagree"))

ur <- data.frame()
for (v in names(Y)) {
  for (form in c("level", "1st difference")) {
    x    <- if (form == "level") Y[[v]] else dY[[v]]
    spec <- if (form == "level") TREND[[v]] else "c"
    a <- adf_aic(x, trend = spec, maxlag = 12)
    k <- kpss_auto(x, trend = spec)
    ur <- rbind(ur, data.frame(variable = v, form = form, ADF_lags = a$lag, ADF_p = a$p, KPSS_p = k$p,
                               verdict = verdict(a$p, k$p)))
  }
}
ur$ADF_p <- round(ur$ADF_p, 3); ur$KPSS_p <- round(ur$KPSS_p, 3)
ur
cat("All five series are non-stationary in levels (or the tests disagree) and stationary in first\n",
    "differences: they are I(1). So we work with monthly changes and use Johansen's test for a\n",
    "long-run relationship.\n")

par(mfrow = c(1, 2), mar = c(3, 3, 2.5, 1))
plot(df$month, df$LNIFTY, type = "l", col = "navy", xlab = "", ylab = "", main = "ln Nifty: level (trending, non-stationary)")
plot(months_d, dY$NIFTY, type = "l", col = "steelblue", xlab = "", ylab = "", main = "Nifty monthly return (stationary)")
abline(h = 0)
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
save_plot("4a_level_vs_return", width = 1700, height = 600)


# ---- Step 5: Baseline regression (OLS) ------------------------------------------
# Nifty return_t = a + b1 CPI inflation_t + b2 d(repo)_t + b3 d(10Y)_t + b4 INR depreciation_t + u_t
# All variables are monthly changes (stationary), so the regression is not spurious.

reg <- lm(NIFTY ~ CPI + REPO + YIELD10 + INR, data = dY)
summary(reg)
stargazer(reg, type = "text", title = "Baseline regression: Nifty return on macro changes", digits = 3)
invisible(capture.output(stargazer(reg, type = "html", out = "output/regression_table.html", digits = 3)))  # Word/HTML table

# Residual checks (as in the regression lab)
bp  <- bptest(reg)                         # Breusch-Pagan, H0: constant variance
dw  <- dwtest(reg)                         # Durbin-Watson, about 2 = no autocorrelation
bg1 <- bgtest(reg, order = 1)              # Breusch-Godfrey, H0: no autocorrelation
bg12 <- bgtest(reg, order = 12)
jb  <- jarque.bera.test(residuals(reg))    # H0: normal residuals
checks <- data.frame(test = c("Breusch-Pagan (H0: constant variance)", "Durbin-Watson (about 2 = no autocorrelation)",
                              "Breusch-Godfrey, 1 lag", "Breusch-Godfrey, 12 lags", "Jarque-Bera (H0: normal residuals)"),
                     statistic = c(bp$statistic, dw$statistic, bg1$statistic, bg12$statistic, jb$statistic),
                     p_value = c(bp$p.value, NA, bg1$p.value, bg12$p.value, jb$p.value))
checks[, 2:3] <- round(checks[, 2:3], 4)
checks
vif(reg)                                   # above 5 would mean multicollinearity
# Variance is not constant and residuals are autocorrelated at lag 1 -> robust standard
# errors (HC3 and Newey-West). Residuals are not normal (COVID crash) -> robust regression (rlm).

par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1)); plot(reg); par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)     # the four standard diagnostic plots
save_plot("5a_regression_diagnostics", width = 1500, height = 1100)

hc3 <- coeftest(reg, vcov. = vcovHC(reg, type = "HC3"))
nw  <- coeftest(reg, vcov. = NeweyWest(reg, lag = 4, prewhite = FALSE))
rob <- rlm(NIFTY ~ CPI + REPO + YIELD10 + INR, data = dY, psi = psi.huber)
rob_t <- summary(rob)$coefficients[, "t value"]
reg_table <- data.frame(coefficient = coef(reg), p_OLS = summary(reg)$coefficients[, 4],
                        p_HC3 = hc3[, 4], p_NeweyWest = nw[, 4],
                        rlm_coefficient = coef(rob), p_rlm = 2 * pnorm(-abs(rob_t)))
round(reg_table, 4)
cat("R-squared =", round(summary(reg)$r.squared, 3), "(adjusted", round(summary(reg)$adj.r.squared, 3), ")\n")

# Hypothesis tests H1-H4: H0: beta = 0 vs Ha: beta < 0 (one-sided, HC3 t-statistics)
t_hc3 <- hc3[MACRO, "t value"]
hyp <- data.frame(H0 = paste0("beta_", MACRO, " = 0"), Ha = paste0("beta_", MACRO, " < 0"),
                  coefficient = coef(reg)[MACRO], t_HC3 = t_hc3, one_sided_p = pt(t_hc3, df = reg$df.residual))
hyp$decision <- ifelse(hyp$one_sided_p < 0.05, "reject H0", "do not reject H0")
rownames(hyp) <- c("H1 CPI", "H2 repo", "H3 10Y", "H4 rupee")
hyp[, 3:5] <- round(hyp[, 3:5], 4)
hyp

ci <- coefci(reg, vcov. = vcovHC(reg, type = "HC3"))[MACRO, ]
plot(coef(reg)[MACRO], 1:4, xlim = range(ci), yaxt = "n", pch = 19, xlab = "effect on Nifty return (%)", ylab = "",
     main = "Effect on the Nifty return, same month (95% CI, HC3)")
arrows(ci[, 1], 1:4, ci[, 2], 1:4, angle = 90, code = 3, length = 0.05)
axis(2, at = 1:4, labels = LABEL[MACRO], las = 1, cex.axis = 0.7); abline(v = 0, lty = 2)
save_plot("5b_coefficients", width = 1400, height = 650)

# H5 with a regression: does this month's macro news predict NEXT month's Nifty return?
n <- nrow(dY)
lagged <- data.frame(NIFTY = dY$NIFTY[-1], CPI_lag1 = dY$CPI[-n], REPO_lag1 = dY$REPO[-n],
                     YIELD10_lag1 = dY$YIELD10[-n], INR_lag1 = dY$INR[-n], NIFTY_lag1 = dY$NIFTY[-n])
pred <- lm(NIFTY ~ ., data = lagged)
coeftest(pred, vcov. = NeweyWest(pred, lag = 4, prewhite = FALSE))
w <- linearHypothesis(pred, c("CPI_lag1 = 0", "REPO_lag1 = 0", "YIELD10_lag1 = 0", "INR_lag1 = 0"),
                      vcov. = NeweyWest(pred, lag = 4, prewhite = FALSE), test = "Chisq")
cat("Joint test that last month's CPI, repo, 10Y and rupee changes do not predict this month's Nifty: p =",
    round(w[2, "Pr(>Chisq)"], 3), "\n")


# ---- Step 6: Vector autoregression (VAR) ----------------------------------------
# A regression treats the macro variables as given. But the Nifty may also affect them,
# so we let all five variables explain each other: a VAR, where every equation is an
# OLS regression on the lags of all five variables.

# 6a. Lag length: start from the lag chosen by AIC, then check the residuals for
# autocorrelation (multivariate LM test). If they are autocorrelated, add a lag.
sel <- VARselect(dY, lag.max = 10, type = "const")
sel$selection
p <- max(sel$selection[["AIC(n)"]], 1)
for (lags in p:(p + 2)) {
  fit_try <- VAR(dY, p = lags, type = "const")
  lm_p <- sapply(1:2, function(h) serial.test(fit_try, lags.bg = h, type = "ES")$serial$p.value)
  cat("VAR with", lags, "lags: LM test p-values at lags 1 and 2 =", round(lm_p, 3), "\n")
  if (min(lm_p) >= 0.05) { p <- lags; break }
}
cat("-> We use", p, "lags: the first lag length with no residual autocorrelation.\n")

# 6b. Long-run relationship (Johansen). All series are I(1), so before modelling only the
# changes we check whether their levels move together. Rank 0 -> VAR in changes; otherwise VECM.
jo <- ca.jo(Y, type = "trace", ecdet = "none", K = p + 1)
summary(jo)
johansen_rank <- function(j) { stat <- rev(j@teststat); cv <- rev(j@cval[, "5pct"]); sum(cumprod(stat > cv)) }
rank <- johansen_rank(jo)
cat("Cointegrating rank =", rank, ifelse(rank == 0, "-> no long-run relationship: VAR in monthly changes",
                                         "-> long-run relationship: a VECM would be needed"), "\n")
other <- sapply(1:5, function(k) johansen_rank(ca.jo(Y, type = "trace", ecdet = "none", K = k + 1)))
names(other) <- 1:5
cat("Rank at other lag lengths (trace test):", paste(names(other), other, sep = ":", collapse = "  "),
    "-> the evidence on a long-run link is mixed\n")

# 6c. Estimate the VAR and test Granger causality (X Granger-causes Y if past X helps predict Y)
fit <- VAR(dY, p = p, type = "const")
summary(fit$varresult$NIFTY)                                 # the Nifty equation
cat("VAR in monthly changes,", p, "lags,", fit$obs, "months. Largest root modulus:",
    round(max(roots(fit)), 3), "(must be below 1)\n")

wald_p <- function(model, eq, cause) {
  # Wald test that all lags of 'cause' are zero in equation 'eq'
  r <- paste0(rep(cause, each = model$p), ".l", 1:model$p, " = 0")
  linearHypothesis(model$varresult[[eq]], r, test = "Chisq")[2, "Pr(>Chisq)"]
}
granger <- data.frame(test = c(paste(MACRO, "-> NIFTY"), "ALL four -> NIFTY", paste("NIFTY ->", MACRO)),
                      p_value = c(sapply(MACRO, function(v) wald_p(fit, "NIFTY", v)), wald_p(fit, "NIFTY", MACRO),
                                  sapply(MACRO, function(v) wald_p(fit, v, "NIFTY"))))
granger$result <- ifelse(granger$p_value < 0.05, "Granger-causes", "no")
granger$p_value <- round(granger$p_value, 3)
granger
causality(fit, cause = MACRO)$Granger                        # class function: macro block -> Nifty (F-test)
causality(fit, cause = "NIFTY")$Granger                      # Nifty -> all four macro variables

# Same-month link (instantaneous causality)
inst <- sapply(names(dY), function(v) causality(fit, cause = v)$Instant$p.value)
round(inst, 4)

pm <- matrix(NA, 5, 5, dimnames = list(causing = names(dY), caused = names(dY)))
for (caused in names(dY)) for (causing in names(dY)) if (caused != causing) pm[causing, caused] <- wald_p(fit, caused, causing)
round(pm, 3)
par(mar = c(5, 7, 4, 2))
image(1:5, 1:5, t(pmin(pm, 0.2)[5:1, ]), zlim = c(0, 0.2), col = rev(hcl.colors(20, "viridis")), axes = FALSE,
      xlab = "caused (equation)", ylab = "", main = "Granger causality p-values (yellow = significant)")
axis(1, 1:5, colnames(pm)); axis(2, 1:5, rev(rownames(pm)), las = 1)
mtext("causing", side = 2, line = 5.5)
text(rep(1:5, each = 5), rep(5:1, 5), ifelse(is.na(pm), "", sprintf("%.3f", pm)), cex = 0.8,
     col = ifelse(!is.na(pm) & pm < 0.1, "black", "white"))
par(mar = c(5, 4, 4, 2) + 0.1)
save_plot("6a_granger_heatmap", width = 1100, height = 900)

# 6d. Impulse responses: how does the Nifty respond to a one-s.d. shock in each variable?
# Ordering CPI -> repo -> 10Y -> INR -> Nifty (the RBI sets the repo rate after seeing
# inflation; the bond market reacts to the RBI; the Nifty reacts to everything within the
# month). Cumulative responses = effect on the level of the Nifty; 90% bootstrap bands.
ir <- irf(fit, response = "NIFTY", n.ahead = 24, ortho = TRUE, cumulative = TRUE,
          boot = TRUE, ci = 0.90, runs = 500, seed = 42)
irf_table <- data.frame(shock = names(dY),
                        on_impact  = sapply(names(dY), function(s) ir$irf[[s]][1, "NIFTY"]),
                        after_12m  = sapply(names(dY), function(s) ir$irf[[s]][13, "NIFTY"]),
                        lower_90   = sapply(names(dY), function(s) ir$Lower[[s]][13, "NIFTY"]),
                        upper_90   = sapply(names(dY), function(s) ir$Upper[[s]][13, "NIFTY"]))
irf_table$band_excludes_0 <- irf_table$lower_90 > 0 | irf_table$upper_90 < 0
irf_table[, 2:5] <- round(irf_table[, 2:5], 2)
irf_table

par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1))
for (s in names(dY)) {
  plot(0:24, ir$irf[[s]][, "NIFTY"], type = "l", lwd = 2, col = "navy", ylim = range(ir$Lower[[s]], ir$Upper[[s]], 0),
       xlab = "months after the shock", ylab = "Nifty, % (cumulative)", main = paste("Shock:", LABEL[s]))
  polygon(c(0:24, 24:0), c(ir$Lower[[s]][, "NIFTY"], rev(ir$Upper[[s]][, "NIFTY"])), col = adjustcolor("steelblue", 0.25), border = NA)
  abline(h = 0)
}
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
save_plot("6b_impulse_responses", width = 1800, height = 1000)

# 6e. Variance decomposition: what share of the Nifty's unexpected movements comes from each shock?
fe <- fevd(fit, n.ahead = 24)$NIFTY * 100
round(fe[c(1, 3, 6, 12, 24), ], 1)
par(mar = c(5, 4, 4, 13), xpd = TRUE)
barplot(t(fe), col = c("darkorange", "slategray", "grey70", "seagreen", "navy"), border = NA,
        names.arg = 1:24, xlab = "months ahead", ylab = "% of Nifty forecast-error variance",
        main = "Variance decomposition of the Nifty return", legend.text = LABEL[colnames(fe)],
        args.legend = list(x = "right", inset = c(-0.32, 0), bty = "n", cex = 0.8))
par(mar = c(5, 4, 4, 2) + 0.1, xpd = FALSE)
save_plot("6c_variance_decomposition", width = 1500, height = 800)

# 6f. Residual checks of the VAR
serial.test(fit, lags.pt = 12, type = "PT.asymptotic")      # portmanteau, H0: no autocorrelation
serial.test(fit, lags.pt = 24, type = "PT.asymptotic")
lm_1_6 <- sapply(1:6, function(h) serial.test(fit, lags.bg = h, type = "ES")$serial$p.value)
cat("LM test p-values, lags 1-6:", round(lm_1_6, 3), "\n")
normality.test(fit)$jb.mul$JB                              # H0: normal residuals (fails: COVID crash months)
arch <- arch.test(fit, lags.single = 12, multivariate.only = FALSE)
round(sapply(arch$arch.uni, function(t) t$p.value), 3)     # ARCH test per equation, H0: no volatility clustering

par(mfrow = c(1, 2), mar = c(3, 3, 2.5, 1))
plot(months_d[-(1:p)], residuals(fit)[, "NIFTY"], type = "l", xlab = "", ylab = "", main = "Residuals of the Nifty equation")
abline(h = 0)
ev <- roots(fit, modulus = FALSE)
plot(cos(seq(0, 2 * pi, length = 200)), sin(seq(0, 2 * pi, length = 200)), type = "l", col = "grey", asp = 1,
     xlab = "", ylab = "", main = "Roots inside the unit circle = stable VAR")
points(Re(ev), Im(ev), pch = 19, col = "navy")
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
save_plot("6d_var_diagnostics", width = 1600, height = 700)


# ---- Step 7: Robustness ---------------------------------------------------------
# Do the main results hold if we change one choice at a time?
# 1. Without the repo rate (four variables; lag chosen by the same rule)
# 2. COVID dummies for March and April 2020
# 3. Before COVID (sample ends February 2020)
# 4. Month-end values instead of monthly averages

choose_lags <- function(data) {
  q <- max(VARselect(data, lag.max = 10, type = "const")$selection[["AIC(n)"]], 1)
  for (L in q:(q + 2)) {
    f <- VAR(data, p = L, type = "const")
    if (min(sapply(1:2, function(h) serial.test(f, lags.bg = h, type = "ES")$serial$p.value)) >= 0.05) return(L)
  }
  q
}
summary_of <- function(data, lags, exog = NULL, name = "") {
  f <- VAR(data, p = lags, type = "const", exogen = exog)
  macro <- setdiff(names(data), "NIFTY")
  c12 <- irf(f, response = "NIFTY", n.ahead = 12, ortho = TRUE, cumulative = TRUE, boot = FALSE)$irf
  data.frame(model = name, lags = lags, months = f$obs,
             ALL_to_NIFTY_p = wald_p(f, "NIFTY", macro),
             NIFTY_to_REPO_p = if ("REPO" %in% macro) wald_p(f, "REPO", "NIFTY") else NA,
             NIFTY_to_YIELD10_p = wald_p(f, "YIELD10", "NIFTY"),
             resp12_CPI = c12$CPI[13, 1], resp12_REPO = if ("REPO" %in% macro) c12$REPO[13, 1] else NA,
             resp12_YIELD10 = c12$YIELD10[13, 1], resp12_INR = c12$INR[13, 1])
}

dY4 <- dY[, c("CPI", "YIELD10", "INR", "NIFTY")]
covid <- cbind(D2020_03 = as.numeric(months_d == as.Date("2020-03-01")),
               D2020_04 = as.numeric(months_d == as.Date("2020-04-01")))
Y_end <- data.frame(CPI = 100 * df$LCPI, REPO = df$REPO_END, YIELD10 = df$GSEC10,
                    INR = 100 * log(df$USDINR_END), NIFTY = 100 * log(df$NIFTY_END))
dY_end <- as.data.frame(apply(Y_end, 2, diff))

robust <- rbind(summary_of(dY, p, name = "Main model"),
                summary_of(dY4, choose_lags(dY4), name = "Without repo rate"),
                summary_of(dY, p, exog = covid, name = "COVID dummies"),
                summary_of(dY[months_d <= as.Date("2020-02-01"), ], p, name = "Before COVID"),
                summary_of(dY_end, p, name = "Month-end values"))
robust[, -(1:3)] <- round(robust[, -(1:3)], 3)
robust

par(mfrow = c(1, 2), mar = c(4, 9, 3, 1))
barplot(rev(robust$resp12_INR), names.arg = rev(robust$model), horiz = TRUE, las = 1, col = "seagreen",
        main = "Nifty response to a rupee shock after 12 months (%)")
barplot(rev(robust$ALL_to_NIFTY_p), names.arg = rev(robust$model), horiz = TRUE, las = 1, col = "steelblue",
        xlim = c(0, 1), main = "p-value: do the macro variables predict the Nifty?")
abline(v = 0.05, col = "red", lty = 2)
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
save_plot("7a_robustness", width = 1800, height = 650)


# ---- Step 8: Findings and export ------------------------------------------------

cat("KEY NUMBERS\n")
cat("1. Same month (regression): rupee depreciation of 1% -> Nifty", round(coef(reg)["INR"], 2),
    "% (HC3 p =", signif(hc3["INR", 4], 2), "); CPI p =", round(hc3["CPI", 4], 2), ", repo p =", round(hc3["REPO", 4], 2),
    ", 10Y p =", round(hc3["YIELD10", 4], 2), "; R-squared =", round(summary(reg)$r.squared, 2), "\n")
cat("2. Predictability: all four macro variables -> Nifty, Granger p =", granger$p_value[5], "\n")
cat("3. Nifty -> repo rate, Granger p =", granger$p_value[7], "(with COVID dummies p =", robust$NIFTY_to_REPO_p[3], ")\n")
cat("4. Rupee shock -> Nifty after 12 months:", irf_table["INR", "after_12m"], "% [", irf_table["INR", "lower_90"], ",",
    irf_table["INR", "upper_90"], "]; rupee explains", round(fe[24, "INR"], 1), "% of Nifty variance\n")
cat("5. Repo shock -> Nifty after 12 months:", irf_table["REPO", "after_12m"], "% [", irf_table["REPO", "lower_90"], ",",
    irf_table["REPO", "upper_90"], "]; repo explains", round(fe[24, "REPO"], 1), "% of Nifty variance\n")
cat("6. Long run: Johansen rank =", rank, "at", p, "lags\n")

write.csv(ur, "output/t1_stationarity.csv", row.names = FALSE)
write.csv(reg_table, "output/t2_regression.csv")
write.csv(checks, "output/t3_regression_checks.csv", row.names = FALSE)
write.csv(hyp, "output/t4_hypothesis_tests.csv")
write.csv(granger, "output/t5_granger.csv", row.names = FALSE)
write.csv(irf_table, "output/t6_impulse_responses.csv", row.names = FALSE)
write.csv(round(fe[c(1, 3, 6, 12, 24), ], 2), "output/t7_variance_decomposition.csv")
write.csv(robust, "output/t8_robustness.csv", row.names = FALSE)
cat("Saved: output/*.csv, output/regression_table.html and output/*.png\n")

# What we conclude
# 1. The rupee is the only macro variable with a significant link to the Nifty. A weaker
#    rupee goes with a lower Nifty in the same month, in the regression and in the VAR; the
#    result holds in every robustness check. This is an association, not proof of cause:
#    foreign portfolio flows are a likely common driver of both.
# 2. Interest rates and inflation have no significant same-month effect. The repo rate in
#    particular shows no detectable effect on the Nifty, in the same month or later.
# 3. Published macro data does not predict next month's Nifty (all four together p = 0.515;
#    CPI alone p = 0.051, and not robust to the seasonal-adjustment method): consistent with
#    semi-strong market efficiency.
# 4. The Nifty moves before the RBI, but this comes from one episode: the March 2020 crash
#    came before the RBI's emergency rate cuts. With COVID dummies the effect disappears.
# 5. No robust long-run relationship: the Johansen rank depends on the lag length.
# Limits: monthly data; the latest CPI month is provisional; residuals are not normal
# because of the COVID crash (robust errors, bootstrap bands); impulse responses depend on
# the variable ordering.
