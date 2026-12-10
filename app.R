###############################################################################
# FATS Group Project - Topic 10: interactive dashboard in R Shiny
# Impact of macroeconomic variables on the Indian stock market (Nifty 50)
#
# How to run: open FATS_Topic10.Rproj in RStudio, open this file and click
# "Run App" (top right of the script window), or type shiny::runApp() in the Console.
# The app reads output/nifty_macro_monthly.csv, which FATS_Topic10_Macro_Nifty.R
# writes in Step 2. If you download newer data, run that script again first.
###############################################################################

# install.packages(c("shiny", "bslib"))   # run only once

library(shiny)
library(vars)       # VARselect, VAR, serial.test, causality, irf, fevd
library(lmtest)     # bptest, dwtest, bgtest, coeftest
library(sandwich)   # vcovHC (HC3) and NeweyWest
library(car)        # vif, linearHypothesis
library(tseries)    # jarque.bera.test
library(urca)       # ur.kpss (used by the helpers)
source("FATS_helpers.R")   # adf_aic(), kpss_auto()

if (!file.exists("output/nifty_macro_monthly.csv"))
  stop("Run FATS_Topic10_Macro_Nifty.R once first: it creates output/nifty_macro_monthly.csv")


# ---- Data and helper functions (run once when the app starts) -------------------

df <- read.csv("output/nifty_macro_monthly.csv")
df$month <- as.Date(df$month)

MACRO <- c("CPI", "REPO", "YIELD10", "INR")
VARS  <- c(MACRO, "NIFTY")
LABEL <- c(CPI = "CPI inflation (%)", REPO = "Change in repo rate (pp)", YIELD10 = "Change in 10Y yield (pp)",
           INR = "INR depreciation (%)", NIFTY = "Nifty return (%)")
NAMES <- c(CPI = "CPI", REPO = "Repo rate", YIELD10 = "10Y yield", INR = "Rupee (USD/INR)", NIFTY = "Nifty 50")
SERIES <- c("Nifty 50" = "NIFTY", "CPI (2024 = 100)" = "CPI", "USD/INR" = "USDINR",
            "RBI repo rate (%)" = "REPO", "10-year G-Sec yield (%)" = "GSEC10")

# monthly changes used in all models: logs x 100 -> % changes; interest rates -> pp changes
make_changes <- function(d, month_end = FALSE) {
  Y <- data.frame(CPI = 100 * d$LCPI,
                  REPO = if (month_end) d$REPO_END else d$REPO,
                  YIELD10 = d$GSEC10,
                  INR = 100 * log(if (month_end) d$USDINR_END else d$USDINR),
                  NIFTY = 100 * log(if (month_end) d$NIFTY_END else d$NIFTY))
  list(Y = Y, dY = as.data.frame(apply(Y, 2, diff)), month = d$month[-1])
}
base <- make_changes(df)

covid_dummies <- function(m) cbind(D2020_03 = as.numeric(m == as.Date("2020-03-01")),
                                   D2020_04 = as.numeric(m == as.Date("2020-04-01")))

wald_p <- function(model, eq, cause) {
  # Wald test that all lags of 'cause' are zero in equation 'eq' of a VAR
  r <- paste0(rep(cause, each = model$p), ".l", 1:model$p, " = 0")
  linearHypothesis(model$varresult[[eq]], r, test = "Chisq")[2, "Pr(>Chisq)"]
}
fmt_p <- function(p) ifelse(is.na(p), "-", ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))

skew <- function(x) { n <- length(x); z <- (x - mean(x)) / sd(x); n / ((n - 1) * (n - 2)) * sum(z^3) }
exkurt <- function(x) { n <- length(x); z <- (x - mean(x)) / sd(x)
  n * (n + 1) / ((n - 1) * (n - 2) * (n - 3)) * sum(z^4) - 3 * (n - 1)^2 / ((n - 2) * (n - 3)) }

# Stationarity table (full sample)
TREND <- c(CPI = "ct", REPO = "c", YIELD10 = "c", INR = "ct", NIFTY = "ct")
ur_table <- do.call(rbind, lapply(VARS, function(v) {
  lv <- adf_aic(base$Y[[v]], TREND[[v]]); kl <- kpss_auto(base$Y[[v]], TREND[[v]])
  dv <- adf_aic(base$dY[[v]], "c");       kd <- kpss_auto(base$dY[[v]], "c")
  data.frame(Series = NAMES[[v]], `ADF p (level)` = fmt_p(lv$p), `KPSS p (level)` = fmt_p(kl$p),
             `ADF p (change)` = fmt_p(dv$p), `KPSS p (change)` = fmt_p(kd$p),
             Verdict = ifelse(dv$p < 0.05 & kd$p >= 0.05 & (lv$p >= 0.05 | kl$p < 0.05), "I(1)", "check"),
             check.names = FALSE)
}))

# Robustness table: one choice changed at a time (as in Step 7 of the script)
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
  c12 <- irf(f, response = "NIFTY", n.ahead = 12, cumulative = TRUE, boot = FALSE)$irf
  data.frame(Model = name, Lags = as.integer(lags), Months = as.integer(f$obs),
             `All macro -> Nifty, p` = wald_p(f, "NIFTY", macro),
             `Nifty -> repo, p` = if ("REPO" %in% macro) wald_p(f, "REPO", "NIFTY") else NA,
             `Nifty -> 10Y, p` = wald_p(f, "YIELD10", "NIFTY"),
             `12m response to rupee shock (%)` = c12$INR[13, 1], check.names = FALSE)
}
end <- make_changes(df, month_end = TRUE)
robust <- rbind(summary_of(base$dY, 4, name = "Main model"),
                summary_of(base$dY[, -2], choose_lags(base$dY[, -2]), name = "Without repo rate"),
                summary_of(base$dY, 4, exog = covid_dummies(base$month), name = "COVID dummies"),
                summary_of(base$dY[base$month <= as.Date("2020-02-01"), ], 4, name = "Before COVID"),
                summary_of(end$dY, 4, name = "Month-end values"))

# Main model, for the summary tab
main_reg <- lm(NIFTY ~ CPI + REPO + YIELD10 + INR, data = base$dY)
main_hc3 <- coeftest(main_reg, vcov. = vcovHC(main_reg, type = "HC3"))
main_var <- VAR(base$dY, p = 4, type = "const")
main_fe  <- fevd(main_var, n.ahead = 12)$NIFTY[12, ] * 100


# ---- User interface ---------------------------------------------------------------

value_box <- function(big, small) wellPanel(h2(big, style = "margin-top:0"), p(small))

ui <- navbarPage(
  "FATS Topic 10: Macro variables and the Nifty 50",
  theme = bslib::bs_theme(bootswatch = "flatly"),

  tabPanel("Summary",
    fluidRow(
      column(3, value_box(sprintf("%.2f%%", coef(main_reg)["INR"]),
                          sprintf("Nifty return when the rupee weakens 1%% in the same month (HC3 t = %.2f)", main_hc3["INR", 3]))),
      column(3, value_box(sprintf("p = %.3f", wald_p(main_var, "NIFTY", MACRO)),
                          "Do last month's CPI, repo, 10Y and rupee changes predict the Nifty? (VAR Granger test)")),
      column(3, value_box(sprintf("%.1f%%", main_fe["INR"]),
                          "Share of the Nifty's 12-month forecast-error variance due to rupee shocks")),
      column(3, value_box(sprintf("p = %.3f", wald_p(main_var, "REPO", "NIFTY")),
                          "Nifty -> repo rate (Granger); disappears with COVID dummies"))),
    h4("What we conclude"),
    tags$ol(
      tags$li("The rupee is the only macro variable with a significant link to the Nifty, in the same month."),
      tags$li("Interest rates (repo, 10Y) and CPI inflation have no significant effect."),
      tags$li("Published macro data does not predict next month's Nifty: consistent with semi-strong efficiency."),
      tags$li("The Nifty moves before the RBI only because of the March 2020 crash."),
      tags$li("No robust long-run (cointegrating) relationship.")),
    p(em(sprintf("Data: %s to %s, %d months. Sources: NSE Indices, MoSPI, RBI and FBIL, OECD via FRED, BIS.",
                 format(min(df$month), "%b %Y"), format(max(df$month), "%b %Y"), nrow(df))))),

  tabPanel("Data",
    sidebarLayout(
      sidebarPanel(
        selectInput("series", "Series", SERIES),
        radioButtons("view", "Show", c("Level", "Monthly change")),
        sliderInput("range", "Sample", min = min(df$month), max = max(df$month),
                    value = range(df$month), timeFormat = "%b %Y"),
        downloadButton("download", "Download monthly data (CSV)")),
      mainPanel(plotOutput("p_data", height = 360),
                h4("Monthly changes in the selected sample"), tableOutput("t_desc")))),

  tabPanel("Stationarity",
    sidebarLayout(
      sidebarPanel(selectInput("ur_var", "Series to plot", setNames(VARS, NAMES[VARS])),
                   helpText("ADF: H0 = unit root (lags by AIC). KPSS: H0 = stationary (automatic lags).",
                            "I(1) = non-stationary in levels, stationary in monthly changes.")),
      mainPanel(tableOutput("t_ur"), plotOutput("p_ur", height = 300)))),

  tabPanel("Regression",
    sidebarLayout(
      sidebarPanel(
        checkboxGroupInput("x", "Macro variables (same month)", setNames(MACRO, LABEL[MACRO]), selected = MACRO),
        radioButtons("se", "Standard errors", c("OLS", "HC3 (heteroskedasticity)", "Newey-West (autocorrelation)"),
                     selected = "HC3 (heteroskedasticity)"),
        sliderInput("reg_range", "Sample", min = min(base$month), max = max(base$month),
                    value = range(base$month), timeFormat = "%b %Y"),
        checkboxInput("reg_covid", "Add COVID dummies (Mar and Apr 2020)", FALSE)),
      mainPanel(h4("Nifty return on macro changes"), tableOutput("t_reg"), textOutput("reg_fit"),
                h4("Residual checks"), tableOutput("t_checks"), plotOutput("p_reg", height = 520)))),

  tabPanel("VAR & Granger",
    sidebarLayout(
      sidebarPanel(
        sliderInput("p", "Lag length", min = 1, max = 8, value = 4, step = 1),
        helpText("Our rule (AIC, then add lags until the LM test is clean) gives 4 lags."),
        radioButtons("sample", "Sample", c("Full sample", "Before COVID (to Feb 2020)", "Full sample + COVID dummies")),
        radioButtons("prices", "Prices", c("Monthly average", "Month-end")),
        checkboxInput("drop_repo", "Leave out the repo rate", FALSE),
        helpText("These settings also drive the impulse-response and variance-decomposition tabs.")),
      mainPanel(textOutput("var_spec"), h4("Granger causality (Wald test p-values)"), tableOutput("t_granger"),
                h4("Model checks"), tableOutput("t_varcheck"),
                h4("Lag length by information criteria"), tableOutput("t_select")))),

  tabPanel("Impulse responses",
    sidebarLayout(
      sidebarPanel(
        selectInput("shock", "Shock to", setNames(VARS, NAMES[VARS]), selected = "INR"),
        sliderInput("h", "Months after the shock", min = 6, max = 36, value = 24),
        checkboxInput("cum", "Cumulative (effect on the Nifty level)", TRUE),
        sliderInput("runs", "Bootstrap repetitions", min = 100, max = 1000, value = 200, step = 100),
        helpText("Cholesky ordering: CPI, repo, 10Y, rupee, Nifty. 90% bootstrap bands.",
                 "More repetitions = smoother bands but slower.")),
      mainPanel(textOutput("irf_spec"), plotOutput("p_irf", height = 380), tableOutput("t_irf")))),

  tabPanel("Variance decomposition",
    sidebarLayout(
      sidebarPanel(sliderInput("fe_h", "Months ahead (table)", min = 1, max = 24, value = 12)),
      mainPanel(textOutput("fe_spec"), plotOutput("p_fevd", height = 380), tableOutput("t_fevd")))),

  tabPanel("Robustness",
    h4("Do the main results hold when we change one choice at a time?"),
    tableOutput("t_robust"), plotOutput("p_robust", height = 320))
)


# ---- Server: the calculations behind each output ----------------------------------

server <- function(input, output, session) {

  # Data tab
  data_sel <- reactive({
    d <- df[df$month >= input$range[1] & df$month <= input$range[2], ]
    validate(need(nrow(d) > 24, "Choose a sample of at least two years."))
    d
  })
  output$p_data <- renderPlot({
    d <- data_sel(); x <- d[[input$series]]
    lab <- names(SERIES)[SERIES == input$series]
    if (input$view == "Level") {
      plot(d$month, x, type = ifelse(input$series == "REPO", "s", "l"), lwd = 2, col = "navy", xlab = "", ylab = "", main = lab)
    } else {
      ch <- if (input$series %in% c("REPO", "GSEC10")) diff(x) else 100 * diff(log(x))
      plot(d$month[-1], ch, type = "h", col = "steelblue", xlab = "", ylab = "",
           main = paste(lab, ifelse(input$series %in% c("REPO", "GSEC10"), "- monthly change (pp)", "- monthly change (%)")))
      abline(h = 0)
    }
  })
  output$t_desc <- renderTable({
    dY <- make_changes(data_sel())$dY
    data.frame(Variable = LABEL[names(dY)], Mean = sapply(dY, mean), `S.D.` = sapply(dY, sd),
               Min = sapply(dY, min), Max = sapply(dY, max), Skew = sapply(dY, skew), `Ex. kurtosis` = sapply(dY, exkurt),
               `Jarque-Bera p` = fmt_p(sapply(dY, function(x) jarque.bera.test(x)$p.value)), check.names = FALSE)
  }, digits = 3)
  output$download <- downloadHandler(filename = function() "nifty_macro_monthly.csv",
                                     content = function(file) write.csv(df, file, row.names = FALSE))

  # Stationarity tab
  output$t_ur <- renderTable(ur_table)
  output$p_ur <- renderPlot({
    v <- input$ur_var
    par(mfrow = c(1, 2), mar = c(3, 3, 2.5, 1))
    plot(df$month, base$Y[[v]], type = "l", col = "navy", xlab = "", ylab = "", main = paste(NAMES[[v]], "- level"))
    plot(base$month, base$dY[[v]], type = "l", col = "steelblue", xlab = "", ylab = "", main = LABEL[[v]]); abline(h = 0)
  })

  # Regression tab
  reg_fit <- reactive({
    validate(need(length(input$x) > 0, "Tick at least one macro variable."))
    keep <- base$month >= input$reg_range[1] & base$month <= input$reg_range[2]
    d <- base$dY[keep, ]; m <- base$month[keep]
    validate(need(nrow(d) > 30, "Choose a longer sample."))
    f <- paste("NIFTY ~", paste(input$x, collapse = " + "))
    if (input$reg_covid && any(m %in% as.Date(c("2020-03-01", "2020-04-01")))) {
      d <- cbind(d, covid_dummies(m)); f <- paste(f, "+ D2020_03 + D2020_04")
    }
    lm(as.formula(f), data = d)
  })
  output$t_reg <- renderTable({
    reg <- reg_fit()
    V <- switch(input$se, "OLS" = vcov(reg), "HC3 (heteroskedasticity)" = vcovHC(reg, type = "HC3"),
                NeweyWest(reg, lag = 4, prewhite = FALSE))
    ct <- coeftest(reg, vcov. = V)
    data.frame(Term = rownames(ct), Coefficient = ct[, 1], `Std. error` = ct[, 2], t = ct[, 3],
               p = fmt_p(ct[, 4]), `One-sided p (Ha: beta < 0)` = fmt_p(pt(ct[, 3], reg$df.residual)), check.names = FALSE)
  }, digits = 3)
  output$reg_fit <- renderText({
    s <- summary(reg_fit())
    sprintf("N = %d months | R-squared = %.3f (adjusted %.3f) | F-test p = %s", length(s$residuals), s$r.squared,
            s$adj.r.squared, fmt_p(pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)))
  })
  output$t_checks <- renderTable({
    reg <- reg_fit()
    vif_max <- if (length(input$x) > 1) max(vif(reg)) else NA
    data.frame(Check = c("Breusch-Pagan (H0: constant variance)", "Durbin-Watson (about 2 = no autocorrelation)",
                         "Breusch-Godfrey, 1 lag (H0: no autocorrelation)", "Jarque-Bera (H0: normal residuals)",
                         "Largest VIF (above 5 = multicollinearity)"),
               Value = c(bptest(reg)$statistic, dwtest(reg)$statistic, bgtest(reg, order = 1)$statistic,
                         jarque.bera.test(residuals(reg))$statistic, vif_max),
               p = c(fmt_p(bptest(reg)$p.value), "-", fmt_p(bgtest(reg, order = 1)$p.value),
                     fmt_p(jarque.bera.test(residuals(reg))$p.value), "-"))
  }, digits = 3)
  output$p_reg <- renderPlot({ par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1)); suppressWarnings(plot(reg_fit())) })

  # VAR settings shared by the VAR, impulse-response and variance-decomposition tabs
  var_data <- reactive({
    ch <- make_changes(df, month_end = input$prices == "Month-end")
    dY <- ch$dY; m <- ch$month
    if (input$sample == "Before COVID (to Feb 2020)") { keep <- m <= as.Date("2020-02-01"); dY <- dY[keep, ]; m <- m[keep] }
    if (input$drop_repo) dY <- dY[, names(dY) != "REPO"]
    exog <- if (input$sample == "Full sample + COVID dummies") covid_dummies(m) else NULL
    list(dY = dY, exog = exog)
  })
  var_fit <- reactive({
    v <- var_data()
    # do.call stores the actual data in the model, so the bootstrap in irf() can re-estimate it
    do.call(VAR, list(y = v$dY, p = input$p, type = "const", exogen = v$exog))
  })
  spec_text <- reactive(sprintf("Model: VAR(%d) in monthly changes | %s | %s prices%s | %d months",
                                input$p, input$sample, tolower(input$prices),
                                ifelse(input$drop_repo, " | without repo rate", ""), var_fit()$obs))
  output$var_spec <- renderText(spec_text())
  output$irf_spec <- renderText(spec_text())
  output$fe_spec  <- renderText(spec_text())

  output$t_granger <- renderTable({
    f <- var_fit(); vs <- names(var_data()$dY); macro <- setdiff(vs, "NIFTY")
    rows <- c(paste(NAMES[macro], "-> Nifty"), "All macro variables -> Nifty", paste("Nifty ->", NAMES[macro]))
    p <- c(sapply(macro, function(v) wald_p(f, "NIFTY", v)), wald_p(f, "NIFTY", macro),
           sapply(macro, function(v) wald_p(f, v, "NIFTY")))
    data.frame(Test = rows, `p-value` = fmt_p(p), Result = ifelse(p < 0.05, "Granger-causes", ifelse(p < 0.10, "borderline (10%)", "no")),
               check.names = FALSE)
  })
  output$t_varcheck <- renderTable({
    f <- var_fit()
    lm_p <- sapply(1:2, function(h) serial.test(f, lags.bg = h, type = "ES")$serial$p.value)
    data.frame(Check = c("Largest root modulus (below 1 = stable)", "LM test, lag 1 (H0: no autocorrelation)",
                         "LM test, lag 2", "Portmanteau, 12 lags"),
               Result = c(sprintf("%.3f", max(roots(f))), fmt_p(lm_p[1]), fmt_p(lm_p[2]),
                          fmt_p(serial.test(f, lags.pt = 12, type = "PT.asymptotic")$serial$p.value)))
  })
  output$t_select <- renderTable({
    s <- VARselect(var_data()$dY, lag.max = 8, type = "const", exogen = var_data()$exog)
    data.frame(Criterion = c("AIC", "HQ", "SC (BIC)", "FPE"), `Lags chosen` = as.integer(s$selection), check.names = FALSE)
  })

  # Impulse responses
  irf_res <- reactive({
    validate(need(input$shock %in% names(var_data()$dY), "The repo rate is not in the model (see the VAR tab)."))
    withProgress(message = "Bootstrapping impulse responses", value = 0.5,
                 irf(var_fit(), impulse = input$shock, response = "NIFTY", n.ahead = input$h, ortho = TRUE,
                     cumulative = input$cum, boot = TRUE, ci = 0.90, runs = input$runs, seed = 42))
  })
  output$p_irf <- renderPlot({
    r <- irf_res(); s <- input$shock; h <- input$h
    mid <- r$irf[[s]][, "NIFTY"]; lo <- r$Lower[[s]][, "NIFTY"]; hi <- r$Upper[[s]][, "NIFTY"]
    plot(0:h, mid, type = "l", lwd = 2, col = "navy", ylim = range(lo, hi, 0), xlab = "months after the shock",
         ylab = ifelse(input$cum, "Nifty, % (cumulative)", "Nifty return, %"),
         main = paste("Response of the Nifty to a one-s.d. shock to", NAMES[[s]]))
    polygon(c(0:h, h:0), c(lo, rev(hi)), col = adjustcolor("steelblue", 0.25), border = NA)
    abline(h = 0)
  })
  output$t_irf <- renderTable({
    r <- irf_res(); s <- input$shock
    hz <- unique(c(0, 3, 6, 12, input$h)); hz <- hz[hz <= input$h]
    data.frame(`Months after shock` = as.integer(hz), Response = r$irf[[s]][hz + 1, "NIFTY"],
               `Lower 90%` = r$Lower[[s]][hz + 1, "NIFTY"], `Upper 90%` = r$Upper[[s]][hz + 1, "NIFTY"], check.names = FALSE)
  }, digits = 2)

  # Variance decomposition
  fe <- reactive(fevd(var_fit(), n.ahead = 24)$NIFTY * 100)
  output$p_fevd <- renderPlot({
    x <- fe(); cols <- c(CPI = "darkorange", REPO = "slategray", YIELD10 = "grey70", INR = "seagreen", NIFTY = "navy")
    par(mar = c(5, 4, 4, 13), xpd = TRUE)
    barplot(t(x), col = cols[colnames(x)], border = NA, names.arg = 1:24, xlab = "months ahead",
            ylab = "% of Nifty forecast-error variance", main = "Variance decomposition of the Nifty return",
            legend.text = LABEL[colnames(x)], args.legend = list(x = "right", inset = c(-0.3, 0), bty = "n", cex = 0.85))
  })
  output$t_fevd <- renderTable({
    x <- fe()[input$fe_h, ]
    data.frame(Shock = LABEL[names(x)], `Share of Nifty variance (%)` = x, check.names = FALSE)
  }, digits = 1)

  # Robustness
  output$t_robust <- renderTable({
    r <- robust; for (j in 4:6) r[[j]] <- fmt_p(r[[j]]); r
  }, digits = 2)
  output$p_robust <- renderPlot({
    par(mfrow = c(1, 2), mar = c(4, 9, 3, 1))
    barplot(rev(robust[[7]]), names.arg = rev(robust$Model), horiz = TRUE, las = 1, col = "seagreen",
            main = "Nifty response to a rupee shock after 12 months (%)")
    barplot(rev(robust[[4]]), names.arg = rev(robust$Model), horiz = TRUE, las = 1, col = "steelblue", xlim = c(0, 1),
            main = "p-value: do the macro variables predict the Nifty?")
    abline(v = 0.05, col = "red", lty = 2)
  })
}

shinyApp(ui, server)
