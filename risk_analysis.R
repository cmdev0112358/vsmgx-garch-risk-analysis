###############################################################################
### THESIS - CM
### VaR and Expected Shortfall on a multi-asset fund (VSMGX)
### Reference: Aloui & Mabrouk (2010)
###############################################################################
library(quantmod)
library(zoo)
library(moments)
library(FinTS)
library(tseries)
library(fracdiff)
library(fEGarch)

set.seed(123)

### 1 - DATA
### fund <- getSymbols("VSMGX", src = "yahoo",
### from = "1994-09-30", to = "2026-07-30",
### auto.assign = FALSE)
### prices <- na.omit(Ad(fund))
### write.zoo(prices, file = "VSMGX_prices.csv", sep = ",")
### ----

prices <- read.zoo("VSMGX_prices.csv", header = TRUE, sep = ",") 
print(NROW(prices))
print(range(index(prices)))

plot(prices, main = "VSMGX - Adjusted Close Price")

returns <- diff(log(prices)) * 100 
returns <- na.omit(returns)

rt <- zoo(as.numeric(returns), order.by = index(returns)) # returns + dates
r  <- as.numeric(rt)                                      # returns only

print(length(r))

plot(rt, main = "VSMGX - Daily Logarithmic Returns (%)", xlab = "Year", ylab = "Return (%)")

### Checking for zero-return days (NAV rounding)
zero_days <- index(returns)[r == 0] 
print(table(format(zero_days, "%Y")))


# 2 - DESCRIPTIVE STATISTICS ##################################################

statistics <- c( 
  observations = length(r), 
  mean         = mean(r), 
  median       = median(r), 
  maximum      = max(r), 
  minimum      = min(r), 
  std_dev      = sd(r), 
  skewness     = skewness(r), 
  kurtosis     = kurtosis(r) 
)
print(round(statistics, 4))

## mean
### H0 normal distribution of returns
print(jarque.test(r))

## variance
### H0 absence of volatility clustering
print(ArchTest(r, lags = 10))

## mean
### H0 autocorrelation
### Ljung-Box test on linear returns
print(Box.test(r, lag = 10, type = "Ljung-Box")) 
print(Box.test(r, lag = 20, type = "Ljung-Box"))

## variance
### Ljung-Box test on squared returns
print(Box.test(r^2, lag = 10, type = "Ljung-Box")) 
print(Box.test(r^2, lag = 20, type = "Ljung-Box"))

### Ljung-Box test on absolute returns
print(Box.test(abs(r), lag = 10, type = "Ljung-Box")) 
print(Box.test(abs(r), lag = 20, type = "Ljung-Box"))

### Stylized facts plots
### density of r
plot(density(r), main = "VSMGX Returns Distribution", xlab = "Return (%)", lwd = 2) 
curve(dnorm(x, mean(r), sd(r)), add = TRUE, col = "red", lwd = 2)

### with density scale histogram
hist(r, breaks = 100, freq = FALSE, main = "Returns Distribution vs Normal Curve", xlab = "Returns", ylab = "Density")

### Overlay the normal curve
curve(dnorm(x, mean = mean(r), sd = sd(r)), add = TRUE, col = "red", lwd = 2)

qqnorm(r, main = "Normal Q-Q plot") 
qqline(r, col = "red", lwd = 2)

### mean
acf(r, lag.max = 100, ylim = c(-0.06, 0.06), main = "ACF Linear Returns") # ylim = c(-0.06, 0.06)

### variance
acf(abs(r), lag.max = 100, main = "ACF Absolute Returns")


# 3 - UNIT ROOT AND STATIONARITY ##############################################

### H0: The series has a unit root (non-stationary)
print(adf.test(r))

### H0: The series has a unit root (non-stationary)
print(pp.test(r))

### H0: The series is stationary
print(kpss.test(r))


# 4 - LONG MEMORY: SEMIPARAMETRIC ESTIMATION OF d #############################

### Periodogram of absolute returns
sp <- spec.pgram(abs(r), taper = 0, detrend = FALSE, fast = FALSE, log = "no", main = "Periodogram of |r|")

### Zoom on low frequencies: here the explosion is visible
plot(sp$freq[1:300], sp$spec[1:300], type = "h", xlab = "frequency", ylab = "periodogram")

### Comparison: pure white noise -> flat
spec.pgram(rnorm(length(r)), taper = 0, detrend = FALSE, fast = FALSE, log = "no", main = "White Noise Periodogram")

gph_squared <- fdGPH(r^2) 
print(gph_squared)

sperio_squared <- fdSperio(r^2) 
print(sperio_squared)

gph_absolute <- fdGPH(abs(r)) 
print(gph_absolute)

sperio_absolute <- fdSperio(abs(r)) 
print(sperio_absolute)


# 5 - ESTIMATION OF THE FOUR MODELS ###########################################

### Last 1000 observations reserved for testing (as in the paper)
n_test <- 1000

### Mean equation: AR(1)
mean_ar1 <- mean_spec(orders = c(1, 0), long_memo = FALSE, include_mean = TRUE)

fit_garch <- garchm_estim(rt, 
                          model = "garch", 
                          orders = c(1, 1), 
                          cond_dist = "sstd", 
                          meanspec = mean_ar1, 
                          n_test = n_test) 
print(fit_garch)

fit_aparch <- garchm_estim(rt, 
                           model = "aparch", 
                           orders = c(1, 1), 
                           cond_dist = "sstd", 
                           meanspec = mean_ar1, 
                           n_test = n_test) 
print(fit_aparch)

fit_figarch <- garchm_estim(rt, 
                            model = "figarch", 
                            orders = c(1, 1), 
                            cond_dist = "sstd", 
                            meanspec = mean_ar1, 
                            n_test = n_test) 
print(fit_figarch)

fit_fiaparch <- garchm_estim(rt, 
                             model = "fiaparch", 
                             orders = c(1, 1), 
                             cond_dist = "sstd", 
                             meanspec = mean_ar1, 
                             n_test = n_test) 
print(fit_fiaparch)

### df explains fat tails (< 30 and p-value 0)
### skew explains asymmetry (negative since < 1)
### gamma explains leverage effect (APARCH and FIAPARCH)
### delta explains Taylor effect (APARCH and FIAPARCH)
### d explains long memory (FIGARCH and FIAPARCH)


# 6 - COMPARISON AMONG LOG-LIKELIHOOD, AIC, BIC ###############################
comparison <- data.frame( 
  model   = c("GARCH", "APARCH", "FIGARCH", "FIAPARCH"), 
  logLik  = c(fit_garch@llhood, 
              fit_aparch@llhood, 
              fit_figarch@llhood, 
              fit_fiaparch@llhood), 
  k       = c(length(fit_garch@pars), 
              length(fit_aparch@pars), 
              length(fit_figarch@pars), 
              length(fit_fiaparch@pars)), 
  AIC     = c(fit_garch@inf_criteria[["aic"]], 
              fit_aparch@inf_criteria[["aic"]], 
              fit_figarch@inf_criteria[["aic"]], 
              fit_fiaparch@inf_criteria[["aic"]]), 
  BIC     = c(fit_garch@inf_criteria[["bic"]], 
              fit_aparch@inf_criteria[["bic"]], 
              fit_figarch@inf_criteria[["bic"]], 
              fit_fiaparch@inf_criteria[["bic"]]) 
)

print(comparison[order(comparison$BIC), ]) 
print(comparison)


# 7 - LIKELIHOOD RATIO TEST ###################################################

### GARCH vs FIGARCH -> H0: d = 0 (1 restriction)
LR_garch_figarch <- 2 * (fit_figarch@llhood - fit_garch@llhood) 
print(LR_garch_figarch) 
print(pchisq(LR_garch_figarch, df = 1, lower.tail = FALSE))

### GARCH vs APARCH -> H0: gamma = 0 and delta = 2 (2 restrictions)
LR_garch_aparch <- 2 * (fit_aparch@llhood - fit_garch@llhood) 
print(LR_garch_aparch) 
print(pchisq(LR_garch_aparch, df = 2, lower.tail = FALSE))

### FIAPARCH vs FIGARCH -> H0: gamma = 0 and delta = 2 (2 restrictions)
LR_figarch_fiaparch <- 2 * (fit_fiaparch@llhood - fit_figarch@llhood) 
print(LR_figarch_fiaparch) 
print(pchisq(LR_figarch_fiaparch, df = 2, lower.tail = FALSE))

### FIAPARCH vs APARCH -> H0: d = 0 (1 restriction)
LR_aparch_fiaparch <- 2 * (fit_fiaparch@llhood - fit_aparch@llhood) 
print(LR_aparch_fiaparch) 
print(pchisq(LR_aparch_fiaparch, df = 1, lower.tail = FALSE))


# 8 - TESTS ON FIAPARCH PARAMETERS ############################################

### Section 7 jointly tests gamma = 0 and delta = 2 (LR).
### Here the two hypotheses are separated.
### R prints the t-value against zero: for delta and skew the relevant
### value is not zero, so the ratio must be recalculated.
print(fit_fiaparch@pars) 
print(fit_fiaparch@se)

### H0: delta = 2 (return to the variance metric -> FIGARCH)
t_delta <- (fit_fiaparch@pars[["delta"]] - 2) / fit_fiaparch@se[["delta"]] 
print(t_delta) 
print(2 * pnorm(-abs(t_delta)))

### H0: skew = 1 (symmetry of the conditional distribution)
t_skew <- (fit_fiaparch@pars[["skew"]] - 1) / fit_fiaparch@se[["skew"]] 
print(t_skew) 
print(2 * pnorm(-abs(t_skew)))


# 9 - STANDARDIZED RESIDUALS DIAGNOSTICS ######################################

eta_garch    <- as.numeric(fit_garch@etat) 
eta_aparch   <- as.numeric(fit_aparch@etat) 
eta_figarch  <- as.numeric(fit_figarch@etat) 
eta_fiaparch <- as.numeric(fit_fiaparch@etat)

### GARCH
print(Box.test(eta_garch,   lag = 20, type = "Ljung-Box")) 
print(Box.test(eta_garch^2, lag = 20, type = "Ljung-Box"))

### APARCH
print(Box.test(eta_aparch,   lag = 20, type = "Ljung-Box")) 
print(Box.test(eta_aparch^2, lag = 20, type = "Ljung-Box"))

### FIGARCH
print(Box.test(eta_figarch,   lag = 20, type = "Ljung-Box")) 
print(Box.test(eta_figarch^2, lag = 20, type = "Ljung-Box"))

### FIAPARCH
print(Box.test(eta_fiaparch,   lag = 20, type = "Ljung-Box")) 
print(Box.test(eta_fiaparch^2, lag = 20, type = "Ljung-Box"))

acf(eta_fiaparch^2, 
    lag.max = 20, 
    ylim = c(-0.06, 0.06), 
    main = "ACF Squared Standardized Residuals - FIAPARCH")


# 10 - OUT-OF-SAMPLE ROLLING FORECASTS ########################################

### One-step forecasts on the 1000 reserved observations,
### re-estimating parameters every 50 observations (as in the paper).
forecast_garch    <- predict_roll(fit_garch,    refit_after = 50) 
forecast_aparch   <- predict_roll(fit_aparch,   refit_after = 50) 
forecast_figarch  <- predict_roll(fit_figarch,  refit_after = 50) 
forecast_fiaparch <- predict_roll(fit_fiaparch, refit_after = 50)

### Check: no NA and forecasted volatility in a plausible range
print(summary(as.numeric(sigt(forecast_garch)))) 
print(summary(as.numeric(sigt(forecast_aparch)))) 
print(summary(as.numeric(sigt(forecast_figarch)))) 
print(summary(as.numeric(sigt(forecast_fiaparch))))


# 11 - VaR AND EXPECTED SHORTFALL #############################################

### measure_risk uses the xi and nu parameters estimated within the model
### and includes the forecasted conditional mean (eq. 3.22 and 3.24 of the thesis).
risk_garch    <- measure_risk(forecast_garch,    level = c(0.95, 0.975, 0.99)) 
risk_aparch   <- measure_risk(forecast_aparch,   level = c(0.95, 0.975, 0.99)) 
risk_figarch  <- measure_risk(forecast_figarch,  level = c(0.95, 0.975, 0.99)) 
risk_fiaparch <- measure_risk(forecast_fiaparch, level = c(0.95, 0.975, 0.99))

plot(risk_fiaparch, which = 0.95, xlab = "Year") 
plot(risk_fiaparch, which = 0.975, xlab = "Year") 
plot(risk_fiaparch, which = 0.99, xlab = "Year")


# 12 - BACKTESTING ############################################################

### Unconditional coverage (Kupiec 1995), independence
### and conditional coverage (Christoffersen 1998).
backtest_suite(risk_garch)
backtest_suite(risk_aparch)
backtest_suite(risk_figarch)
backtest_suite(risk_fiaparch)
