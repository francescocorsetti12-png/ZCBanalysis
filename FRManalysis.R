library(xts)              # gestione dati temporali
library(qrmtools)         # strumenti per quantitative risk management
library(qrmdata)          # dataset finanziari di esempio
library(rugarch)          # modelli GARCH (non usato in questa parte)
library(PerformanceAnalytics) # funzioni per analisi performance finanziaria
library(quantmod)         # download dati finanziari e analisi


###EX1

#----pointA
data(ZCB_USD)
ZCBexcerpt <- ZCB_USD['2011-08-08/2011-12-30']
yields <- as.matrix(ZCBexcerpt)   
y5=as.numeric(yields[,5])
y10=as.numeric(yields[,10])
dates <- time(ZCBexcerpt)    
maturities <- (1:ncol(yields)) * 1 
maturities 
#Nelson siegel SVENNSON function
nss_yield <- function(tau, beta0, beta1, beta2, beta3, lambda1, lambda2) {
  term1 <- (1 - exp(-lambda1 * tau)) / (lambda1 * tau)
  term2 <- term1 - exp(-lambda1 * tau)
  term3_1 = (1 - exp(-lambda2 * tau)) / (lambda2 * tau)
  term3= term3_1 - exp(-lambda2 * tau)
  beta0 + beta1 * term1 + beta2 * term2 + beta3*term3
}
# Function to adapt NS parameters to observed yields
fit_nss <- function(yields_t, tau) {
  start_vals <- list(beta0 = mean(yields_t), beta1 = 1, beta2 = -1, beta3=1,lambda1=0.5, lambda2 = 0.5) # valori iniziali per fitting
  fit <- nlsLM(yields_t ~ nss_yield(tau, beta0, beta1, beta2, beta3, lambda1, lambda2),
               start = start_vals, control = nls.lm.control(maxiter = 500))
  coef(fit)  
}

fits <- t(apply(yields, 1, fit_nss, tau = maturities))
colnames(fits) <- c("beta0", "beta1", "beta2", 'beta3', 'lambda1', "lambda2")
head(fits) 

###poinB

# Grafico evoluzione temporale dei parametri NS stimati (beta0, beta1, beta2, lambda)
par(mfrow = c(2, 3))
for (i in 1:6) {
  plot(dates, fits[, i], type = "l", main = colnames(fits)[i],
       xlab = "Date", ylab = colnames(fits)[i])
}



par(mfrow = c(1, 1))
beta <- fits[1,]
fitted_curve <- nss_yield(maturities, beta[1], beta[2], beta[3], beta[4],beta[5],beta[6])
plot(maturities, yields[1, ], type = "p", main = as.character(dates[1]),
     ylab = "Yield", xlab = "Maturity", pch = 19)
lines(maturities, fitted_curve, col = "red", lwd = 2)
legend("bottomright", legend = c("Actual", "Fitted"), col = c("black", "red"),
       pch = c(19, NA), lty = c(NA, 1))


###POINTC
par(mfrow = c(1,1))
# Ora fissiamo lambda a un valore costante per un fitting più semplice (non lineare)
lambda_fixed1 <- 2
lambda_fixed2 <- 1.5

nss_yield_fixed <- function(tau, beta0, beta1, beta2, beta3) {
  term1 <- (1 - exp(-lambda_fixed1 * tau)) / (lambda_fixed1 * tau)
  term2 <- term1 - exp(-lambda_fixed1 * tau)
  term3_1 = (1 - exp(-lambda_fixed2 * tau)) / (lambda_fixed2 * tau)
  term3= term3_1 - exp(-lambda_fixed2 * tau)
  beta0 + beta1 * term1 + beta2 * term2 + beta3* term3
}

# Fitting con lambda fisso e parametri beta0, beta1, beta2 da stimare
fit_nss_fixed <- function(yields_t, tau) {
  start_vals <- list(beta0 = mean(yields_t), beta1 = -1, beta2 = 1, beta3=1)
  fit <- nlsLM(yields_t ~ nss_yield_fixed(tau, beta0, beta1, beta2, beta3),
               start = start_vals,
               control = nls.lm.control(maxiter = 500))
  coef(fit)
}

fits_fixed <- t(apply(yields, 1, fit_nss_fixed, tau = maturities))
colnames(fits_fixed) <- c("beta0", "beta1", "beta2", 'beta3')

# Grafico confronto tra rendimenti osservati e curva NS con lambda fisso per la prima data
i <- 1
beta <- fits_fixed[i, ]
fitted_curve <- nss_yield_fixed(maturities, beta[1], beta[2], beta[3], beta[4])
plot(maturities, yields[i, ], type = "p", main = as.character(dates[i]),
     ylab = "Yield", xlab = "Maturity", pch = 19)
lines(maturities, fitted_curve, col = "blue", lwd = 2)
legend("bottomright", legend = c("Actual", "Fitted (λ1=2, λ2=1.5)"), col = c("black", "blue"),
       pch = c(19, NA), lty = c(NA, 1))




####point d
# PARAMETERS
mu <- -0.065
sd <- 0.05
window <- 20
n_forecast <- 30

# Forecast
set.seed(1)
betas_forecast <- matrix(NA, nrow = n_forecast, ncol = 4)
colnames(betas_forecast) <- colnames(fits_fixed)

for (i in 1:n_forecast) {
  for (j in 1:4) {
    beta_series <- tail(fits_fixed[, j], window)
    mean_val <- mean(beta_series)
    noise <- rnorm(1, mean = mu, sd = sd)
    betas_forecast[i, j] <- mean_val + noise
  }
}

head(betas_forecast)

subset_data <- na.omit(ZCB_USD["2012-01-01/2012-02-14"])



###pointE
lambda1=2
lambda2=1.5
# NSS FUNCTION ADJUSTED
nss_yield <- function(tau, beta, lambda1, lambda2) {
  b0 <- beta[1]; b1 <- beta[2]; b2 <- beta[3]; b3 <- beta[4]
  term1 <- (1 - exp(-lambda1 * tau)) / (lambda1 * tau)
  term2 <- term1 - exp(-lambda1 * tau)
  term3 <- ((1 - exp(-lambda2 * tau)) / (lambda2 * tau)) - exp(-lambda2 * tau)
  y <- b0 + b1 * term1 + b2 * term2 + b3 * term3
  return(y)
}

# INITIAL VALUE (t = 0): 2011-12-30
beta_0 <- tail(fits_fixed, 1)
P_0_5 <- exp(-5 * nss_yield(5, beta_0, lambda_fixed1, lambda_fixed2))
P_0_10 <- exp(-10 * nss_yield(10, beta_0, lambda_fixed1, lambda_fixed2))

# FORECAST VALUE
PnLt <- numeric(n_forecast)
for (t in 1:n_forecast) {
  beta_t <- betas_forecast[t, ]
  P_t_5 <- exp(-5 * nss_yield(5, beta_t, lambda1, lambda2))
  P_t_10 <- exp(-10 * nss_yield(10, beta_t, lambda1, lambda2))
  
  PnLt[t] <- (P_t_5 + P_t_10) - (P_0_5 + P_0_10)
}

# Plot
plot(1:n_forecast, PnLt, type = "l", col = "blue", lwd = 2,
     xlab = "Days", ylab = " simulated PnL", main = expression(P[n] * L[t]))
abline(h = 0, lty = 2)



####POINT F

# REAL PnL
PnLt_real <- numeric(n_forecast)
ZCBexcerpt2 <- ZCB_USD['2012-01-01/2012-02-14']
yields2 <- as.matrix(ZCBexcerpt2)   
y5=as.numeric(yields2[,5])
y10=as.numeric(yields2[,10])

y5[1]

for (t in 1:n_forecast) {
  P_t_5 <- exp(-5 * y5[t])
  P_t_10 <- exp(-10 * y10[t])
  PnLt_real[t] <- (P_t_5 + P_t_10) - (P_0_5 + P_0_10)
}

PnLt_real

alpha <- 0.9

###POINTG

# VaR 
VaR90 <- quantile(PnLt, probs = 1 - alpha)

# Plot 
plot(PnLt, type = "l", col = "blue", lwd = 2, ylim = range(c(PnLt, PnLt_real)),
     ylab = "PnL", xlab = "Giorni", main = "Simulated vs Realized PnL with VaR")
lines(PnLt_real, col = "red", lwd = 2)
abline(h = VaR90, col = "darkgreen", lty = 2, lwd = 2)
legend("bottomleft", legend = c("Simulated PnL Simulato", "Real PnL", "VaR 10%"),
       col = c("blue", "red", "darkgreen"), lty = c(1, 1, 2), lwd = 2)


#POINT H 
X=PnLt_real
alpha=0.9
T <- length(X)
# VaR con modello RiskMetrics (EWMA volatility estimator)
lambda <- 0.94 
X2 <- X^2
sigma2 <- matrix(data = X2[[1]], nrow = T, ncol = 1)
for (i in 2:T) {
  sigma2[i] <- lambda * sigma2[i - 1] + (1 - lambda) * X2[i - 1]
}
# deviazione standard condizionale
sigma <- sqrt(sigma2)
# Livello di confidenza per VaR (99%)
alpha <- 0.9
# Calcolo VaR con distribuzione normale standard (Student t con df = Inf)
VaR.RM <- VaR_t(alpha, scale = sigma, df = Inf)

VaR.RM <- VaR_t(alpha, scale = sigma, df = Inf)
beta <- 1 - alpha  
# conditional and unconditional coverage
VaRTest(alpha, X, -VaR.RM, conf.level = 0.95)
expected_exceed <- floor(T* beta)
ind <- 1 * (X < -VaR.RM)

