library(zoo)
library(forecast)
set.seed(123)

n <- 2000
serie <- arima.sim(model = list(ar = c(0.6, 0.3)), n = n)
faltantes <- sample(11:n, 300)
serie_na <- serie
serie_na[faltantes] <- NA
dados_saida <- data.frame(
  T = 1:length(serie_na),
  x = as.numeric(serie_na)
)
dados <- dados_saida 
dados_iAR <- na.omit(dados)
names(dados)
source("algoritmonovo.R")
lista <- interpolação_ARIMA(dados)
print(lista$mod)
estimadores <- EM_est(dados,0,2, ar = c(0.5795, 0.3377))
y <- estimadores$y
Phi <- estimadores$Phi
A <- estimadores$A
Q <- estimadores$Q
R <- estimadores$R
x_0 <- estimadores$x_0
P_0 <- estimadores$P_0
val <- Algoritmo_em(y, Phi, A, Q, R, x_0, P_0, tol = 1e-05 , iteraçoes = 4000)
val <- auto_EM(dados, ar = c(0.5795, 0.3377))
print(val$Phi)
yts <- as.ts(dados$x)
m_interp <- arima(serie,
                  order = c(2,0,0),
                  fixed = c(0.5795, 0.3377, 0),
                  transform.pars = FALSE)

m_em <- arima(serie,
              order = c(2,0,0),
              fixed = c(0.6071814, 0.2853086, 0),
              transform.pars = FALSE)

m_interp$loglik
m_em$loglik
AIC(m_interp)
AIC(m_em)

BIC(m_interp)
BIC(m_em)
Box.test(m_interp$residuals, lag = 10, type = "Ljung-Box")
Box.test(m_em$residuals, lag = 10, type = "Ljung-Box")

