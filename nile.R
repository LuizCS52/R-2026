library(zoo)
library(forecast)
library(imputeTS)
serie <- read.csv("MANCHAS (2).csv", sep = ",")
source("algoritmonovo.R")
lista <- remocao_2(serie, qntd = 17, max = 10)
dados_full <- serie
serie <- as.ts(serie$x)
print(lista$qntd)
dados <- lista$dados_na
dados_esp <- lista$dados_esp
ggplot_na_distribution(dados$x)
acf(serie)

listadados <- diff_na(dados_esp)
dados <- listadados$dados_diff
dados_esp <- listadados$dados_diff_esp

write.csv(dados$x, "Manchas_NA.csv", quote = FALSE, sep =",")

IMA_est(dados_esp)
lista_IMA <- ima_loglik(0.4416054, dados_esp)
Box.test(lista_IMA$erros, lag = 2, type = "Ljung-Box", fitdf = 0)
print(lista_IMA$logex)
Crit(lista_IMA$logex, dados_esp)

facilita_EM(dados, serie)
listapem <- auto_PEM(dados)
pem_imput <- listapem$X_est
auto.arima(pem_imput)
listaarima <- interpolação_ARIMA(dados)
arima_imput <- listaarima$serie_interp
print(listaarima$mod)

ggplot_na_imputations(x_with_na = dados$x, x_with_imputations = pem_imput, x_with_truth = arima_imput)
Erro_medio(arima_imput, serie, dados)

m_interp <- arima(dados$x,
                  order = c(1,0,0),
                  fixed = c(0.5877, NA),
                  transform.pars = FALSE)

m_pem <- arima(dados$x,
              order = c(1,0,0),
              fixed = c(0.6307, NA),
              transform.pars = FALSE)
m_em <- arima(dados$x,
              order = c(1,0,0),
              fixed = c(0.6523669, NA),
              transform.pars = FALSE)
m_interp$loglik
m_pem$loglik
Box.test(m_interp$residuals, lag = 2, type = "Ljung-Box", fitdf = 0)$p.value
Box.test(m_pem$residuals, lag = 2, type = "Ljung-Box", fitdf = 0)$p.value
AIC(m_interp)
AIC(m_pem)
BIC(m_interp)
BIC(m_pem)

theta <- IMApar(dados_esp)
print(theta)
listaima <- ima_loglik_2(theta, dados_esp)
residuos_pad <- listaima$erros
print(listaima$logex)
Box.test(residuos_pad, lag = 2, type = "Ljung-Box", fitdf = 0)
Crit(-1259.896, dados_esp)
head(dados_esp)

library(iAR)
dados_iar <-iAR(times = dados_esp$T, series = dados_esp$x)
mod <- fit(dados_iar)
print(loglik(dados_iar))
res <- mod@series - mod@fitted_values 
Box.test(res, lag = 2, type = "Ljung-Box", fitdf = 0)
Crit(-2020, dados_esp)