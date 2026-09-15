library(zoo)
library(iAR)
library(imputeTS)
serie <- read.csv("Manchas_NA.csv", sep = ",")
source("algoritmonovo.R")
x <- serie$x
T <- serie$X
serie <- data.frame(x,T)
dados_esp <- na.omit(serie)
teste <- t.test(dados_esp)
if(teste$p.value < 0.05) {
  dados_esp$x <- (dados_esp$x - mean(dados_esp$x))
}
serie_iar <- iAR(series = dados_esp$x, times = dados_esp$T, family = "norm")
iarkalman <- kalman(serie_iar)
fitkalman <- fit(iarkalman)
print(fitkalman)
res <- dados_esp$x - fitkalman@fitted_values
Box.test(res, lag = 2, type = "Ljung-Box", fitdf = 0)

Crit(-679, dados_esp)

