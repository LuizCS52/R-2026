
datatest <- read.csv("serieirregular.csv", sep = ",")
Interpolação_ARIMA <- function(dados) {
  library(forecast)
  tempototal <- seq(dados$T[1], dados$T[length(dados$T)], by = 1)
  serie_interp <- merge(data.frame(T = tempototal), dados, by = "T", all.x = TRUE)
  print(serie_interp)
  for (i in tempototal[1]: (tempototal[length(tempototal)] - 1)) {
    if(is.na(serie_interp$x[i])) {
      serietemp <- serie_interp$x[1:(i -1)]
      mod <- auto.arima(serietemp)
      prev <- forecast(mod, h = 1)
      serie_interp$x[i] <- as.numeric(prev$mean)
    }
  }
  modf <- auto.arima(serie_interp$x)
  nar <- arimaorder(modf)
  auto.arima(serie_interp$x)
  return(list(p = nar["p"], mod = modf, serie_interp <- serie_interp))
}
Arima_fill(datatest)