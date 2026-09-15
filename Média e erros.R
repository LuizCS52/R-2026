media <- function(dados) {
  serie <- na.omit(dados$x)
  n <- length(serie)
  z_m <- sum(serie) / n 
  q <- sqrt(n)
  return(z_m)
}
Parametros <- function(dados) {
  y <- dados$x
  N <- length(y)
  h <- matrix(0, 1, N)
  h <- h[,]
  for(i in 1:N) {
    if (is.na(y[i])) {
      h[i] <- 0
    }
    else {
      h[i] <- 1
    }
  }
  n <- sum(h)
  z_m <- media(dados)
  return(list(n = n, h = h, N = N, z_m = z_m))
}
tau <- function(dados, h, z_m, v, N) {
  tau <- 0
  y <- dados$x
  for (t in (v + 1):N) {
    if (h[t] == 1 && h[t - v] == 1) {
      a <- (y[t] - z_m) * (y[t - v] - z_m)
      tau <- tau + a
    }
  }
  return(tau)
}

dados <- read.csv("serieteste.csv", sep = ",")
media(dados)
Parametros(dados)