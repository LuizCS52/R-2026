IMA_est <- function(dados) {
  theta <- optimise(IMA_qn, c(0.001, 0.999), dados)
  return(theta$minimum)
}
IMA_qn <- function(theta, dados) {
  N <- length(dados$x)
  dt <- diff(dados$T)
  c_n <- numeric(N)
  est <- numeric(N)
  c_n[1] <- 1 + theta^2
  est[1] <- 0
  for (n in 1:(N - 1)) {
    c_n[n+1] <- 1 + theta^2 - (theta^(2 * dt[n])) / c_n[n]
    est[n+1] <- (theta^dt[n] / c_n[n]) * (dados$x[n] - est[n])
  }
  res <- ((dados$x - est)^2) / c_n
  sigma <- mean(res)
  q_N <- log(sigma) + mean(log(c_n[1:N]))
  return(q_N)
}
ima_loglik <- function(theta, dados) {
  N <- length(dados$x)
  dt <- diff(dados$T)
  c_n <- numeric(N)
  est <- numeric(N)
  c_n[1] <- 1 + theta^2
  est[1] <- 0
  for (n in 1:(N - 1)) {
    c_n[n+1] <- 1 + theta^2 - (theta^(2 * dt[n])) / c_n[n]
    est[n+1] <- (theta^dt[n] / c_n[n]) * (dados$x[n] - est[n])
  }
  res <- ((dados$x - est)^2) / c_n
  sigma <- mean(res)
  q_N <- log(sigma) + mean(log(c_n[1:N]))
  loglik<- -(N/2) * log(2 * pi) - (N/2) * q_N - N/2
  res_pad <- (dados$x - est) / sqrt(c_n)
  res <- dados$x - est
  return(loglik)
}
IMA_info <- function(theta, dados) {
  N <- length(dados$x)
  dt <- diff(dados$T)
  c_n <- numeric(N)
  est <- numeric(N)
  c_n[1] <- 1 + theta^2
  est[1] <- 0
  for (n in 1:(N - 1)) {
    c_n[n+1] <- 1 + theta^2 - (theta^(2 * dt[n])) / c_n[n]
    est[n+1] <- (theta^dt[n] / c_n[n]) * (dados$x[n] - est[n])
  }
  res <- ((dados$x - est)^2) / c_n
  sigma <- mean(res)
  q_N <- log(sigma) + mean(log(c_n[1:N]))
  loglik<- -(N/2) * log(2 * pi) - (N/2) * q_N - N/2
  res_pad <- (dados$x - est) / sqrt(c_n)
  res <- dados$x - est
  return(list(q_N = q_N, residuos = res, residuos_pad = res_pad, loglik = loglik, var = sigma, fit = est, series = dados$x, times = dados$T, c_n = c_n[N]))
}
IMA_sim <- function(t, na, na_min, na_max, theta) {
  T <- 1:t
  nas <- sample(na_min:na_max, na)
  T[nas] <- NA
  T <- na.omit(T)
  dt <- diff(T)
  n <-length(T)
  X <- numeric(n)
  alpha <- numeric(n)
  c_n <- numeric(n)
  c_n[1] <- 1
  alpha[1] <- 0
  erro_1 <- rnorm(1)
  X[1] <- erro_1
  erro_0 <- erro_1
  for (i in 2:n) {
    erro_0 <- erro_1
    erro_1 <- rnorm(1)
    c_n[i] <- 1 + theta^(2 * dt[i-1]) - (theta^(2 * dt[i-1])) / c_n[i - 1]
    alpha[i] <- (theta^dt[i-1] / c_n[i - 1]) * erro_0
    X[i] <- alpha[i] + erro_1
  }
  x <- X
  dados_esp <- data.frame(T,x)
  T <- 1:t
  T <- data.frame(T)
  dados <- merge(T, dados_esp, by = "T", all.x = TRUE)
  return(list(dados = dados, dados_esp = dados_esp))
}
IMA <- function(dados_esp, theta = NULL) {
  if(is.null(theta)) {
    theta <- IMA_est(dados_esp)
  }
  info <- IMA_info(theta, dados_esp)
  mod <- list(coef = theta, sigma2 = info$var, loglik = info$loglik, residuals = info$residuos, data = dados_esp, 
              aic = Crit2(info$loglik, dados_esp)$aic, bic = Crit2(info$loglik, dados_esp)$bic, 
              series = info$series,fitted = info$fit, c_n = info$c_n, times = info$times, call = match.call() )
  class(mod) <- "IMA"
  return(mod)
}
summary.IMA <- function(mod, ...) {
  cat("coef =", mod$coef, "\n")
  cat("loglik =", mod$loglik, "\n")
  cat("sigma2 =", mod$sigma2, "\n")
  cat("Ljung-Box p-value =", Box.test(mod$residuals, type = "Ljung-Box", fitdf = 0)$p.value, "\n")
  cat("AIC =", mod$aic, "\n")
  cat("BIC =", mod$bic, "\n")
}
IMA_forecast <- function(mod, h) {
  est <- mod$fitted
  x <- mod$series
  n <- length(x)
  T <- mod$times
  c_n <- as.numeric(h)
  c_n[1] <- mod$c_n
  theta <- mod$coef
  for(i in 1:h) {
    T <- append(T, i + n)
    if(i == 1){
    prev <- (theta / c_n[i]) * (x[n] - est[n])
    }
    else {
      
    }
    c_n[i + 1] <- 1 + (theta^2) - (theta^2) / c_n[i]
    est <- append(est, prev)
  }
  serie <- data.frame(T,x)
  return(serie)
}
  loglik<- -(N/2) * log(2 * pi) - (N/2) * q_N - N/2
  res_pad <- (dados$x - est) / sqrt(c_n)
  res <- dados$x - est
  return(list(q_N = q_N, residuos = res, residuos_pad = res_pad, loglik = loglik, var = sigma))
}
