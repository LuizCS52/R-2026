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
  return(list(q_N = q_N, residuos = res, residuos_pad = res_pad, loglik = loglik, var = sigma))
}