PE <- function(X, X_m, mu, phi, N, M) {
  X_est <- X
  seq_pos <- which(diff(X_m) > 1)
  seq_0 <- c(1, seq_pos + 1)
  seq_f  <- c(seq_pos, length(X_m))
  for (i in 1:length(seq_0)) {
    ini <- X_m[seq_0[i]]
    fim <- X_m[seq_f[i]]
    M <- fim - ini + 1
    if (ini > 1) {
      X_s_1 <- X[ini - 1]}
    else { 
      X_s_1 <- mu }
    if (fim < N) {
      X_s_M  <- X[fim + 1]}
    else {
      X_s_M <- mu }
    j <- 1:M
    sup_den <- 1 - phi^(2 * (M + 1))
    sup_1 <- (phi^j - phi^(2 * M + 2 - j)) / sup_den
    sup_2 <- (phi^(M + 1 - j) - phi^(M + 1 + j)) / sup_den
    X_est[ini:fim] <- mu + sup_1 * (X_s_1 - mu) + sup_2 * (X_s_M - mu)
  }
  return(X_est)
}

Algoritmo_PEM <- function(dados, phi, tol = 1e-5, iteracoes = 500) {
  X <- dados$x
  N <- length(X)
  X_m <- which(is.na(X))
  X_obs <- which(!is.na(X))
  M <- length(X_m)
  pi_ <- M / N 
  mu <- mean(X[X_obs])
  X_est <- X
  X_est[X_m] <- mu
  for (i in 1:iteracoes) {
    phi_0 <- phi
    X_0 <- X_est
    X_est <- PE(X_est, X_m, mu, phi, N, M)
    mu <- mean(X_est)
    X_sup <- X_est - mu
    phi <- sum(X_sup[2:N] * X_sup[1:(N - 1)]) / sum(X_sup^2)
    df_phi <- abs(phi - phi_0)
    df_x <- max(abs(X_est[X_m] - X_0[X_m]))
    
    if (i > 2 && df_phi < tol && df_x < tol) {
      break
    }
  }
  phi_est <- phi / (1 - pi_ * ((1 - phi^2) / (1 + phi^2)))
  g <- phi_est / (1 + phi_est^2)
  b <- min(1.0, phi / ((1 + phi^2) * g))
  X_est[X_m] <- mu + b * (X_est[X_m] - mu)
  vari <- sum((X_est[2:N] - mu)^2) / (N - 3 - M)
  mod <- auto.arima(X_est)
  return(list(X_est = X_est, phi = phi_est, var = vari, i = i, mod = mod))
}


auto_PEM <- function(dados){
  phi <- auto_EM2(dados, p = 1)
  phi <- phi$Phi
  phi <- as.numeric(phi[1])
  return(Algoritmo_PEM(dados, phi))
}
  