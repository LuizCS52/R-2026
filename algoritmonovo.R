suavizar <- function(kf_res, Phi) {
  x_filt <- as.matrix(kf_res$x_filt)
  n <- ncol(x_filt)
  p <- nrow(x_filt)
  x_s <- matrix(0, p, n)
  Ps_t1 <- array(0, dim=c(p, p, n))
  Ps_t1t2  <- array(0, dim=c(p, p, n))
  x_s[, n] <- x_filt[, n]
  Ps_t1[,, n] <- kf_res$P_filt[,, n]
  Ps_t1t2[,, n] <- kf_res$P_filt[,, n] %*% solve(kf_res$P_pred[,, n]) %*% Phi %*% kf_res$P_filt[,, n-1]
  for (t in (n-1):1) {
    J_t <- kf_res$P_filt[,, t] %*% t(Phi) %*% solve(kf_res$P_pred[,, t+1])
    x_s[, t] <- kf_res$x_filt[, t] + J_t %*% (x_s[, t+1] - kf_res$x_pred[, t+1])
    Ps_t1[,, t] <- kf_res$P_filt[,, t] + J_t %*% (Ps_t1[,, t+1] - kf_res$P_pred[,, t+1]) %*% t(J_t)
    if(t>= 2) {
      J_t2 <- kf_res$P_filt[,, t-1] %*% t(Phi) %*% solve(kf_res$P_pred[,, t])
      Ps_t1t2[,, t] <- kf_res$P_filt[,, t] %*% t(J_t2) + J_t %*% (Ps_t1t2[,, t+1] - Phi %*% kf_res$P_filt[,, t]) %*% t(J_t2)
    }}
  dados_smooth <- list(x_s=x_s, Ps_t1=Ps_t1, Ps_t1t2=Ps_t1t2)
  return(dados_smooth)
}
EM_est <- function(dados, print = 0, p, ar = TRUE) {
  library(zoo)
  y <- matrix(dados$x, nrow = 1)
  serie_interp <- na.approx(dados$x)
  q <- nrow(y)
  if(isTRUE(ar)) {
  ar_est <- ar(serie_interp, method = "yw", order.max = p)
  Phi_est <- ar_est$ar 
  var_resid <- var(ar_est$resid, na.rm = TRUE) }
  else { 
    Phi_est <- ar
    var_resid <- var(diff(serie_interp), na.rm = TRUE)
  }
  p <- length(Phi_est)
  Phi <- matrix(0, p, p)
  Phi[1, ] <- Phi_est
  if(p > 1) {
  Phi[2:p, 1:(p-1)] <- diag(p-1) }
  A <- matrix(0, q, p) 
  A[1, 1] <- 1
  x_0 <- matrix(0, nrow = p, ncol = 1)
  x_0[1, 1] <- y[1, 1]
  P_0 <- diag(1, p)
  Q <- matrix(0, p, p)
  Q[1,1] <- var_resid
  R <- diag(0.1 , q)
  return(list(y = y,Phi = Phi,A = A,Q = Q,R = R,x_0 = x_0,P_0 = P_0))
}
interpolação_ARIMA <- function(dados) {
  library(forecast)
  tempototal <- seq(dados$T[1], dados$T[length(dados$T)], by = 1)
  serie_interp <- merge(data.frame(T = tempototal), dados, by = "T", all.x = TRUE)
  for (i in tempototal[1]: (tempototal[length(tempototal)] - 1)) {
    if(is.na(serie_interp$x[i])) {
      serietemp <- serie_interp$x[1:(i -1)]
      mod <- auto.arima(serietemp)
      prev <- forecast::forecast(mod, h = 1)
      serie_interp$x[i] <- as.numeric(prev$mean)
    }
  }
  modf <- auto.arima(serie_interp$x)
  nar <- arimaorder(modf)
  auto.arima(serie_interp$x)
  return(list(p = nar["p"], mod = modf, serie_interp = serie_interp$x))
}

remocao_1 <- function(dados, qntd = 15, min_0 = 11) {
  N <- length(dados$x)
  qntd <- round( (qntd / 100) * N)
  NAs <- sample(min_0:N, qntd)
  dados_NA <- dados
  dados_NA$x[NAs] <- NA
  dados_esp <- na.omit(dados_NA)
  return(list(dados_na = dados_NA, dados_esp = dados_esp, qntd = qntd)) }
remocao_2 <- function(dados, qntd, max) {
    soma <-0
    dados_na <- dados
    N <- length(dados$x)
    qntd <- round( (qntd / 100) * N) 
    while(soma < qntd) {
      if(qntd - soma <= max) {
        qntd_2 <- qntd - soma
      }
      else{
        qntd_2 <- sample(1:max, 1)
      }
    ponto <- N - qntd_2 + 1
    if (ponto < 1) {
      stop()
    }
    t_0 <- sample(1:ponto, 1)
    t_1<- t_0 + qntd_2- 1
    dados_na$x[t_0:t_1] <- NA
    soma <- soma + qntd_2 }
    qntd <- sum(is.na(dados_na$x))
    dados_esp <- na.omit(dados_na)
    return(list(dados_na = dados_na, qntd = qntd, dados_esp = dados_esp))
    }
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
Crit <- function(vero, dados_esp){
  N <- length(dados_esp$T)
  aka <- - 2 * vero + 2
  baye <- -2 * vero + log(N)
  cat("AIC:", aka, "BIC:", baye)
}
algoritmo_EM <- function(y, Phi, A, Q, R, x_0, P_0, tol = 1e-5, iteraçoes = 500) {
  library(FKF)
  p <- nrow(Phi)
  n <- ncol(y)
  q <- nrow(y)
  it <- 0
  logvero_0 <- 0
  logvero_1 <- 0
  R_0 <- R
  for(it in 1:iteraçoes){
    logvero_1 <- 0
    kf_res <- filtro2(y, Phi, A, Q, R, x_0, P_0) 
    dados_smooth <- suavizar(kf_res, Phi)
    Zt_sup <- A
    x_s <- dados_smooth$x_s
    p <- nrow(x_s)
    n <- ncol(x_s)
    Ps_t1 <- dados_smooth$Ps_t1
    Ps_t1t2 <- dados_smooth$Ps_t1t2
    P_pred <- kf_res$P_pred
    x_pred <- kf_res$x_pred
    S_00 <- 0
    S_10 <- 0
    S_11 <- 0
    for(t in 2:n) {
      S_00 <- S_00 + (Ps_t1[,, t-1] + x_s[, t-1] %*% t(x_s[, t-1]))
      S_10 <- S_10 + (Ps_t1t2[,, t] + x_s[, t] %*% t(x_s[, t-1])) 
    }
    for (t in 1:n) {
      S_11 <- S_11 + (Ps_t1[,, t] + x_s[, t] %*% t(x_s[, t]))
    }
    eps <- 1e-8
    S_00 <- (S_00 + t(S_00)) / 2
    S_00inv <- solve(S_00 + eps * diag(nrow(S_00)))
    Phi_sup <- S_10 %*% S_00inv
    Q_sup <- (1/n) * (S_11 - S_10 %*% S_00inv %*% t(S_10))
    Q <- matrix(0, p, p)
    Q[1, 1] <- Q_sup[1, 1]
    Phi <- matrix(0, p, p)
    Phi[1, ] <- Phi_sup[1, ]
    if(p > 1) {
      Phi[2:p, 1:(p-1)] <- diag(p-1)
    }
    
    Soma <- matrix(0, q, q)
    for (t in 1:n) {
      obs <- !is.na(y[, t]) 
      mis <- is.na(y[, t])  
      if(all(mis)) {
        Soma <- Soma + R_0
      } else if (all(obs)) {
        erro <- matrix(y[, t], ncol = 1) - Zt_sup %*% matrix(x_s[, t], ncol = 1)
        Soma <- Soma + erro %*% t(erro) + Zt_sup %*% Ps_t1[,, t] %*% t(Zt_sup)
      } else {
        Ct <- matrix(0, q, q)
        y_obs <- matrix(y[obs, t], ncol = 1)
        Z_obs <- Zt_sup[obs, , drop = FALSE]
        erro_obs <- y_obs - Z_obs %*% matrix(x_s[, t], ncol = 1)
        Ct[obs, obs] <- erro_obs %*% t(erro_obs) + Z_obs %*% Ps_t1[,, t] %*% t(Z_obs)
        Ct[mis, mis] <- R_0[mis, mis]
        Soma <- Soma + Ct
      }
    }
    R_1 <- (1/n) * Soma
    R_0 <- R_1
    R <- R_1
    for (t in 1:n) {
      obs <- !is.na(y[, t])
      if (any(obs)) { 
        y_obs <- matrix(y[obs, t], ncol = 1)
        Z_obs <- Zt_sup[obs, , drop = FALSE]
        R_obs <- R[obs, obs, drop = FALSE]
        RS <- y_obs - Z_obs %*% matrix(x_pred[, t], ncol = 1)
        MA <- Z_obs %*% P_pred[,,t] %*% t(Z_obs) + R_obs
        logvero_1 <- logvero_1 - (0.5) * as.numeric(log(det(MA))) - (0.5) * as.numeric(t(RS) %*% solve(MA) %*% RS)
      }
    }
    if(logvero_0 == 0) {
      logvero_0 <- logvero_1
    }
    else {
      diff_mv <- abs((logvero_1 - logvero_0) / logvero_1)
      logvero_0 <- logvero_1
      if (diff_mv < tol) {
        return(list(Phi = Phi, Q = Q, R = R, estados = x_s, loglik = logvero_1))
      }
    }
  }
  return(list(Phi = Phi, Q = Q, R = R, estados = x_s, loglik = logvero_1))
}
auto_EM <- function(dados, ar = TRUE, p = 3) {
  if(isTRUE(ar)) { 
    estimadores <- EM_est(dados, 0, p)
  }
  else {
    p <- length(ar)
    estimadores <- EM_est(dados, 0, p, ar)
  }
  y <- estimadores$y
  Phi <- estimadores$Phi
  A <- estimadores$A
  Q <- estimadores$Q
  R <- estimadores$R
  x_0 <- estimadores$x_0
  P_0 <- estimadores$P_0
  return(algoritmo_EM(y, Phi, A, Q, R, x_0, P_0, iteraçoes = 5000))
}
filtro2 <- function(y, Phi, A, Q, R, x_0, P_0) {
  library(FKF)
  yt <- as.matrix(y)
  p <- nrow(Phi)
  n <- ncol(yt)
  q <- nrow(yt)
  dt <- matrix(0, p, n)
  ct <- matrix(0, q, n)
  Tt <- array(Phi, dim = c(p, p, n))
  Zt <- array(A, dim = c(q, p, n))
  HHt <- array(Q, dim = c(p, p, n))
  GGt <- array(R, dim = c(q, q, n))
  for (t in 1:n) {
    nas <- is.na(yt[, t])
    if (any(nas)) {
      yt[nas, t] <- 0                
      Zt[nas, , t] <- 0              
      GGt[nas, !nas, t] <- 0
      GGt[!nas, nas, t] <- 0         
    }
  }
  storage.mode(yt) <- "double"
  storage.mode(dt)  <- "double"
  storage.mode(ct)  <- "double"
  storage.mode(Tt)  <- "double"
  storage.mode(Zt)  <- "double"
  storage.mode(HHt) <- "double"
  storage.mode(GGt) <- "double"
  storage.mode(x_0) <- "double"
  storage.mode(P_0) <- "double"
  res <- fkf(a0 = as.numeric(x_0), P0 = P_0, dt = dt, ct = ct, 
             Tt = Tt, Zt = Zt, HHt = HHt, GGt = GGt, yt = yt)
  kf_res <- list(x_pred = res$at, x_filt = res$att, P_pred = res$Pt, P_filt = res$Ptt)
  return(kf_res)
}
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
Erro_medio <- function(X_imput, X_real, dados) {
  erro <- sum((X_imput - X_real)^2)
  qntdnas <- which(is.na(dados$x))
  erro <- erro / (length(qntdnas))
  return(erro)
}
auto_PEM <- function(dados){
  phi <- auto_EM2(dados, p = 1)
  phi <- phi$Phi
  phi <- as.numeric(phi[1])
  return(Algoritmo_PEM(dados, phi))
}
facilitapanois_IMA <- function(dados_esp, dados_full) {
  theta <- IMApar(dados_esp)
  listaima <- ima_loglik_2(theta, dados_full)
  residuos_pad <- listaima$erros
  cat("Série completa: \n loglik ", listaima$logex, "\n p-valor:", Box.test(residuos_pad, lag = 2, type = "Ljung-Box", fitdf = 0)$p.value, ". \n")
  Crit(listaima$logex, dados_full)
  listaima <- ima_loglik_2(theta, dados_esp)
  residuos_pad <- listaima$erros
  cat("\n Série irregular: \n loglik ", listaima$logex, "\n p-valor:", Box.test(residuos_pad, lag = 2, type = "Ljung-Box", fitdf = 0)$p.value, "\n")
  Crit(listaima$logex, dados_esp)
}
facilita_EM <- function(dados, serie) {
  listaEM <- auto_EM2(dados, p = 7)
  Phi <- listaEM$Phi[1,]
  m_em <- arima(serie,
                order = c(length(Phi),0,0),
                fixed = c(Phi, NA),
                transform.pars = FALSE)
  cat("Série completa: \n loglik ", m_em$loglik, "\n p-valor:", Box.test(m_em$residuals, lag = 2, type = "Ljung-Box", fitdf = 0)$p.value,
      "\n AIC e BIC", AIC(m_em), BIC(m_em)) 
  m_em <- arima(dados$x,
                order = c(length(Phi),0,0),
                fixed = c(Phi, NA),
                transform.pars = FALSE)
  cat("\n Série irregular: \n loglik ", m_em$loglik, "\n p-valor:", Box.test(m_em$residuals, lag = 2, type = "Ljung-Box", fitdf = 0)$p.value,
      "\n AIC e BIC", AIC(m_em), BIC(m_em)) 
  return(list(EMloglik = m_em$loglik, dpEM = m_em$sigma2))
}
diff_na <- function(dados_esp) {
  t <- diff(dados_esp$T)
  x <- diff(dados_esp$x) / t
  T <- 1:length(x)
  for (i in 2:length(x)) {
    T[i] <- T[i-1] + t[i]
  }
  dados_diff_esp <- data.frame(x,T)
  T <- as.numeric(max(dados_esp$T) - min(dados_esp$T))
  T <- 1:T
  T <- data.frame(T)
  dados_diff <- merge(T, dados_diff_esp, by = "T", all.x = TRUE)
  return(list(dados_diff = dados_diff, dados_diff_esp = dados_diff_esp))
} 
facilita_EM2 <- function(dados) {
  listaEM <- auto_EM2(dados, p = 7)
  Phi <- listaEM$Phi[1,]
  m_em <- arima(dados$x,
                order = c(length(Phi),0,0),
                fixed = c(Phi, NA),
                transform.pars = FALSE)
  return(list(EMloglik = m_em$loglik, dpEM = m_em$sigma2, modEM = m_em))
}