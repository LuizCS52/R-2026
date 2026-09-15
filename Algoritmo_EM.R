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
    kf_res <- filtro(y, Phi, A, Q, R, x_0, P_0) 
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

filtro <- function(y, Phi, A, Q, R, x_0, P_0) {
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
  res <- fkf(a0 = as.numeric(x_0), P0 = P_0, dt = dt, ct = ct, Tt = Tt, Zt = Zt, HHt = HHt, GGt = GGt, yt = yt)
  kf_res <- list(x_pred = res$at, x_filt = res$att, P_pred = res$Pt, P_filt = res$Ptt)
  return(kf_res)
}