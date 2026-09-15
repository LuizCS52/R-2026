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
Crit <- function(vero, dados_esp){
  N <- length(dados_esp$T)
  aka <- - 2 * vero + 2
  baye <- -2 * vero + log(N)
  cat("AIC:", aka, "BIC:", baye)
}
Erro_interp <- function(X_imput, X_real, dados) {
  erro <- sum((X_imput - X_real)^2)
  qntdnas <- which(is.na(dados$x))
  erro <- erro / (length(qntdnas))
  return(erro)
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