library(zoo)
library(forecast)
library(imputeTS)
source("algoritmonovo.R")
library(iAR)
n <- 100
dppem <- 1:n
dppem_manual <- 1:n
pemloglik <- 1:n
pemloglik_manual <- 1:n
dparima <- 1:n
dparima_manual <- 1:n
arimaloglik <- 1:n
arimaloglik_manual <- 1:n
dpEM <- 1:n
dpEM_manual <- 1:n
EMloglik <- 1:n
EMloglik_manual <- 1:n
iarloglik <- 1:n
dpiar <- 1:n
for (i in 1:n) {
  
T <- 1:240
nas <- sample(10:240, 40)
T[nas] <- NA
t <- na.omit(T)
modelo <- iAR(coef = 0.6, times = t, family = "norm")
serie <- sim(modelo)
X <- serie@series

mod_iar <- iAR(series = X, times = t)
coef <- loglik(mod_iar)@coef
iarloglik[i] <- - loglik(mod_iar)@loglik
mod_iar <- iAR(series = X, times = t, coef = coef)
fit_iar <- fit(mod_iar)
fit_iar_val <- fit_iar@fitted_values
erros <- X - fit_iar_val
dpiar[i] <- var(erros)

T <- t
x <- X
dados_esp <- data.frame(T,x)
theta <- IMApar(dados_esp)
ima <- ima_loglik_2(theta, dados_esp)
dpima[i] <- var(ima$erros)
imaloglik[i] <- ima$logex

T <- 1:240
T <- data.frame(T)
dados <- merge(T, dados_esp, by = "T", all.x = TRUE)

listapem <- auto_PEM(dados)
pem <- auto.arima(listapem$X_est)
pemfit <- fitted(pem)
pemfit <- pemfit[!is.na(dados$x)]
erros <- X - pemfit
dppem_manual[i] <- var(erros)
pemloglik_manual[i] <- -0.5 * 200 * (log(2 * pi) + log(dppem_manual[i]) + 1)
pem <- Arima(dados$x, model = pem)
dppem[i] <- pem$sigma2
pemloglik[i] <- pem$loglik

listaarima <- interpolação_ARIMA(dados)
modarima <- listaarima$mod
arimafit <- fitted(modarima)
arimafit <- arimafit[!is.na(dados$x)]
erros <- X - arimafit
dparima_manual[i] <- var(erros)
arimaloglik_manual[i] <- -0.5 * 200 * (log(2 * pi) + log(dparima_manual[i]) + 1)
modarima <- Arima(dados$x, model = modarima)
dparima[i] <- modarima$sigma2
arimaloglik[i] <- modarima$loglik

listaEM <- facilita_EM2(dados)
modEM <- listaEM$modEM
EMfit <- fitted(modEM)
EMfit <- EMfit[!is.na(dados$x)]
erros <- X - EMfit
dpEM_manual[i] <- var(erros)
EMloglik_manual[i] <- -0.5 * 200 * (log(2 * pi) + log(dpEM_manual[i]) + 1)
dpEM[i] <- listaEM$dpEM
EMloglik[i] <- listaEM$EMloglik
print(i)
}
dados_plot <- data.frame(
  Série = 1:n,
  IAR      = as.numeric(dpiar),
  ARIMA    = as.numeric(dparima),
  EM       = as.numeric(dpEM),
  PEM = as.numeric(dppem)
)
dados_long <- pivot_longer(
  dados_plot,
  cols = -Série,
  names_to = "modelo",
  values_to = "loglik"
)
ggplot(dados_long, aes(x = Série, y = loglik, color = modelo)) +
  geom_line(alpha = 0.7, linewidth = 0.8) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Variância",
    x = "Série",
    y = "variância",
    color = "Modelo"
  ) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )
ggplot(dados_long, aes(x = modelo, y = loglik, fill = modelo)) +
  geom_boxplot(alpha = 0.6, width = 0.4, outlier.size = 1) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3, color = "black") + # média
  theme_minimal(base_size = 12) +
  labs(
    title = "Distribuição da Log-Verossimilhança entre Modelos",
    y = expression(ln(L)),
    x = ""
  ) +
  theme(legend.position = "none")