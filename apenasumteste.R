
dados <- read.csv("Energia.csv", sep = ",")
dados <- as.ts(dados$x)
plot(dados)
