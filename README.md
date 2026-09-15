Códigos elaborados durante o desenvolvimento do projeto de iniciação científica "Modelos para Séries Temporais Irregularmente Espaçadas".
Para utilizar os códigos, crie um data frame com coluna dos tempos nomeada como "T" e coluna das observações nomeada como "x". Para as funções dos algoritmos EM, PEM e
interpolação ARIMA, os dados ausentes devem estar na coluna x como NA.

Funções:
Algoritmo_EM: Realiza o algoritmo EM com base na abordagem de SHUMWAY, Robert H. (1982). Retorna uma lista com os coeficientes autorregressivos estimados e outros dados de interesse.
Auto_EM: Estima parâmetros iniciais para a função algoritmo_EM e os aplica a função algoritmo_EM.
Adicionarei outras descrições em breve
