# ============================================================================
# FEMINICIDIO NO ESTADO DE SAO PAULO: GARMA-NBII PARCIMONIOSO
# Descritiva desde 2015 | Treino 2016-jul/2026 | Teste externo teste.csv
# ============================================================================
# Fluxo:
# 01-02. Importacao e montagem do calendario mensal
# 03-05. Investigacao de zeros, imputacao e series temporais
# 06-12. Analise exploratoria: acumulados, anual, Pareto, sazonalidade
# 13-14. Covariaveis, treino/teste e regressoes
# 15-17. Selecao MANUAL justificada do GARMA(0,3) e diagnosticos
# 18-19. Validacao externa e resultados
# ============================================================================

# 01. CONFIGURACAO E IMPORTACAO --------------------------------------------

setwd(paste0(
  "C:/Users/Leo Peressim/Doutorado/disciplinas/",
  "2026-2/Series temporais/artigo/Conjunto de dados"
))

library(dplyr)
library(tidyr)
library(ggplot2)
library(forecast)
library(gamlss)
library(gamlss.dist)
library(gamlss.util)

set.seed(2705)  # Inicializacoes aleatorias dos modelos GARMA

dados2 <- read.csv("dados2.csv", fileEncoding = "UTF-8")
dados2$data_referencia <- as.Date(dados2$data_referencia)
dados2$total_vitima <- as.numeric(dados2$total_vitima)

# 02. CONSTRUCAO E CONFERENCIA DA BASE MENSAL ----------------------------

eventos <- c("Feminicídio", "Homicídio doloso", "Tentativa de homicídio")

dados <- dados2 %>%
  filter(
    uf == "SP", evento %in% eventos,
    data_referencia >= as.Date("2015-01-01")
  ) %>%
  mutate(data_referencia = as.Date(format(data_referencia, "%Y-%m-01"))) %>%
  group_by(data_referencia, evento) %>%
  summarise(
    total = if (all(is.na(total_vitima))) NA_real_
            else sum(total_vitima, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = evento, values_from = total) %>%
  rename(
    feminicidio = `Feminicídio`,
    homicidio = `Homicídio doloso`,
    tentativa_homicidio = `Tentativa de homicídio`
  ) %>%
  arrange(data_referencia)

if (!any(!is.na(dados$feminicidio))) {
  stop("Nao ha observacoes de feminicidio no periodo selecionado.")
}

ultima_data <- max(dados$data_referencia[!is.na(dados$feminicidio)])
calendario <- data.frame(
  data_referencia = seq(as.Date("2015-01-01"), ultima_data, by = "month")
)
dados <- left_join(calendario, dados, by = "data_referencia")

# NA representa ausencia de informacao, nao zero observado.
meses_incompletos <- dados %>%
  filter(is.na(feminicidio) | is.na(homicidio) | is.na(tentativa_homicidio))
print(meses_incompletos)
if (nrow(meses_incompletos) > 0) {
  stop("Ha meses sem informacao. Revise o CSV antes de ajustar os modelos.")
}

# 03. INVESTIGACAO DOS ZEROS ----------------------------------------------

# Serie exclusivamente de feminicidios, antes de qualquer imputacao.
feminicidio_original <- dados %>%
  transmute(data_referencia, total_vitima = feminicidio) %>%
  arrange(data_referencia)

zeros <- feminicidio_original %>%
  filter(total_vitima == 0)
cat("\nMeses com zero no registro original de feminicidio:\n")
print(zeros)

# 04. IMPUTACAO EXCLUSIVA DE DEZEMBRO/2021 --------------------------------

feminicidio <- feminicidio_original %>%
  filter(data_referencia >= as.Date("2016-01-01"))
feminicidio$imputado <- FALSE

data_zero <- as.Date("2021-12-01")
i_zero <- which(feminicidio$data_referencia == data_zero)
if (length(i_zero) != 1) stop("Dezembro de 2021 nao foi encontrado.")
if (is.na(feminicidio$total_vitima[i_zero]) ||
    feminicidio$total_vitima[i_zero] != 0) {
  stop("Dezembro de 2021 nao contem zero. Verifique a base.")
}

# Dois meses antes e dois depois; a observacao central fica de fora.
vizinhos <- i_zero + c(-2, -1, 1, 2)
if (any(vizinhos < 1 | vizinhos > nrow(feminicidio))) {
  stop("Nao ha observacoes suficientes para a imputacao.")
}
if (anyNA(feminicidio$total_vitima[vizinhos])) {
  stop("Ha valores ausentes na janela de imputacao.")
}

valor_estimado <- mean(feminicidio$total_vitima[vizinhos])
feminicidio$total_vitima[i_zero] <- round(valor_estimado)
feminicidio$imputado[i_zero] <- TRUE

cat("\nDezembro/2021: valor original =",
    feminicidio_original$total_vitima[match(data_zero, feminicidio_original$data_referencia)],
    "| media dos vizinhos =", valor_estimado,
    "| valor imputado =", feminicidio$total_vitima[i_zero], "\n")

# Preservar a base multivariada original para analises de sensibilidade.
dados_original <- dados
dados <- dados %>%
  left_join(
    feminicidio %>%
      transmute(data_referencia, feminicidio_imp = total_vitima, imputado),
    by = "data_referencia"
  ) %>%
  mutate(feminicidio = coalesce(feminicidio_imp, feminicidio)) %>%
  select(-feminicidio_imp)

# 05. SERIE TEMPORAL ORIGINAL E IMPUTADA ----------------------------------

ano_inicial <- as.integer(format(min(feminicidio$data_referencia), "%Y"))
mes_inicial <- as.integer(format(min(feminicidio$data_referencia), "%m"))

feminicidio_ts <- ts(
  feminicidio$total_vitima,
  start = c(ano_inicial, mes_inicial), frequency = 12
)
feminicidio_ts_original <- ts(
  feminicidio_original$total_vitima,
  start = c(2015, 1), frequency = 12
)

# 06. BANCO COMPLETO PARA ANALISE EXPLORATORIA ----------------------------

# A exploratoria usa a serie ORIGINAL desde janeiro de 2015, sem imputacao.
da_exploratoria <- feminicidio_original %>%
  mutate(
    y = total_vitima,
    tt = row_number(),
    tempo_anos = (tt - 1) / 12,
    ano = as.integer(format(data_referencia, "%Y")),
    mes = factor(format(data_referencia, "%m"),
                 levels = sprintf("%02d", 1:12), labels = month.abb)
  )

cat("\nResumo da serie de feminicidios (dados originais):\n")
print(summary(da_exploratoria$y))
cat("Media:", mean(da_exploratoria$y),
    "| Variancia:", var(da_exploratoria$y),
    "| DP:", sd(da_exploratoria$y), "\n")

# 07. GRAFICO DA SERIE E PONTO IMPUTADO -----------------------------------

print(
  ggplot(da_exploratoria, aes(data_referencia, y)) +
    geom_line(color = "gray40") +
    geom_point(size = 1.5) +
    labs(x = "Ano", y = "Numero de vitimas",
         title = "Feminicidios registrados em Sao Paulo") +
    theme_bw()
)

# 08. VALORES ACUMULADOS --------------------------------------------------

da_exploratoria <- da_exploratoria %>%
  mutate(acumulado = cumsum(y))

print(
  ggplot(da_exploratoria, aes(data_referencia, acumulado)) +
    geom_col(fill = "steelblue") +
    labs(x = "Ano", y = "Numero acumulado de vitimas",
         title = "Feminicidios acumulados em Sao Paulo") +
    theme_bw()
)

# 09. TOTAIS E MEDIAS ANUAIS ----------------------------------------------

anual <- da_exploratoria %>%
  group_by(ano) %>%
  summarise(
    total = sum(y),
    n_meses = n(),
    media_mensal = mean(y),
    .groups = "drop"
  )
print(anual)

print(
  ggplot(anual, aes(factor(ano), total)) +
    geom_col(fill = "steelblue") +
    geom_text(aes(label = total), vjust = -0.3, size = 3) +
    labs(x = "Ano", y = "Numero de vitimas",
         title = "Feminicidios registrados por ano") +
    theme_bw()
)

# Atenção: 2026 pode estar incompleto. Compare n_meses ou media_mensal.

# 10. PARETO DOS TOTAIS ANUAIS --------------------------------------------

pareto <- anual %>%
  arrange(desc(total)) %>%
  mutate(
    ano = factor(ano, levels = ano),
    percentual = 100 * total / sum(total),
    percentual_acum = cumsum(percentual)
  )

print(
  ggplot(pareto, aes(ano)) +
    geom_col(aes(y = percentual), fill = "steelblue") +
    geom_line(aes(y = percentual_acum, group = 1),
              color = "red", linewidth = 1) +
    geom_point(aes(y = percentual_acum), color = "red") +
    scale_y_continuous(
      name = "Percentual de vitimas (%)",
      sec.axis = dup_axis(name = "Percentual acumulado (%)")
    ) +
    labs(x = "Ano", title = "Pareto dos feminicidios por ano") +
    theme_bw()
)

# 11. DISTRIBUICAO MENSAL -------------------------------------------------

print(
  ggplot(da_exploratoria, aes(mes, y)) +
    geom_boxplot(fill = "lightblue") +
    labs(x = "Mes", y = "Numero de vitimas",
         title = "Distribuicao mensal dos registros") +
    theme_bw()
)

# 12. MEDIA MOVEL, ACF E PACF --------------------------------------------

media_movel <- stats::filter(feminicidio_ts_original, rep(1 / 5, 5), sides = 2)
plot(feminicidio_ts_original, main = "Serie e media movel de 5 meses",
     ylab = "Numero de vitimas")
lines(media_movel, col = 2, lwd = 2)
grid()

par(mfrow = c(1, 2))
acf(feminicidio_ts_original, lag.max = 36, main = "ACF")
pacf(feminicidio_ts_original, lag.max = 36, main = "PACF")
par(mfrow = c(1, 1))

# 13.VARIÁVEIS EXPLICATIVAS E BASE DE MODELAGEM -----------------------------

dados <- dados %>%
  mutate(
    y = feminicidio,
    indice_violencia = homicidio + tentativa_homicidio,
    indice_lag1 = lag(indice_violencia),
    log_indice = log1p(indice_lag1),
    tt = (as.integer(format(data_referencia, "%Y")) - 2016) * 12 +
         as.integer(format(data_referencia, "%m")),
    tempo_anos = (tt - 1) / 12,
    cos12 = cos(2 * pi * (tt - 1) / 12),
    ano = as.integer(format(data_referencia, "%Y")),
    mes = factor(format(data_referencia, "%m"),
                 levels = sprintf("%02d", 1:12), labels = month.abb)
  )

# Excluir 2015 apenas depois de calcular indice defasado: preserva janeiro/2016.
da <- dados %>%
  filter(data_referencia >= as.Date("2016-01-01")) %>%
  arrange(data_referencia)
stopifnot(all(is.finite(da$y)), all(da$y >= 0),
          all(da$y == floor(da$y)))

# 14. TREINAMENTO, TESTE E REGRESSOES --------------------------------------

treino <- da
cat("\nTreino:", nrow(treino), "meses de", as.character(min(treino$data_referencia)),
    "a", as.character(max(treino$data_referencia)), "\n")
stopifnot(all(is.finite(treino$log_indice)))

if (nrow(treino) < 36) stop("Treinamento insuficiente para a modelagem proposta.")

y_treino <- ts(
  treino$y,
  start = c(as.integer(format(min(treino$data_referencia), "%Y")),
            as.integer(format(min(treino$data_referencia), "%m"))),
  frequency = 12
)

lm_linear <- lm(y ~ tempo_anos, data = treino)
lm_det <- lm(y ~ tempo_anos + log_indice, data = treino)
lm_harm <- lm(y ~ tempo_anos + cos12, data = treino)

print(AIC(lm_linear, lm_det, lm_harm))
cat("Amplitude harmonica estimada (escala da resposta):",
    abs(coef(lm_harm)["cos12"] * amplitude_cos), "\n")

ajustes_lm <- treino %>%
  mutate(
    Linear = fitted(lm_linear),
    Deterministico = fitted(lm_det),
    Harmonico = fitted(lm_harm)
  ) %>%
  select(data_referencia, y, Linear, Deterministico, Harmonico) %>%
  pivot_longer(cols = c(Linear, Deterministico, Harmonico),
               names_to = "Regressao", values_to = "Ajustado")

print(
  ggplot(ajustes_lm, aes(data_referencia)) +
    geom_point(aes(y = y), alpha = 0.4) +
    geom_line(aes(y = Ajustado, color = Regressao), linewidth = 0.8) +
    labs(title = "Comparacao das regressoes", x = "Data", y = "Vitimas") +
    theme_bw()
)

# 15. SELECAO MANUAL JUSTIFICADA: GARMA(0,3) -----------------------------
# Relatorio anterior (127 meses de treino):
# GARMA(3,3): AIC 746.4993, BIC 774.9412, Ljung-Box p=0.3597.
# GARMA(0,3): AIC 746.5921, BIC 766.5014, Ljung-Box p=0.5516.
# Delta AIC = 0.0928, desprezivel, e o (0,3) usa tres coeficientes a menos.
# Decisao substantiva MANUAL: GARMA(0,3) harmonico, NBII.
# Nao selecionar por grade nem por resultado dos dados de teste.

modelo_final <- gamlss.util::garmaFit(
  y ~ tempo_anos + cos12,
  order = c(0, 3),
  data = treino,
  family = gamlss.dist::NBII(),
  alpha = 0.1
)

# Referencia mais complexa: apenas comparacao NO TREINAMENTO.

modelo_completo <- gamlss.util::garmaFit(
  y ~ tempo_anos + cos12,
  order = c(3, 3),
  data = treino,
  family = gamlss.dist::NBII(),
  alpha = 0.1
)

p_melhor <- 0L
q_melhor <- 3L
melhor_garma_grade <- modelo_final
cat("\nModelo escolhido MANUALMENTE: GARMA(0,3) harmonico NBII\n")
print(summary(modelo_final))

comparacao_parcimonia <- data.frame(
  Modelo = c("GARMA(0,3) - escolhido", "GARMA(3,3) - referencia"),
  Parametros = c(length(coef(modelo_final, "mu")) + 1L,
                 length(coef(modelo_completo, "mu")) + 1L),
  AIC = c(modelo_final$aic, modelo_completo$aic),
  BIC = c(modelo_final$sbc, modelo_completo$sbc),
  MAE_treino = c(mean(abs(treino$y - as.numeric(modelo_final$mu))),
                mean(abs(treino$y - as.numeric(modelo_completo$mu))))
)
comparacao_parcimonia$Delta_AIC <- comparacao_parcimonia$AIC -
  min(comparacao_parcimonia$AIC)
print(comparacao_parcimonia)

# 16. DIAGNOSTICOS DO MODELO MANUAL ----------------------------------------
residuos_pearson <- function(mod, y) {
  mu <- as.numeric(mod$mu)
  sigma <- as.numeric(mod$sigma.coefficients)
  (y - mu) / sqrt(mu * (1 + sigma))
}

res_final <- residuos_pearson(modelo_final, treino$y)
mu_final <- as.numeric(modelo_final$mu)
sigma_final <- as.numeric(modelo_final$sigma.coefficients)
cat("\nTeste Ljung-Box (modelo escolhido):\n")
print(Box.test(res_final, lag = 12, type = "Ljung-Box", fitdf = 3))

res_completo <- residuos_pearson(modelo_completo, treino$y)
cat("\nTeste Ljung-Box (modelo completo):\n")
print(Box.test(res_completo, lag = 12, type = "Ljung-Box", fitdf = 6))

par(mfrow = c(2, 2))
plot(treino$data_referencia, res_final, type = "l",
     xlab = "Data", ylab = "Residuo de Pearson", main = "Residuos GARMA(0,3)")
abline(h = 0, lty = 2)
acf(res_final, lag.max = 24, main = "ACF residuos")
pacf(res_final, lag.max = 24, main = "PACF residuos")
qqnorm(res_final, main = "QQ-plot de Pearson (exploratorio)")
qqline(res_final)
par(mfrow = c(1, 1))

print(
  ggplot(treino, aes(data_referencia, y)) +
    geom_point(alpha = .5, color = "gray50") +
    geom_line(aes(y = mu_final), color = "steelblue", linewidth = .8) +
    labs(title = "GARMA(0,3): observado e ajustado",
         x = "Data", y = "Numero de vitimas") + theme_bw()
)

print(
  ggplot(treino, aes(data_referencia, y)) +
    geom_point(alpha = 0.4, color = "gray50") +
    geom_line(aes(color = "Observado"),
              linewidth = 0.7, alpha = 0.5) +
    geom_line(aes(y = mu_final, color = "Ajustado"),
              linewidth = 0.8, alpha = 1) +
    scale_color_manual(values = c(
      "Observado" = "gray40",
      "Ajustado" = "steelblue"
    )) +
    labs(
      title = "GARMA(0,3): observado e ajustado",
      x = "Data",
      y = "Número de vítimas",
      color = NULL
    ) +
    theme_bw() +
    theme(legend.position = "bottom")
)

# 17. VALIDACAO EXTERNA: APENAS GARMA(0,3) ---------------------------------
# O conjunto de teste NAO participa da escolha nem da estimacao.
teste_bruto <- read.csv("teste.csv", fileEncoding = "UTF-8")
stopifnot(all(c("data_referencia", "total_vitima") %in% names(teste_bruto)))
if ("uf" %in% names(teste_bruto)) teste_bruto <- filter(teste_bruto, uf == "SP")
if ("evento" %in% names(teste_bruto)) {
  teste_bruto <- filter(teste_bruto, evento == "Feminicídio")
}

teste_externo <- teste_bruto %>%
  mutate(data_referencia = as.Date(format(as.Date(data_referencia), "%Y-%m-01")),
         total_vitima = as.numeric(total_vitima)) %>%
  group_by(data_referencia) %>%
  summarise(y = if (anyNA(total_vitima)) NA_real_ else sum(total_vitima),
            .groups = "drop") %>%
  arrange(data_referencia) %>%
  mutate(tt = (as.integer(format(data_referencia, "%Y")) - 2016) * 12 +
           as.integer(format(data_referencia, "%m")),
         tempo_anos = (tt - 1) / 12,
         cos12 = cos(2 * pi * (tt - 1) / 12))

stopifnot(nrow(teste_externo) > 0, all(is.finite(teste_externo$y)),
          all(teste_externo$y >= 0),
          all(teste_externo$y == floor(teste_externo$y)))
data_esperada <- seq(max(treino$data_referencia), by = "month", length.out = 2)[2]
if (min(teste_externo$data_referencia) != data_esperada) {
  stop("O teste deve iniciar no mes imediatamente posterior ao treino.")
}

# Um passo a frente: valores observados do teste so entram na previsao
# DE MESES POSTERIORES, nunca na previsao do mesmo mes.
dados_validacao <- bind_rows(treino, teste_externo)
meses <- as.integer(format(dados_validacao$data_referencia, "%Y")) * 12 +
  as.integer(format(dados_validacao$data_referencia, "%m"))
stopifnot(all(diff(meses) == 1))

X <- model.matrix(~ tempo_anos + cos12, data = dados_validacao)
coeficientes <- coef(modelo_final, "mu")
beta <- coeficientes[paste0("beta.", colnames(X))]
if (anyNA(beta)) stop("Coeficientes beta nao encontrados.")
xb <- as.numeric(X %*% beta)
theta <- coeficientes[grepl("^theta", names(coeficientes))]
stopifnot(length(theta) == 3L)

n_treino <- nrow(treino)
n_teste <- nrow(teste_externo)
y_observado <- dados_validacao$y
y_transformado <- log(pmax(y_observado, .1))
eta <- c(log(as.numeric(modelo_final$mu)), rep(NA_real_, n_teste))
previsao <- numeric(n_teste)

for (k in seq_len(n_teste)) {
  t <- n_treino + k
  eta_t <- xb[t]
  for (j in seq_along(theta)) {
    eta_t <- eta_t + theta[j] * (y_transformado[t-j] - eta[t-j])
  }
  eta[t] <- eta_t
  previsao[k] <- exp(eta_t)
}

if (any(!is.finite(previsao)) || any(previsao <= 0)) {
  stop("Previsoes invalidas.")
}

previsoes_garma <- data.frame(
  data_referencia = teste_externo$data_referencia,
  Observado = teste_externo$y,
  `GARMA(0,3)` = previsao,
  check.names = FALSE
)

erro <- teste_externo$y - previsao
metricas_garma <- data.frame(
  Modelo = "GARMA(0,3)",
  MAE = mean(abs(erro)),
  RMSE = sqrt(mean(erro^2)),
  LogScore = -mean(gamlss.dist::dNBII(
    teste_externo$y, mu = previsao, sigma = sigma_final, log = TRUE
  ))
)
cat("\nValidacao externa GARMA(0,3):\n")
print(previsoes_garma)
print(metricas_garma)

print(
  ggplot(previsoes_garma, aes(data_referencia)) +
    geom_line(aes(y = Observado, color = "Observado"), linewidth = .8) +
    geom_point(aes(y = Observado, color = "Observado"), size = 2) +
    geom_line(aes(y = `GARMA(0,3)`, color = "Previsto"), linewidth = .8) +
    labs(title = "Validacao externa GARMA(0,3): um passo a frente",
         x = "Mes", y = "Numero de vitimas", color = NULL) +
    theme_bw()
)

# 18. RESUMO ---------------------------------------------------------------
cat("\n=== MODELO DEFINIDO MANUALMENTE: GARMA(0,3) ===\n")
print(comparacao_parcimonia)
print(metricas_garma)
# Nota: validar mais meses e repetir ajuste com o zero original de dez/2021.
