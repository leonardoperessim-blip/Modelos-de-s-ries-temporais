# ============================================================================
# FEMINICIDIO NO ESTADO DE SAO PAULO: SARIMA E GARMA
# Dados mensais: 2016-2026 | Treino: ate 2025 | Validacao: 2026 disponivel
# ============================================================================
# Fluxo:
# 01-02. Importacao e montagem do calendario mensal
# 03-05. Investigacao de zeros, imputacao e series temporais
# 06-12. Analise exploratoria: acumulados, anual, Pareto, sazonalidade
# 13-14. Covariaveis, treino/teste e regressoes
# 15-17. SARIMA, busca GARMA e diagnosticos
# 18-19. Validacao em 2026 e resultados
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
    data_referencia >= as.Date("2016-01-01"),
    data_referencia <= as.Date("2026-12-31")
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
  data_referencia = seq(as.Date("2016-01-01"), ultima_data, by = "month")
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

feminicidio <- feminicidio_original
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
    feminicidio_original$total_vitima[i_zero],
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
  mutate(feminicidio = feminicidio_imp) %>%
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
  start = c(ano_inicial, mes_inicial), frequency = 12
)

# 06. BANCO COMPLETO PARA ANALISE EXPLORATORIA ----------------------------

# Aqui a exploratoria usa TODOS os meses, inclusive janeiro/2016.
# A modelagem usa depois da, sem o primeiro mes (indice defasado).
da_exploratoria <- feminicidio %>%
  mutate(
    y = total_vitima,
    tt = row_number(),
    tempo_anos = (tt - 1) / 12,
    ano = as.integer(format(data_referencia, "%Y")),
    mes = factor(format(data_referencia, "%m"),
                 levels = sprintf("%02d", 1:12), labels = month.abb)
  )

cat("\nResumo da serie de feminicidios (apos imputacao):\n")
print(summary(da_exploratoria$y))
cat("Media:", mean(da_exploratoria$y),
    "| Variancia:", var(da_exploratoria$y),
    "| DP:", sd(da_exploratoria$y), "\n")

# 07. GRAFICO DA SERIE E PONTO IMPUTADO -----------------------------------

print(
  ggplot(da_exploratoria, aes(data_referencia, y)) +
    geom_line(color = "gray40") +
    geom_point(size = 1.5) +
    geom_point(data = subset(da_exploratoria, imputado),
               color = "red", size = 3) +
    labs(x = "Ano", y = "Numero de vitimas",
         title = "Feminicidios registrados em Sao Paulo",
         subtitle = "Em vermelho: observacao imputada") +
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

mensal <- da_exploratoria %>%
  group_by(mes) %>%
  summarise(
    total = sum(y),
    n_anos = n(),
    media = mean(y),
    .groups = "drop"
  )

print(mensal)

print(
  ggplot(mensal, aes(factor(mes), total)) +
    geom_col(fill = "steelblue") +
    geom_text(aes(label = total), vjust = -0.3, size = 3) +
    labs(
      x = "Mês",
      y = "Número de vítimas",
      title = "Feminicídios registrados por mês"
    ) +
    theme_bw()
)

mensal_ano <- da_exploratoria %>%
  group_by(ano, mes) %>%
  summarise(
    total = sum(y),
    .groups = "drop"
  )

print(mensal_ano)

print(
  ggplot(mensal_ano, aes(factor(mes), total)) +
    geom_col(fill = "steelblue") +
    geom_text(aes(label = total), vjust = -0.3, size = 3) +
    facet_wrap(~ ano, scales = "free_y") +
    labs(
      x = "Mês",
      y = "Número de vítimas",
      title = "Feminicídios mensais por ano"
    ) +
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

media_movel <- stats::filter(feminicidio_ts, rep(1 / 5, 5), sides = 2)
plot(feminicidio_ts, main = "Serie e media movel de 5 meses",
     ylab = "Numero de vitimas")
lines(media_movel, col = 2, lwd = 2)
grid()

par(mfrow = c(1, 2))
acf(feminicidio_ts, lag.max = 36, main = "ACF")
pacf(feminicidio_ts, lag.max = 36, main = "PACF")
par(mfrow = c(1, 1))

# 13. COVARIAVEIS E BASE DE MODELAGEM -------------------------------------

# Multiplicar cosseno por 2 nao aumenta amplitude estimada se beta e livre.
amplitude_cos <- 2

dados <- dados %>%
  mutate(
    y = feminicidio,
    indice_violencia = homicidio + tentativa_homicidio,
    indice_lag1 = lag(indice_violencia),
    log_indice = log1p(indice_lag1),
    tt = row_number(),
    tempo_anos = (tt - 1) / 12,
    cos12 = amplitude_cos * cos(2 * pi * (tt - 1) / 12),
    ano = as.integer(format(data_referencia, "%Y")),
    mes = factor(format(data_referencia, "%m"),
                 levels = sprintf("%02d", 1:12), labels = month.abb)
  )

# Remocao apenas da primeira observacao por ausencia do indice defasado.
da <- dados %>%
  filter(!is.na(log_indice)) %>%
  arrange(data_referencia)
stopifnot(all(is.finite(da$y)), all(da$y >= 0),
          all(da$y == floor(da$y)))

# 14. TREINAMENTO, TESTE E REGRESSOES --------------------------------------

treino <- da %>% filter(data_referencia < as.Date("2026-01-01"))
teste_2026 <- da %>% filter(data_referencia >= as.Date("2026-01-01"))
cat("\nTreino:", nrow(treino), "meses; teste 2026:", nrow(teste_2026), "meses\n")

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

# 15. MODELOS SARIMA COM REGRESSORAS ---------------------------------------

X_linear <- as.matrix(treino[, "tempo_anos", drop = FALSE])
X_det <- as.matrix(treino[, c("tempo_anos", "log_indice")])
X_harm <- as.matrix(treino[, c("tempo_anos", "cos12")])

sarima_linear <- forecast::auto.arima(
  y_treino, xreg = X_linear, seasonal = TRUE,
  max.p = 2, max.q = 2, max.P = 1, max.Q = 1,
  approximation = FALSE, stepwise = TRUE
)
sarima_det <- forecast::auto.arima(
  y_treino, xreg = X_det, seasonal = TRUE,
  max.p = 2, max.q = 2, max.P = 1, max.Q = 1,
  approximation = FALSE, stepwise = TRUE
)
sarima_harm <- forecast::auto.arima(
  y_treino, xreg = X_harm, seasonal = TRUE,
  max.p = 2, max.q = 2, max.P = 1, max.Q = 1,
  approximation = FALSE, stepwise = TRUE
)

modelos_sarima <- list(
  Linear = sarima_linear,
  Deterministico = sarima_det,
  Harmonico = sarima_harm
)

ranking_sarima <- data.frame(
  Regressao = names(modelos_sarima),
  AIC = sapply(modelos_sarima, AIC),
  AICc = sapply(modelos_sarima, function(m) m$aicc)
) %>% arrange(AICc)
print(ranking_sarima)

melhor_sarima <- modelos_sarima[[ranking_sarima$Regressao[1]]]
forecast::checkresiduals(melhor_sarima)

# 16. GARMA-NBII: REGRESSOES INICIAIS E BUSCA EM GRADE ---------------------

set.seed(123)
garma_linear <- gamlss.util::garmaFit(
  y ~ tempo_anos, order = c(2, 0), data = treino,
  family = gamlss.dist::NBII(), alpha = 0.1
)
garma_det <- gamlss.util::garmaFit(
  y ~ tempo_anos + log_indice, order = c(2, 0), data = treino,
  family = gamlss.dist::NBII(), alpha = 0.1
)
garma_harm <- gamlss.util::garmaFit(
  y ~ tempo_anos + cos12, order = c(2, 0), data = treino,
  family = gamlss.dist::NBII(), alpha = 0.1
)

modelos_garma_iniciais <- list(
  Linear = garma_linear,
  Deterministico = garma_det,
  Harmonico = garma_harm
)
ranking_garma_inicial <- data.frame(
  Regressao = names(modelos_garma_iniciais),
  AIC = sapply(modelos_garma_iniciais, function(m) m$aic),
  BIC = sapply(modelos_garma_iniciais, function(m) m$sbc)
) %>% arrange(AIC)
print(ranking_garma_inicial)

# Grade apenas para a regressao harmonica, conforme selecao anterior.
grade <- expand.grid(p = 0:3, q = 0:3)
modelos <- vector("list", nrow(grade))
avisos <- vector("list", nrow(grade))

grade$AIC <- Inf
grade$BIC <- Inf
grade$MAE <- NA_real_
grade$ACF1 <- NA_real_
grade$Ljung_Box_p <- NA_real_
grade$Status <- "Falhou"

# A ordem (0,0) pode nao ser suportada por algumas versoes do garmaFit;
# a tentativa fica registrada como falha sem interromper a busca.
for (i in seq_len(nrow(grade))) {
  p_atual <- grade$p[i]
  q_atual <- grade$q[i]
  avisos_i <- character()
  cat(sprintf("\nAjustando GARMA(%d,%d)...\n", p_atual, q_atual))

  ajuste <- tryCatch(
    withCallingHandlers(
      gamlss.util::garmaFit(
        y ~ tempo_anos + cos12,
        order = c(p_atual, q_atual), data = treino,
        family = gamlss.dist::NBII(), alpha = 0.1
      ),
      warning = function(w) {
        avisos_i <<- c(avisos_i, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      message("Falha: ", conditionMessage(e))
      NULL
    }
  )
  modelos[i] <- list(ajuste)   # [i], nunca [[i]], para preservar NULL
  avisos[[i]] <- avisos_i

  if (is.null(ajuste)) next

  aic <- as.numeric(ajuste$aic)
  mu <- as.numeric(ajuste$mu)
  sigma <- as.numeric(ajuste$sigma.coefficients)
  if (length(aic) != 1 || !is.finite(aic) ||
      length(mu) != nrow(treino) || any(!is.finite(mu)) || any(mu <= 0) ||
      length(sigma) != 1 || !is.finite(sigma) || sigma <= 0) {
    grade$Status[i] <- "Parametros invalidos"
    next
  }

  res <- (treino$y - mu) / sqrt(mu * (1 + sigma))
  # Nomes distintos: 'teste_2026' e 'teste_ljung' nunca sao sobrescritos.
  teste_ljung <- Box.test(
    res, lag = 12, type = "Ljung-Box", fitdf = p_atual + q_atual
  )

  grade$AIC[i] <- aic
  grade$BIC[i] <- as.numeric(ajuste$sbc)
  grade$MAE[i] <- mean(abs(treino$y - mu))
  grade$ACF1[i] <- as.numeric(acf(res, lag.max = 1, plot = FALSE)$acf[2])
  grade$Ljung_Box_p[i] <- teste_ljung$p.value
  grade$Status[i] <- if (length(avisos_i)) "Com aviso" else "Ajustado"
}

ranking_garma_grade <- grade %>%
  filter(is.finite(AIC)) %>% arrange(AIC) %>%
  mutate(Delta_AIC = AIC - min(AIC))
cat("\nRanking GARMA harmonico:\n")
print(ranking_garma_grade, row.names = FALSE)

limite_acf <- 1.96 / sqrt(nrow(treino))
ranking_diagnostico <- ranking_garma_grade %>%
  filter(Status == "Ajustado", Ljung_Box_p > 0.05,
         abs(ACF1) < limite_acf) %>% arrange(AIC)
cat("\nCandidatos com diagnostico favoravel (criterio exploratorio):\n")
print(ranking_diagnostico, row.names = FALSE)

candidatos <- if (nrow(ranking_diagnostico)) {
  ranking_diagnostico
} else {
  ranking_garma_grade %>% filter(Status == "Ajustado")
}
if (nrow(candidatos) == 0) stop("Nenhum GARMA sem avisos disponivel.")

p_melhor <- candidatos$p[1]
q_melhor <- candidatos$q[1]
i_melhor <- which(grade$p == p_melhor & grade$q == q_melhor)
melhor_garma_grade <- modelos[[i_melhor]]
cat(sprintf("\nGARMA selecionado por AIC e filtros: (%d,%d)\n",
            p_melhor, q_melhor))
print(summary(melhor_garma_grade))

# 17. DIAGNOSTICOS E COMPARACAO DE CANDIDATOS -------------------------------

mu_final <- as.numeric(melhor_garma_grade$mu)
sigma_final <- as.numeric(melhor_garma_grade$sigma.coefficients)
res_final <- (treino$y - mu_final) / sqrt(mu_final * (1 + sigma_final))

par(mfrow = c(2, 2))
plot(treino$data_referencia, res_final, type = "l",
     main = "Residuos GARMA", xlab = "Data", ylab = "Pearson")
abline(h = 0, lty = 2)
acf(res_final, lag.max = 24, main = "ACF")
pacf(res_final, lag.max = 24, main = "PACF")
qqnorm(res_final, main = "QQ-plot de Pearson (exploratorio)")
qqline(res_final)
par(mfrow = c(1, 1))

print(Box.test(res_final, lag = 12, type = "Ljung-Box",
               fitdf = p_melhor + q_melhor))

print(
  ggplot(treino, aes(data_referencia, y)) +
    geom_point(color = "gray40", alpha = 0.5) +
    geom_line(aes(y = mu_final), color = "blue", linewidth = 1) +
    labs(title = sprintf("GARMA(%d,%d) harmonico: observado e ajustado",
                         p_melhor, q_melhor),
         x = "Data", y = "Vitimas") + theme_bw()
)

# Comparacao dos tres candidatos que se destacaram anteriormente.
ordens_candidatas <- data.frame(p = c(2, 3, 0), q = c(0, 1, 2))
indices_candidatos <- match(
  paste(ordens_candidatas$p, ordens_candidatas$q),
  paste(grade$p, grade$q)
)
mod_20 <- modelos[[indices_candidatos[1]]]
mod_31 <- modelos[[indices_candidatos[2]]]
mod_02 <- modelos[[indices_candidatos[3]]]

comparacao_final <- grade[indices_candidatos,
                          c("p", "q", "AIC", "BIC", "MAE", "ACF1", "Ljung_Box_p", "Status")]
cat("\nComparacao dos candidatos GARMA(2,0), (3,1), (0,2):\n")
print(comparacao_final, row.names = FALSE)

# Comparacao de MAE de ajuste entre familias (somente descritiva).
comparacao_ajuste <- data.frame(
  Modelo = c("SARIMA linear", "SARIMA deterministico", "SARIMA harmonico",
             "GARMA linear", "GARMA deterministico", "GARMA harmonico (2,0)"),
  MAE_treino = c(
    mean(abs(treino$y - as.numeric(fitted(sarima_linear)))),
    mean(abs(treino$y - as.numeric(fitted(sarima_det)))),
    mean(abs(treino$y - as.numeric(fitted(sarima_harm)))),
    mean(abs(treino$y - as.numeric(garma_linear$mu))),
    mean(abs(treino$y - as.numeric(garma_det$mu))),
    mean(abs(treino$y - as.numeric(garma_harm$mu)))
  )
) %>% arrange(MAE_treino)
print(comparacao_ajuste)

# 18. VALIDACAO EM 2026 ----------------------------------------------------

if (nrow(teste_2026) > 0) {
  # SARIMA: previsao da origem dez/2025 para todos os meses de 2026.
  # Regressao deterministica depende do indice observado em 2026;
  # portanto o seu resultado e condicional, nao uma previsao genuina
  # feita apenas com informacoes conhecidas em dezembro/2025.
  x_linear_teste <- as.matrix(teste_2026[, "tempo_anos", drop = FALSE])
  x_det_teste <- as.matrix(teste_2026[, c("tempo_anos", "log_indice")])
  x_harm_teste <- as.matrix(teste_2026[, c("tempo_anos", "cos12")])

  teste_2026$prev_sarima_linear <- as.numeric(
    forecast::forecast(sarima_linear, xreg = x_linear_teste)$mean
  )
  teste_2026$prev_sarima_det <- as.numeric(
    forecast::forecast(sarima_det, xreg = x_det_teste)$mean
  )
  teste_2026$prev_sarima_harm <- as.numeric(
    forecast::forecast(sarima_harm, xreg = x_harm_teste)$mean
  )

  validacao_sarima <- data.frame(
    Modelo = c("SARIMA linear", "SARIMA deterministico", "SARIMA harmonico"),
    MAE = c(mean(abs(teste_2026$y - teste_2026$prev_sarima_linear)),
            mean(abs(teste_2026$y - teste_2026$prev_sarima_det)),
            mean(abs(teste_2026$y - teste_2026$prev_sarima_harm))),
    RMSE = c(sqrt(mean((teste_2026$y - teste_2026$prev_sarima_linear)^2)),
             sqrt(mean((teste_2026$y - teste_2026$prev_sarima_det)^2)),
             sqrt(mean((teste_2026$y - teste_2026$prev_sarima_harm)^2)))
  ) %>% arrange(MAE)
  print(validacao_sarima)

  # GARMA: previsoes sequenciais um passo a frente, parametros FIXOS.
  # Para prever o mes t, usa-se apenas informacao observada ate t-1.
  modelos_validacao <- list(
    "GARMA(2,0)" = mod_20,
    "GARMA(3,1)" = mod_31,
    "GARMA(0,2)" = mod_02
  )

  dados_validacao <- bind_rows(treino, teste_2026)
  n_treino <- nrow(treino)
  n_teste <- nrow(teste_2026)
  meses <- as.integer(format(dados_validacao$data_referencia, "%Y")) * 12 +
           as.integer(format(dados_validacao$data_referencia, "%m"))
  stopifnot(all(diff(meses) == 1))

  X <- model.matrix(~ tempo_anos + cos12, data = dados_validacao)
  y_validacao <- dados_validacao$y
  y_transformado <- log(pmax(y_validacao, 0.1))

  previsoes_garma <- data.frame(
    data_referencia = teste_2026$data_referencia,
    Observado = teste_2026$y
  )
  metricas_garma <- data.frame(
    Modelo = character(), MAE = numeric(), RMSE = numeric(), LogScore = numeric()
  )

  for (nome in names(modelos_validacao)) {
    mod <- modelos_validacao[[nome]]
    if (is.null(mod)) stop("Modelo ausente: ", nome)
    coeficientes <- coef(mod, "mu")
    beta <- coeficientes[paste0("beta.", colnames(X))]
    if (anyNA(beta)) stop("Coeficientes beta nao localizados em ", nome)
    xb <- as.numeric(X %*% beta)

    phi <- coeficientes[grepl("^phi", names(coeficientes))]
    theta <- coeficientes[grepl("^theta", names(coeficientes))]
    p <- length(phi)
    q <- length(theta)

    # Preditores condicionais calculados no treinamento pelo proprio ajuste.
    eta <- c(log(as.numeric(mod$mu)), rep(NA_real_, n_teste))
    mu_prev <- numeric(n_teste)

    for (k in seq_len(n_teste)) {
      t <- n_treino + k
      eta_t <- xb[t]
      if (p > 0) {
        for (j in seq_len(p)) {
          eta_t <- eta_t + phi[j] * (y_transformado[t - j] - xb[t - j])
        }
      }
      if (q > 0) {
        for (j in seq_len(q)) {
          eta_t <- eta_t + theta[j] * (y_transformado[t - j] - eta[t - j])
        }
      }
      eta[t] <- eta_t
      mu_prev[k] <- exp(eta_t)
    }

    if (any(!is.finite(mu_prev)) || any(mu_prev <= 0)) {
      stop("Previsoes invalidas para ", nome)
    }
    previsoes_garma[[nome]] <- mu_prev
    erro <- teste_2026$y - mu_prev
    sigma <- as.numeric(mod$sigma.coefficients)
    logscore <- -mean(gamlss.dist::dNBII(
      teste_2026$y, mu = mu_prev, sigma = sigma, log = TRUE
    ))
    metricas_garma <- rbind(metricas_garma, data.frame(
      Modelo = nome,
      MAE = mean(abs(erro)),
      RMSE = sqrt(mean(erro^2)),
      LogScore = logscore
    ))
  }

  metricas_garma <- metricas_garma %>% arrange(MAE)
  cat("\nValidacao GARMA em 2026 (um passo a frente):\n")
  print(metricas_garma)
  print(previsoes_garma)

  previsoes_longas <- previsoes_garma %>%
    pivot_longer(cols = -c(data_referencia, Observado),
                 names_to = "Modelo", values_to = "Previsto")
  print(
    ggplot() +
      geom_line(data = previsoes_garma,
                aes(data_referencia, Observado), color = "black") +
      geom_point(data = previsoes_garma,
                 aes(data_referencia, Observado), color = "black", size = 2) +
      geom_line(data = previsoes_longas,
                aes(data_referencia, Previsto, color = Modelo), linewidth = 1) +
      labs(title = "GARMA: validacao sequencial em 2026",
           x = "Mes", y = "Vitimas", color = "Modelo") + theme_bw()
  )

  print(
    ggplot(metricas_garma, aes(reorder(Modelo, MAE), MAE)) +
      geom_col(fill = "steelblue") + coord_flip() +
      labs(title = "MAE em 2026 - GARMA", x = "Modelo", y = "MAE") + theme_bw()
  )
} else {
  cat("\nNao ha meses de 2026 para validacao no arquivo importado.\n")
}

# 19. RESUMO FINAL ---------------------------------------------------------

cat("\n=== SARIMA: RANKING POR AICc ===\n")
print(ranking_sarima)
cat("\n=== GARMA: REGRESSOES INICIAIS ===\n")
print(ranking_garma_inicial)
cat("\n=== GARMA HARMONICO: GRADE AR/MA ===\n")
print(ranking_garma_grade)
cat("\n=== GARMA: CANDIDATOS ===\n")
print(comparacao_final)

# Notas metodologicas:
# - O valor de dezembro/2021 foi imputado; manter analise de sensibilidade.
# - Pareto de totais anuais inclui 2026 parcial: interpretacao limitada.
# - AICs de familias distintas nao devem ser tratados como equivalentes sem
#   conferir verossimilhancas e suas convencoes.
# - O SARIMA acima preve todo o horizonte desde dez/2025; o GARMA e validado
#   sequencialmente em um passo. Nao comparar seus MAEs como se o protocolo
#   de previsao fosse identico.
# - Para a NBII, Var(Y_t | passado) = mu_t * (1 + sigma).
# - Pearson QQ-plot nao substitui residuos quantilicos aleatorizados.
# - A selecao automatica por diagnosticos aproximados nao prova adequacao.
