## =============================================================================
## SCRIPT DE APLICACAO: Análise de Dados Reais de Temperatura (INMET)
##                      com Modelagem SARIMA e Distância Autorregressiva
## TCC - Aplicação em 9 Cidades das Regiões Sudeste, Norte e Sul do Brasil
## =============================================================================

# 1. CARREGAMENTO DE PACOTES E CORE METODOLOGICO -----------------------------

suppressWarnings(suppressMessages({
  pkg_list <- c("ggplot2", "forecast", "imputeTS", "cluster", "numDeriv", "gridExtra", "dplyr", "tidyr")
  for (pkg in pkg_list) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      tryCatch(install.packages(pkg), error = function(e) NULL)
    }
    library(pkg, character.only = TRUE)
  }
}))

# Carrega as funcoes do core ajustadas para SARIMA
source("C:/Users/Administrador/Downloads/ar_distance_core_SARIMA.R")

set.seed(2026)

# 2. DEFINICAO DOS CAMINHO E MAPEAMENTO DAS CIDADES --------------------------

dir_dados_tcc <- "C:/Users/Administrador/Desktop/TGA_Gustavo/TGB/Dados_Temperatura_TCC/"

if (!dir.exists(dir_dados_tcc)) {
  dir_dados <- getwd()
} else {
  dir_dados <- dir_dados_tcc
}

cat("Diretorio de dados selecionado:", dir_dados, "\n\n")

# Vitória e Torres não deram rúido branco, faremos a análise sem essas duas cidades
cidades_info <- data.frame(
  Cidade = c("SaoCarlos", "BeloHorizonte",
             "Belem", "Manaus", "RioBranco",
             "Florianopolis", "Londrina"),
  Arquivo = c("SaoCarlos.csv", "BeloHorizonte.csv",
              "Belem.csv", "Manaus.csv", "RioBranco.csv",
              "Florianopolis.csv", "Londrina.csv"),
  Regiao = c(rep("Sudeste", 2), rep("Norte", 3), rep("Sul", 2)),
  stringsAsFactors = FALSE
)

# 3. FUNCAO DE LEITURA E TRATAMENTO DO FORMATO INMET ------------------------

ler_dados_inmet <- function(caminho_arquivo) {
  if (!file.exists(caminho_arquivo)) {
    warning(paste("Arquivo nao encontrado:", caminho_arquivo))
    return(NULL)
  }
  
  linhas <- readLines(caminho_arquivo, encoding = "latin1")
  
  idx_head <- grep("^Data Medicao", linhas)
  if (length(idx_head) == 0) idx_head <- grep("^Data", linhas)
  if (length(idx_head) == 0) idx_head <- 10
  
  df <- read.csv2(caminho_arquivo, skip = idx_head - 1,
                  na.strings = c("null", "NULL", "", "NA"),
                  stringsAsFactors = FALSE, fileEncoding = "latin1")
  
  df <- df[, 1:2]
  colnames(df) <- c("Data", "Temperatura")
  
  df$Data <- as.Date(df$Data)
  df$Temperatura <- as.numeric(gsub(",", ".", df$Temperatura))
  
  df <- df[!is.na(df$Data), ]
  df <- df[order(df$Data), ]
  
  start_year  <- as.numeric(format(min(df$Data), "%Y"))
  start_month <- as.numeric(format(min(df$Data), "%m"))
  
  ts_raw <- ts(df$Temperatura, start = c(start_year, start_month), frequency = 12)
  
  list(df = df, ts_raw = ts_raw)
}

# 4. CARREGAMENTO E INTERPOLACAO SAZONAL DE VALORES NULL -------------------

series_raw    <- list()
series_limpas <- list()
dados_long_list <- list()

cat("--- Carregando e tratando dados das 9 cidades ---\n")

for (i in 1:nrow(cidades_info)) {
  cid <- cidades_info$Cidade[i]
  arq <- cidades_info$Arquivo[i]
  reg <- cidades_info$Regiao[i]
  
  caminho_full <- file.path(dir_dados, arq)
  res <- ler_dados_inmet(caminho_full)
  
  if (is.null(res)) next
  
  ts_r <- res$ts_raw
  n_nulls <- sum(is.na(ts_r))
  
  if (n_nulls > 0) {
    ts_c <- tryCatch({
      imputeTS::na_seadec(ts_r, algorithm = "interpolation")
    }, error = function(e) {
      forecast::na.interp(ts_r)
    })
  } else {
    ts_c <- ts_r
  }
  
  series_raw[[cid]]    <- ts_r
  series_limpas[[cid]] <- ts_c
  
  df_temp <- data.frame(
    Data = res$df$Data,
    Temperatura_Original = as.numeric(ts_r),
    Temperatura = as.numeric(ts_c),
    Cidade = cid,
    Regiao = reg
  )
  dados_long_list[[cid]] <- df_temp
  
  cat(sprintf("Cidade: %-15s | Regiao: %-8s | Obs: %4d | Nulos tratados: %d\n",
              cid, reg, length(ts_c), n_nulls))
}

if (length(dados_long_list) > 0) {
  dados_completos <- do.call(rbind, dados_long_list)

  # 5. PLOTAGEM DAS SERIES DE 3 EM 3 POR REGIAO -------------------------------

  cat("\n--- Gerando graficos de temperatura de 3 em 3 por regiao ---\n")

  gerar_grafico_regiao <- function(dados, regiao_nome, cores) {
    dados_reg <- subset(dados, Regiao == regiao_nome)
    
    p <- ggplot(dados_reg, aes(x = Data, y = Temperatura, color = Cidade)) +
      geom_line(linewidth = 0.8, alpha = 0.85) +
      scale_color_manual(values = cores) +
      labs(
        title = paste("Séries Temporais de Temperatura - Região", regiao_nome),
        subtitle = "Dados do INMET com Interpolação Sazonal para Valores Ausentes",
        x = "Ano / Data",
        y = "Temperatura Média (°C)",
        color = "Cidade"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        legend.position = "bottom",
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold")
      ) +
      facet_wrap(~ Cidade, ncol = 1, scales = "free_y")
    
    return(p)
  }

  paleta_sudeste <- c("SaoCarlos" = "#2b5c8f", "BeloHorizonte" = "#d95f02", "Vitoria" = "#7570b3")
  paleta_norte   <- c("Belem" = "#e7298a", "Manaus" = "#66a61e", "RioBranco" = "#e6ab02")
  paleta_sul     <- c("Torres" = "#1b9e77", "Florianopolis" = "#a6761d", "Londrina" = "#666666")

  p_sudeste <- gerar_grafico_regiao(dados_completos, "Sudeste", paleta_sudeste)
  p_norte   <- gerar_grafico_regiao(dados_completos, "Norte", paleta_norte)
  p_sul     <- gerar_grafico_regiao(dados_completos, "Sul", paleta_sul)

  print(p_sudeste)
  print(p_norte)
  print(p_sul)
}

# 6. AJUSTE DOS MODELOS SARIMA E EXTRAÇÃO DE COEFFICIENTES PI ---------------

cat("\n--- Ajustando modelos SARIMA e extraindo coeficientes pi (AR-infinito) ---\n")

m_trunc <- 363  # Truncamento m = 363

fits_sarima <- list()
ordens_sarima <- list()

for (cid in names(series_limpas)) {
  x <- series_limpas[[cid]]
  
  fit_auto <- forecast::auto.arima(x, seasonal = TRUE, stepwise = TRUE, approximation = FALSE)
  fit_obj  <- fit_ar_infinito(x, fit_obj = fit_auto, m = m_trunc)
  
  fits_sarima[[cid]] <- fit_obj
  
  arma_vec <- fit_auto$arma
  ordens_sarima[[cid]] <- sprintf("SARIMA(%d,%d,%d)(%d,%d,%d)[%d]",
                                  arma_vec[1], arma_vec[6], arma_vec[2],
                                  arma_vec[3], arma_vec[7], arma_vec[4],
                                  arma_vec[5])
  
  cat(sprintf("%-15s -> Modelo Ajustado: %s\n", cid, ordens_sarima[[cid]]))
}

# --------------------------------------

# Verificando as saídas do modelo

# 6.1 SAÍDAS COMPLETAS DOS MODELOS SARIMA -------------------------------

cat("\n============================================\n")
cat("       RESULTADOS DOS MODELOS SARIMA\n")
cat("============================================\n")

for (cid in names(fits_sarima)) {
  
  fit <- fits_sarima[[cid]]$fit
  
  cat("\n\n============================================\n")
  cat("CIDADE:", cid, "\n")
  cat("MODELO:", ordens_sarima[[cid]], "\n")
  cat("============================================\n")
  
  # Resumo do modelo
  print(fit)
  
  # Coeficientes estimados
  cat("\n--- Coeficientes estimados ---\n")
  print(coef(fit))
  
  # Erros-padrão
  cat("\n--- Erros-padrão dos parâmetros ---\n")
  print(sqrt(diag(vcov(fit))))
  
  n <- length(residuals(fit))
  k <- length(coef(fit)) + 1  # parâmetros estimados + variância
  
  aicc <- AIC(fit) + (2 * k * (k + 1)) / (n - k - 1)
  
  # Critérios de informação
  cat("\n--- Critérios de informação ---\n")
  cat("AIC:  ", AIC(fit), "\n")
  cat("AICc: ", aicc, "\n")
  cat("BIC:  ", BIC(fit), "\n")
  
  # Diagnóstico dos resíduos
  cat("\n--- Diagnóstico dos resíduos ---\n")
  print(Box.test(
    residuals(fit),
    lag = 24,
    type = "Ljung-Box",
    fitdf = length(coef(fit))
  ))
}

# Diagnóstico gráfico dos modelos SARIMA

for (cid in names(fits_sarima)) {
  
  fit <- fits_sarima[[cid]]$fit
  
  forecast::checkresiduals(
    fit,
    main = paste("Diagnóstico SARIMA -", cid)
  )
}

# ---------------------------------------------------------------

if (length(fits_sarima) > 0) {
  pi_matrix <- t(sapply(fits_sarima, function(f) f$pi))
  rownames(pi_matrix) <- names(fits_sarima)

  # 7. MATRIZ DE DISTANCIAS AR, TESTE DE SIGNIFICANCIA E ALGORITMO BEA --------

  cat("\n--- Calculando Matriz de Distâncias AR ---\n")
  dist_ar_mat <- as.matrix(ar_dist_matrix(pi_matrix))
  print(round(dist_ar_mat, 4))

  cat("\n--- Calculando Matriz Binária de Significância (alpha = 0.05) ---\n")
  B_mat <- build_binary_matrix(fits_sarima, alpha = 0.05)
  print(B_mat)

  cat("\n--- Reordenamento em Bloco-Diagonal via Algoritmo BEA ---\n")
  bea_res <- apply_bea(B_mat)
  cat("Matriz Reordenada pelo BEA:\n")
  print(bea_res$matrix)

  # 8. CLUSTERIZACAO E ALOCAÇÃO DAS CIDADES (K = 3 REGIOES) -------------------

  cat("\n--- Clusterização em k = 3 grupos (Regiões Esperadas) ---\n")

  labels_reais <- cidades_info$Regiao
  names(labels_reais) <- cidades_info$Cidade

  # Algoritmos de Clusterização
  km_res  <- ar_kmeans(pi_matrix, k = 3)
  pam_res <- ar_kmedoids(ar_dist_matrix(pi_matrix), k = 3)

  # Agrupamento Hierárquico
  dist_ar <- ar_dist_matrix(pi_matrix)
  hc_ar   <- hclust(dist_ar, method = "ward.D2")
  hc_cut  <- cutree(hc_ar, k = 3)

  # Tabela detalhada da alocação de cada cidade nos clusters
  tabela_grupos <- data.frame(
    Cidade = rownames(pi_matrix),
    Regiao_Real = labels_reais[rownames(pi_matrix)],
    Grupo_KMeans = km_res$cluster,
    Grupo_KMedoides = pam_res$clustering,
    Grupo_Hierarquico = hc_cut,
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  cat("\n=========================================================\n")
  cat("     MAPEAMENTO FINAL DE CADA CIDADE NOS GRUPOS (k = 3)    \n")
  cat("=========================================================\n")
  print(tabela_grupos)
  cat("=========================================================\n\n")

  # Matrizes de Contingência comparando os métodos com as regiões reais
  cat("Matriz de Contingência: k-médias vs. Região Real:\n")
  print(table(Regiao_Real = tabela_grupos$Regiao_Real, Cluster_KMeans = tabela_grupos$Grupo_KMeans))

  cat("\nMatriz de Contingência: k-medóides (PAM) vs. Região Real:\n")
  print(table(Regiao_Real = tabela_grupos$Regiao_Real, Cluster_KMedoids = tabela_grupos$Grupo_KMedoides))

  cat("\nMatriz de Contingência: Hierárquico (Ward) vs. Região Real:\n")
  print(table(Regiao_Real = tabela_grupos$Regiao_Real, Cluster_Hierarquico = tabela_grupos$Grupo_Hierarquico))

  # 8.1 DENDROGRAMA -----------------------------------------------------------

  cat("\n--- Gerando Dendrograma das Séries ---\n")

  par(mar = c(5, 4, 4, 2) + 0.1)
  plot(hc_ar, 
       main = "Dendrograma das Séries de Temperatura (Distância AR)",
       sub = "Agrupamento Hierárquico via Método de Ward.D2",
       xlab = "Cidades", 
       ylab = "Distância Autorregressiva (d_AR)",
       hang = -1, 
       col = "#1b2a4a", 
       lwd = 2,
       cex = 0.9)

  rect.hclust(hc_ar, k = 3, border = c("#2b5c8f", "#1b9e77", "#d95f02"))

  if (requireNamespace("dendextend", quietly = TRUE)) {
    suppressMessages(library(dendextend))
    dend <- as.dendrogram(hc_ar)
    dend <- color_branches(dend, k = 3, col = c("#2b5c8f", "#1b9e77", "#d95f02"))
    dend <- color_labels(dend, k = 3, col = c("#2b5c8f", "#1b9e77", "#d95f02"))
    labels_cex(dend) <- 1.0
    
    plot(dend, 
         main = "Dendrograma Colorido por Agrupamento Regional", 
         ylab = "Distância AR")
  }

  # 9. REGRA DISCRIMINANTE ENTRE REGIOES ---------------------------------------

  cat("\n--- Análise Discriminante usando Medóides Regionais ---\n")

  medoide_regional <- function(fits_sub) {
    pim <- t(sapply(fits_sub, function(f) f$pi))
    d <- as.matrix(ar_dist_matrix(pim))
    idx <- which.min(rowSums(d))
    fits_sub[[idx]]
  }

  sudeste_cidades <- cidades_info$Cidade[cidades_info$Regiao == "Sudeste"]
  sul_cidades     <- cidades_info$Cidade[cidades_info$Regiao == "Sul"]

  fits_sudeste <- fits_sarima[intersect(names(fits_sarima), sudeste_cidades)]
  fits_sul     <- fits_sarima[intersect(names(fits_sarima), sul_cidades)]

  if (length(fits_sudeste) > 0 && length(fits_sul) > 0) {
    med_sudeste <- medoide_regional(fits_sudeste)
    med_sul     <- medoide_regional(fits_sul)

    cat("Medóide da Região Sudeste:", names(fits_sudeste)[which(sapply(fits_sudeste, function(f) identical(f, med_sudeste)))], "\n")
    cat("Medóide da Região Sul:    ", names(fits_sul)[which(sapply(fits_sul, function(f) identical(f, med_sul)))], "\n")

    if ("SaoCarlos" %in% names(fits_sarima)) {
      disc_sc <- ar_discriminant(fits_sarima[["SaoCarlos"]], pi0 = med_sudeste$pi, pi1 = med_sul$pi)
      cat("\nAnálise Discriminante para São Carlos (H0 = Sudeste vs H1 = Sul):\n")
      print(disc_sc)
    }
  }
}
