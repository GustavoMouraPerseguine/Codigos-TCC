## =============================================================================
## SIMULACAO: impacto de outliers na distancia AR, na clusterizacao e na
##            classificacao de series temporais (TCC - Gustavo Perseguine)
## =============================================================================
source("C:/Users/Administrador/Desktop/TGA_Gustavo/TGB/ar_distance_core.R")
set.seed(2026)

## -----------------------------------------------------------------------
## 1. Funcao para inserir outliers aditivos (AO) em uma serie
## -----------------------------------------------------------------------
#' @param x serie original
#' @param n_out numero de outliers a inserir
#' @param magnitude tamanho do outlier, em multiplos do desvio-padrao da serie
#' @param seed opcional, para reprodutibilidade da escolha das posicoes
insert_outliers <- function(x, n_out = 2, magnitude = 6, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- length(x)
  pos <- sample(seq(10, n - 10), n_out)  # evita extremos da serie
  sd_x <- sd(x)
  x_out <- x
  sinal <- sample(c(-1, 1), n_out, replace = TRUE)
  x_out[pos] <- x_out[pos] + sinal * magnitude * sd_x
  list(serie = x_out, posicoes = pos, sinais = sinal)
}

## -----------------------------------------------------------------------
## 2. Cenario de simulacao: k grupos de series ARIMA com estruturas
##    distintas, comparando resultados com e sem outliers
## -----------------------------------------------------------------------

simular_grupo <- function(n_series, n_obs, ar = NULL, ma = NULL, d = 0) {
  replicate(n_series,
            as.numeric(arima.sim(model = list(ar = ar, ma = ma, order = c(length(ar), d, length(ma))),
                                 n = n_obs)),
            simplify = FALSE)
}

## Definicao de 3 grupos "verdadeiros" com estruturas temporais distintas
# Variar o numero de observações: 100, 200 e 500
n_obs <- 50

# Variando o numero de séries pra verificar mudança
grupo_A <- simular_grupo(4, n_obs, ar = NULL)     # AR(1) com phi = 0 (ruido branco)
grupo_B <- simular_grupo(4, n_obs, ar = 0.5)      # AR(1) com phi = 0.5
grupo_C <- simular_grupo(4, n_obs, ma = 0.9)      # MA(1) com theta = 0.9

# Variando o numero de séries pra verificar mudança
#grupo_A <- simular_grupo(10, n_obs, ar = NULL)     # AR(1) com phi = 0 (ruido branco)
#grupo_B <- simular_grupo(10, n_obs, ar = 0.5)      # AR(1) com phi = 0.5
#grupo_C <- simular_grupo(10, n_obs, ma = 0.9)      # MA(1) com theta = 0.9

# Variando o numero de séries pra verificar mudança
# grupo_A <- simular_grupo(30, n_obs, ar = NULL)     # AR(1) com phi = 0 (ruido branco)
# grupo_B <- simular_grupo(30, n_obs, ar = 0.5)      # AR(1) com phi = 0.5
# grupo_C <- simular_grupo(30, n_obs, ma = 0.9)      # MA(1) com theta = 0.9

# Variando o numero de séries pra verificar mudança
#grupo_A <- simular_grupo(50, n_obs, ar = NULL)     # AR(1) com phi = 0 (ruido branco)
#grupo_B <- simular_grupo(50, n_obs, ar = 0.5)      # AR(1) com phi = 0.5
#grupo_C <- simular_grupo(50, n_obs, ma = 0.9)      # MA(1) com theta = 0.9

series_limpas <- c(grupo_A, grupo_B, grupo_C)
labels_verdadeiros <- rep(c("A", "B", "C"), each = 4) # mudar conforme muda num de séries
names(series_limpas) <- paste0(labels_verdadeiros, seq_along(series_limpas))
names(labels_verdadeiros) <- names(series_limpas)

## -----------------------------------------------------------------------
## Grafico: todas as series limpas sobrepostas em um unico painel,
## coloridas por classe
## -----------------------------------------------------------------------

library(ggplot2)

# Organizar as series em formato longo
dados_long <- do.call(
  rbind,
  lapply(seq_along(series_limpas), function(i) {
    data.frame(
      tempo = seq_along(series_limpas[[i]]),
      valor = series_limpas[[i]],
      serie = names(series_limpas)[i],
      classe = labels_verdadeiros[i]
    )
  })
)

# Grafico
p1 <- ggplot(
  dados_long,
  aes(
    x = tempo,
    y = valor,
    group = serie,
    color = classe
  )
) +
  geom_line(linewidth = 0.6, alpha = 0.75) +
  scale_color_manual(
    values = c(
      "A" = "#2166ac",
      "B" = "#b2182b",
      "C" = "#1b7837"
    ),
    labels = c(
      "A" = "Grupo A (AR(1) com phi = 0)",
      "B" = "Grupo B (AR(1) com phi = 0.5)",
      "C" = "Grupo C (MA(1) com theta = 0.9)"
    )
  ) +
  labs(
    title = "Séries temporais simuladas",
    subtitle = "12 séries: 4 do grupo A, 4 do B e 4 do grupo C",
    x = "Tempo (pontos amostrados)",
    y = "Valor da série",
    color = "Classe"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "bottom"
  )

p1

# =============================================================================
# GRÁFICO DAS SÉRIES TEMPORAIS POR PROCESSO GERADOR
# Simulação: simulacao_outliers_2
# =============================================================================


# 1. Carregar a biblioteca
library(ggplot2)


# =============================================================================
# 2. Criar rótulos descritivos para os painéis
# =============================================================================

dados_long$classe_rotulo <- factor(
  dados_long$classe,
  
  levels = c("A", "B", "C"),
  
  labels = c(
    "Grupo A: AR(1) com phi = 0",
    "Grupo B: AR(1) com phi = 0.5",
    "Grupo C: MA(1) com theta = 0.9"
  )
)


# =============================================================================
# 3. Construir o gráfico com três painéis
# =============================================================================

p_facets <- ggplot(
  dados_long,
  aes(
    x = tempo,
    y = valor,
    group = serie,
    color = classe_rotulo
  )
) +
  
  # Adicionar as linhas das séries temporais
  geom_line(
    linewidth = 0.5,
    alpha = 0.7
  ) +
  
  # Separar os grupos em três painéis empilhados
  facet_wrap(
    ~ classe_rotulo,
    ncol = 1,
    scales = "fixed"
  ) +
  
  # Definir as cores correspondentes a cada processo gerador
  scale_color_manual(
    values = c(
      "Grupo A: AR(1) com phi = 0" = "#2166ac",
      "Grupo B: AR(1) com phi = 0.5" = "#b2182b",
      "Grupo C: MA(1) com theta = 0.9" = "#1b7837"
    )
  ) +
  
  # Adicionar títulos e rótulos dos eixos
  labs(
    title = "Séries Temporais Simuladas por Processo Gerador",
    x = "Tempo",
    y = "Valor da série"
  ) +
  
  # Aplicar tema visual
  theme_minimal(base_size = 12) +
  
  theme(
    # Remover legenda, pois os títulos dos painéis identificam os grupos
    legend.position = "none",
    
    # Formatação dos títulos dos painéis
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    
    # Formatação do fundo dos títulos dos painéis
    strip.background = element_rect(
      fill = "#f0f0f0",
      color = NA
    ),
    
    # Remover linhas de grade secundárias
    panel.grid.minor = element_blank()
  )


# =============================================================================
# 4. Exibir o gráfico
# =============================================================================

print(p_facets)

## Versao com outliers (2 outliers de magnitude 6*sd em cada serie)
series_outlier <- lapply(seq_along(series_limpas), function(i) {
  insert_outliers(series_limpas[[i]], n_out = 2, magnitude = 6, seed = 100 + i)$serie
})
names(series_outlier) <- names(series_limpas)

## Ordens ARIMA "verdadeiras" usadas no ajuste (na pratica, seriam
## selecionadas por AIC/BIC; aqui usamos as ordens geradoras para isolar
## o efeito do outlier na ESTIMACAO, e nao na escolha de ordem)
# mudar conforme o num de series muda
ordens <- c(rep(list(c(1, 0, 0)), 4), rep(list(c(1, 0, 0)), 4), rep(list(c(0, 0, 1)), 4))
names(ordens) <- names(series_limpas)

m_trunc <- 10  # truncamento dos coeficientes pi

# =============================================================================
# GRÁFICO DAS SÉRIES TEMPORAIS COM OUTLIERS ADITIVOS
# Simulação: simulacao_outliers_2
# =============================================================================


# 1. Carregar a biblioteca
library(ggplot2)


# =============================================================================
# 2. Estruturar os dados das séries com outliers em formato longo
# =============================================================================

dados_outlier_long <- do.call(
  rbind,
  lapply(seq_along(series_outlier), function(i) {
    
    data.frame(
      tempo  = seq_along(series_outlier[[i]]),
      valor  = series_outlier[[i]],
      serie  = names(series_outlier)[i],
      classe = labels_verdadeiros[i]
    )
  })
)


# =============================================================================
# 3. Formatar os rótulos descritivos de cada grupo
# =============================================================================

dados_outlier_long$classe_rotulo <- factor(
  dados_outlier_long$classe,
  
  levels = c("A", "B", "C"),
  
  labels = c(
    "Grupo A: AR(1) com phi = 0",
    "Grupo B: AR(1) com phi = 0.5",
    "Grupo C: MA(1) com theta = 0.9"
  )
)


# =============================================================================
# 4. Construir o gráfico com três painéis
# =============================================================================

p_outliers_apenas <- ggplot(
  dados_outlier_long,
  aes(
    x = tempo,
    y = valor,
    group = serie,
    color = classe_rotulo
  )
) +
  
  # Adicionar as linhas das séries temporais
  geom_line(
    linewidth = 0.5,
    alpha = 0.75
  ) +
  
  # Separar os grupos em três painéis empilhados
  # Cada painel representa um processo gerador
  facet_wrap(
    ~ classe_rotulo,
    ncol = 1,
    scales = "fixed"
  ) +
  
  # Definir as cores correspondentes a cada processo gerador
  scale_color_manual(
    values = c(
      "Grupo A: AR(1) com phi = 0" = "#2166ac",
      "Grupo B: AR(1) com phi = 0.5" = "#b2182b",
      "Grupo C: MA(1) com theta = 0.9" = "#1b7837"
    )
  ) +
  
  # Adicionar títulos e rótulos dos eixos
  labs(
    title = "Séries Temporais Simuladas com Outliers Aditivos",
    x = "Tempo",
    y = "Valor da série"
  ) +
  
  # Aplicar tema visual
  theme_minimal(base_size = 12) +
  
  theme(
    # Remover legenda, pois cada painel possui título próprio
    legend.position = "none",
    
    # Formatação dos títulos dos painéis
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    
    # Formatação do fundo dos títulos dos painéis
    strip.background = element_rect(
      fill = "#f0f0f0",
      color = NA
    ),
    
    # Remover linhas de grade secundárias
    panel.grid.minor = element_blank()
  )


# =============================================================================
# 5. Exibir o gráfico
# =============================================================================

print(p_outliers_apenas)

# =============================================================================
# GRÁFICO COMPARATIVO: SÉRIES LIMPAS VS. SÉRIES COM OUTLIERS
# =============================================================================

# Carregar biblioteca
library(ggplot2)


# -----------------------------------------------------------------------------
# 1. ESTRUTURAR OS DADOS DAS SÉRIES LIMPAS EM FORMATO LONGO
# -----------------------------------------------------------------------------

dados_limpo <- do.call(
  rbind,
  lapply(seq_along(series_limpas), function(i) {
    
    data.frame(
      tempo = seq_along(series_limpas[[i]]),
      valor = series_limpas[[i]],
      serie = names(series_limpas)[i],
      classe = labels_verdadeiros[i],
      cenario = "Séries Limpas"
    )
    
  })
)


# -----------------------------------------------------------------------------
# 2. ESTRUTURAR OS DADOS DAS SÉRIES COM OUTLIERS EM FORMATO LONGO
# -----------------------------------------------------------------------------

dados_outlier <- do.call(
  rbind,
  lapply(seq_along(series_outlier), function(i) {
    
    data.frame(
      tempo = seq_along(series_outlier[[i]]),
      valor = series_outlier[[i]],
      serie = names(series_outlier)[i],
      classe = labels_verdadeiros[i],
      cenario = "Com Outliers (2 AO, 6σ)"
    )
    
  })
)


# -----------------------------------------------------------------------------
# 3. COMBINAR OS DOIS CENÁRIOS EM UM ÚNICO DATA FRAME
# -----------------------------------------------------------------------------

dados_comparacao <- rbind(
  dados_limpo,
  dados_outlier
)


# -----------------------------------------------------------------------------
# 4. AJUSTAR OS FATORES E FORMATAR OS RÓTULOS DOS GRUPOS
# -----------------------------------------------------------------------------

# Definir a ordem de apresentação dos cenários
dados_comparacao$cenario <- factor(
  dados_comparacao$cenario,
  levels = c(
    "Séries Limpas",
    "Com Outliers (2 AO, 6σ)"
  )
)


# Criar rótulos descritivos para os grupos
dados_comparacao$classe_rotulo <- factor(
  dados_comparacao$classe,
  levels = c("A", "B", "C"),
  labels = c(
    "Grupo A: AR(1), φ = 0",
    "Grupo B: AR(1), φ = 0,5",
    "Grupo C: MA(1), θ = 0,9"
  )
)


# -----------------------------------------------------------------------------
# 5. CONSTRUIR O GRÁFICO COMPARATIVO
# -----------------------------------------------------------------------------

p_comparativo <- ggplot(
  dados_comparacao,
  aes(
    x = tempo,
    y = valor,
    group = serie,
    color = classe_rotulo
  )
) +
  
  # Adicionar as linhas das séries temporais
  geom_line(
    linewidth = 0.45,
    alpha = 0.75
  ) +
  
  # Criar matriz de painéis:
  # Linhas = Processos geradores (A, B e C)
  # Colunas = Cenários (Séries limpas e séries com outliers)
  facet_grid(
    classe_rotulo ~ cenario,
    scales = "fixed"
  ) +
  
  # Definir as cores dos processos geradores
  scale_color_manual(
    values = c(
      "Grupo A: AR(1), φ = 0" = "#2166ac",
      "Grupo B: AR(1), φ = 0,5" = "#b2182b",
      "Grupo C: MA(1), θ = 0,9" = "#1b7837"
    )
  ) +
  
  # Adicionar título, subtítulo e rótulos dos eixos
  labs(
    title = "Comparação do Impacto de Outliers Aditivos por Processo Gerador",
    x = "Tempo",
    y = "Valor da série"
  ) +
  
  # Aplicar tema visual
  theme_minimal(base_size = 11) +
  
  theme(
    # Remover legenda, pois os painéis já identificam os grupos
    legend.position = "none",
    
    # Formatação dos títulos dos painéis
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    
    # Formatação do fundo dos títulos dos painéis
    strip.background = element_rect(
      fill = "#f0f0f0",
      color = NA
    ),
    
    # Remover linhas de grade secundárias
    panel.grid.minor = element_blank(),
    
    # Espaçamento entre os painéis
    panel.spacing = unit(0.8, "lines")
  )


# -----------------------------------------------------------------------------
# 6. EXIBIR O GRÁFICO
# -----------------------------------------------------------------------------

print(p_comparativo)

## -----------------------------------------------------------------------
## 3. Ajuste ARIMA + coeficientes pi, para os dois cenarios (limpo x outlier)
## -----------------------------------------------------------------------
ajustar_todas <- function(series_list, ordens_list, m) {
  fits <- vector("list", length(series_list))
  names(fits) <- names(series_list)
  for (nm in names(series_list)) {
    fits[[nm]] <- tryCatch(
      fit_ar_infinito(series_list[[nm]], order = ordens_list[[nm]], m = m),
      error = function(e) NULL
    )
  }
  fits[!sapply(fits, is.null)]
}

cat("Ajustando modelos (series limpas)...\n")
fits_limpo <- ajustar_todas(series_limpas, ordens, m_trunc)

pim <- t(sapply(fits_limpo, function(f) f$pi))
D <- as.matrix(ar_dist_matrix(pim))
g <- labels_verdadeiros[rownames(pim)]
dentro <- function(G) { M <- D[g == G, g == G]; mean(M[upper.tri(M)]) }
c(dentro_A = dentro("A"), dentro_B = dentro("B"), dentro_C = dentro("C"),
  entre_A_B = mean(D[g == "A", g == "B"]))

cat("Ajustando modelos (series com outliers)...\n")
fits_outlier <- ajustar_todas(series_outlier, ordens, m_trunc)

# ============================================================
# Estruturação dos coeficientes pi das séries - Gráficos 3D
# ============================================================

# 1. Séries LIMPAS
df_pi_limpo <- do.call(rbind, lapply(seq_along(fits_limpo), function(i) {
  
  nm <- names(fits_limpo)[i]
  pi_vec <- fits_limpo[[nm]]$pi
  
  data.frame(
    serie   = nm,
    classe  = labels_verdadeiros[nm],
    pi1     = pi_vec[1],
    pi2     = pi_vec[2],
    pi3     = pi_vec[3],
    cenario = "Limpo"
  )
}))


# 2. Séries COM OUTLIERS
df_pi_outlier <- do.call(rbind, lapply(seq_along(fits_outlier), function(i) {
  
  nm <- names(fits_outlier)[i]
  pi_vec <- fits_outlier[[nm]]$pi
  
  data.frame(
    serie   = nm,
    classe  = labels_verdadeiros[nm],
    pi1     = pi_vec[1],
    pi2     = pi_vec[2],
    pi3     = pi_vec[3],
    cenario = "Com Outlier"
  )
}))


# 3. Visualizar os resultados
head(df_pi_limpo)
head(df_pi_outlier)

# Opção A: Gráfico 3D Estático (scatterplot3d)

# ============================================================
# Gráfico 3D dos coeficientes autorregressivos das séries
# ============================================================

# 1. Instalar e carregar o pacote
if (!require(scatterplot3d)) {
  install.packages("scatterplot3d")
  library(scatterplot3d)
} else {
  library(scatterplot3d)
}


# 2. Configuração de cores e símbolos para os grupos A, B e C
cores <- c(
  "A" = "#2166ac",
  "B" = "#b2182b",
  "C" = "#1b7837"
)

formatos <- c(
  "A" = 16,  # Círculo
  "B" = 17,  # Triângulo
  "C" = 18   # Losango
)


# ============================================================
# 3. Gráfico 3D para as séries LIMPAS
# ============================================================

# Configuração gráfica
par(
  mfrow = c(1, 1),
  mar = c(5, 4, 4, 2) + 0.1
)

# Construção do gráfico 3D
s3d <- scatterplot3d(
  x = df_pi_limpo$pi1,
  y = df_pi_limpo$pi2,
  z = df_pi_limpo$pi3,
  
  color = cores[df_pi_limpo$classe],
  pch = formatos[df_pi_limpo$classe],
  cex.symbols = 1.2,
  
  grid = TRUE,
  box = TRUE,
  angle = 55,  # Ângulo de rotação da câmera
  
  main = expression(
    paste(
      "Espaço 3D dos Coeficientes Autorregressivos (",
      hat(pi)[1], ", ",
      hat(pi)[2], ", ",
      hat(pi)[3], ")"
    )
  ),
  
  xlab = expression(hat(pi)[1]),
  ylab = expression(hat(pi)[2]),
  zlab = expression(hat(pi)[3])
)


# 4. Adicionar legenda explicativa
legend(
  "topleft",
  bty = "n",
  
  legend = c(
    "Grupo A: AR(1) com phi = 0",
    "Grupo B: AR(1) com phi = 0,5",
    "Grupo C: MA(1) com theta = 0,9"
  ),
  
  col = cores,
  pch = formatos,
  pt.cex = 1.3
)

# Opção B: Gráfico 3D Interativo (plotly) — Ideal para Exploração Visual no RStudio

# ============================================================
# Gráfico 3D interativo dos coeficientes autorregressivos
# ============================================================

# 1. Instalar e carregar o pacote
if (!require(plotly)) {
  install.packages("plotly")
  library(plotly)
} else {
  library(plotly)
}


# 2. Rotular os grupos para o gráfico
df_pi_limpo$grupo_nome <- factor(
  df_pi_limpo$classe,
  levels = c("A", "B", "C"),
  labels = c(
    "Grupo A: AR(1) com phi = 0",
    "Grupo B: AR(1) com phi = 0,5",
    "Grupo C: MA(1) com theta = 0,9"
  )
)


# ============================================================
# 3. Construção do gráfico 3D interativo
# ============================================================

fig_3d <- plot_ly(
  data = df_pi_limpo,
  
  x = ~pi1,
  y = ~pi2,
  z = ~pi3,
  
  color = ~grupo_nome,
  colors = c(
    "#2166ac",
    "#b2182b",
    "#1b7837"
  ),
  
  type = "scatter3d",
  mode = "markers",
  
  text = ~paste(
    "Série:", serie,
    "<br>Grupo:", grupo_nome
  ),
  
  hoverinfo = "text",
  
  marker = list(
    size = 5,
    opacity = 0.85
  )
) %>%
  
  # 4. Configuração do layout
  layout(
    title = list(
      text = "**Representação 3D dos Coeficientes π (Séries Limpas)**"
    ),
    
    scene = list(
      xaxis = list(title = "π₁"),
      yaxis = list(title = "π₂"),
      zaxis = list(title = "π₃")
    ),
    
    legend = list(
      title = list(text = "**Processo**")
    )
  )


# ============================================================
# 5. Exibir o gráfico no Viewer do RStudio
# ============================================================

fig_3d

# Opção C: Comparação 3D Lado a Lado (Limpo vs. Outlier no plotly)

# ============================================================
# COMPARAÇÃO 3D DOS COEFICIENTES AUTORREGRESSIVOS (OPÇÃO C)
# Séries limpas vs. séries com outliers
# ============================================================

# 1. Carregar o pacote
library(plotly)


# ============================================================
# 2. Função auxiliar para extrair os três primeiros
#    coeficientes pi das séries
# ============================================================

extrair_pi3 <- function(fits_list, cenario_nome) {
  
  do.call(rbind, lapply(seq_along(fits_list), function(i) {
    
    nm <- names(fits_list)[i]
    pi_vec <- fits_list[[nm]]$pi
    
    data.frame(
      serie   = nm,
      classe  = labels_verdadeiros[nm],
      pi1     = pi_vec[1],
      pi2     = pi_vec[2],
      pi3     = pi_vec[3],
      cenario = cenario_nome,
      
      stringsAsFactors = FALSE
    )
  }))
}


# ============================================================
# 3. Criar os data frames para cada cenário
# ============================================================

# Séries limpas
df_pi_limpo <- extrair_pi3(
  fits_limpo,
  "Limpo"
)

# Séries com outliers
df_pi_outlier <- extrair_pi3(
  fits_outlier,
  "Com Outlier"
)


# ============================================================
# 4. Unir os dados dos dois cenários
# ============================================================

df_todos_pi <- rbind(
  df_pi_limpo,
  df_pi_outlier
)


# ============================================================
# 5. Identificar e formatar os rótulos dos grupos
# ============================================================

df_todos_pi$grupo_nome <- factor(
  df_todos_pi$classe,
  
  levels = c("A", "B", "C"),
  
  labels = c(
    "Grupo A: AR(1) com phi = 0",
    "Grupo B: AR(1) com phi = 0,5",
    "Grupo C: MA(1) com theta = 0,9"
  )
)


# ============================================================
# 6. Construção do gráfico 3D comparativo no Plotly
# ============================================================

fig_3d_comp <- plot_ly(
  data = df_todos_pi,
  
  x = ~pi1,
  y = ~pi2,
  z = ~pi3,
  
  # Cores para identificar os grupos
  color = ~grupo_nome,
  
  colors = c(
    "#2166ac",
    "#b2182b",
    "#1b7837"
  ),
  
  # Símbolos para identificar os cenários
  symbol = ~cenario,
  symbols = c("circle", "diamond"),
  # Círculo = Limpo; Losango = Com Outlier
  
  type = "scatter3d",
  mode = "markers",
  
  # Informações exibidas ao passar o cursor
  text = ~paste(
    "**Série:**", serie,
    "<br>**Cenário:**", cenario,
    "<br>**Grupo:**", grupo_nome
  ),
  
  hoverinfo = "text",
  
  # Configuração dos pontos
  marker = list(
    size = 5,
    opacity = 0.8
  )
) %>%
  
  # ==========================================================
# 7. Configuração do layout
# ==========================================================

layout(
  title = list(
    text = "**Deslocamento dos Pontos em 3D devido aos Outliers**"
  ),
  
  scene = list(
    xaxis = list(title = "π₁"),
    yaxis = list(title = "π₂"),
    zaxis = list(title = "π₃")
  )
)


# ============================================================
# 8. Exibir o gráfico comparativo
# ============================================================

fig_3d_comp

## -----------------------------------------------------------------------
## 4. Comparacao dos coeficientes pi estimados: limpo vs. outlier
## -----------------------------------------------------------------------
comparar_pi <- function(fits_limpo, fits_outlier) {
  nm <- intersect(names(fits_limpo), names(fits_outlier))
  data.frame(
    serie = nm,
    dist_pi_limpo_vs_outlier = sapply(nm, function(x)
      sqrt(ar_distance2(fits_limpo[[x]]$pi, fits_outlier[[x]]$pi)))
  )
}
tab_impacto <- comparar_pi(fits_limpo, fits_outlier)
cat("\n--- Impacto do outlier nos coeficientes pi (por serie) ---\n")
print(tab_impacto)

# =============================================================================
# 4. COMPARAÇÃO DOS COEFICIENTES PI (SEM OUTLIER VS. COM OUTLIER)
# =============================================================================

cat("\n--- Seção 4: Tabela de Coeficientes Pi (Limpo vs. Outlier) ---\n")


# -----------------------------------------------------------------------------
# Função para construir a tabela detalhada de coeficientes pi
# para uma série específica
#
# @param fits_limpo Lista com ajustes das séries limpas
# @param fits_outlier Lista com ajustes das séries com outliers
# @param serie_nome Identificador da série (ex: "B8")
# -----------------------------------------------------------------------------

tabela_detalhada_pi <- function(fits_limpo, fits_outlier,
                                serie_nome = "C9") {
  
  # Verificar se a série existe nos dois conjuntos de modelos
  if (!serie_nome %in% names(fits_limpo) ||
      !serie_nome %in% names(fits_outlier)) {
    
    stop(paste(
      "Série", serie_nome,
      "não encontrada nos modelos ajustados."
    ))
  }
  
  # Extrair os coeficientes pi
  pi_limpo <- fits_limpo[[serie_nome]]$pi
  pi_outlier <- fits_outlier[[serie_nome]]$pi
  
  # Número de coeficientes
  m <- length(pi_limpo)
  
  # Calcular a diferença entre os coeficientes
  diferenca <- pi_limpo - pi_outlier
  
  # Construir a tabela detalhada
  tab <- data.frame(
    Defasagem_j = 1:m,
    pi_sem_outlier = round(pi_limpo, 6),
    pi_com_outlier = round(pi_outlier, 6),
    diferenca = round(diferenca, 6)
  )
  
  # Calcular a distância autorregressiva euclidiana
  dist_euclidiana <- sqrt(sum(diferenca^2))
  
  # Retornar os resultados
  return(list(
    tabela = tab,
    distancia = dist_euclidiana,
    serie = serie_nome
  ))
}


# -----------------------------------------------------------------------------
# 1. GERAR A TABELA DETALHADA PARA A SÉRIE B8
# -----------------------------------------------------------------------------

res_C9 <- tabela_detalhada_pi(
  fits_limpo,
  fits_outlier,
  serie_nome = "C9"
)

# Exibir a tabela
cat(
  paste0(
    "\n=== TABELA DETALHADA DE COEFICIENTES PI - SÉRIE: ",
    res_C9$serie,
    " ===\n"
  )
)

print(res_C9$tabela, row.names = FALSE)

# Exibir a distância autorregressiva
cat(
  paste0(
    "\nDistância Autorregressiva d(pi_limpo, pi_outlier) = ",
    round(res_C9$distancia, 4),
    "\n\n"
  )
)


# -----------------------------------------------------------------------------
# 2. RESUMO GLOBAL DA DISTÂNCIA AUTORREGRESSIVA PARA TODAS AS SÉRIES
# -----------------------------------------------------------------------------

comparar_todas_distancias <- function(fits_limpo, fits_outlier) {
  
  # Identificar as séries presentes nos dois conjuntos
  nm <- intersect(
    names(fits_limpo),
    names(fits_outlier)
  )
  
  # Calcular a distância entre os coeficientes pi de cada série
  tab <- data.frame(
    serie = nm,
    
    dist_pi_limpo_vs_outlier = round(
      sapply(nm, function(x) {
        
        sqrt(
          ar_distance2(
            fits_limpo[[x]]$pi,
            fits_outlier[[x]]$pi
          )
        )
        
      }),
      4
    )
  )
  
  return(tab)
}


# Gerar tabela de impacto global
tab_impacto_global <- comparar_todas_distancias(
  fits_limpo,
  fits_outlier
)


# Exibir os resultados
cat(
  "--- Impacto Global do Outlier na Distância AR (Resumo das Séries) ---\n"
)

print(
  head(tab_impacto_global, 15),
  row.names = FALSE
)

## -----------------------------------------------------------------------
## 5. Matriz binaria (BEA) - cenario limpo vs. cenario com outliers
## -----------------------------------------------------------------------
cat("\n--- Matriz binaria (BEA) - series LIMPAS ---\n")
B_limpo <- build_binary_matrix(fits_limpo, alpha = 0.05)
bea_limpo <- apply_bea(B_limpo)
print(bea_limpo$matrix)

cat("\n--- Matriz binaria (BEA) - series com OUTLIERS ---\n")
B_outlier <- build_binary_matrix(fits_outlier, alpha = 0.05)
bea_outlier <- apply_bea(B_outlier)
print(bea_outlier$matrix)

## -----------------------------------------------------------------------
## 6. Clusterizacao (k-medias e k-medoides), k = 3, e comparacao com os
##    grupos verdadeiros (rotulos A/B/C) usando tabela de contingencia
## -----------------------------------------------------------------------
avaliar_clusterizacao <- function(fits, labels_verdadeiros, k = 3) {
  pim <- t(sapply(fits, function(f) f$pi))
  km  <- ar_kmeans(pim, k = k)
  pam_res <- ar_kmedoids(ar_dist_matrix(pim), k = k)
  list(
    kmeans_tab = table(verdadeiro = labels_verdadeiros[names(fits)], cluster = km$cluster),
    kmedoids_tab = table(verdadeiro = labels_verdadeiros[names(fits)], cluster = pam_res$clustering)
  )
}

cat("\n--- Clusterizacao: series LIMPAS ---\n")
res_limpo <- avaliar_clusterizacao(fits_limpo, labels_verdadeiros, k = 3)
cat("k-medias:\n"); print(res_limpo$kmeans_tab)
cat("k-medoides:\n"); print(res_limpo$kmedoids_tab)

cat("\n--- Clusterizacao: series com OUTLIERS ---\n")
res_outlier <- avaliar_clusterizacao(fits_outlier, labels_verdadeiros, k = 3)
cat("k-medias:\n"); print(res_outlier$kmeans_tab)
cat("k-medoides:\n"); print(res_outlier$kmedoids_tab)

## -----------------------------------------------------------------------
## 7. Regra discriminante: classificar uma nova serie do grupo A entre
##    "A" (H0) e "B" (H1), com e sem outlier na serie de teste
## -----------------------------------------------------------------------
cat("\n--- Regra discriminante (nova serie do grupo A) ---\n")

# medoides de A e B como representantes das hipoteses (abordagem sugerida
# por Corduas & Piccolo, 2008, secao 3.1, para amostras de aprendizagem)
medoide <- function(fits_sub) {
  pim <- t(sapply(fits_sub, function(f) f$pi))
  d <- as.matrix(ar_dist_matrix(pim))
  idx <- which.min(rowSums(d))
  fits_sub[[idx]]
}

fitsA <- fits_limpo[grepl("^A", names(fits_limpo))]
fitsB <- fits_limpo[grepl("^B", names(fits_limpo))]
medA <- medoide(fitsA)
medB <- medoide(fitsB)

nova_serie <- as.numeric(arima.sim(model = list(ar = 0.7), n = n_obs))
nova_outlier <- insert_outliers(nova_serie, n_out = 2, magnitude = 6, seed = 999)$serie

fit_nova <- fit_ar_infinito(nova_serie, order = c(1, 0, 0), m = m_trunc)
fit_nova_out <- fit_ar_infinito(nova_outlier, order = c(1, 0, 0), m = m_trunc)

cat("Sem outlier:\n")
print(ar_discriminant(fit_nova$pi, pi0 = medA$pi, pi1 = medB$pi))
cat("Com outlier:\n")
print(ar_discriminant(fit_nova_out$pi, pi0 = medA$pi, pi1 = medB$pi))

cat("\nSimulacao concluida.\n")

# =============================================================================
# 7. REGRA DISCRIMINANTE E PROBABILIDADES DE ERRO
#    (Seção 3.10 do TCC)
# =============================================================================

cat("\n--- Seção 7: Regra Discriminante e Probabilidades de Erro ---\n")


# -----------------------------------------------------------------------------
# 1. DEFINIR OS MEDOIDES/MODELOS DE REFERÊNCIA PARA H0 E H1
# -----------------------------------------------------------------------------

# Função para identificar o medoide de um grupo de séries
medoide <- function(fits_sub) {
  
  # Extrair os coeficientes pi de cada série
  pim <- t(sapply(fits_sub, function(f) f$pi))
  
  # Calcular a matriz de distâncias autorregressivas
  d <- as.matrix(ar_dist_matrix(pim))
  
  # Identificar o índice do medoide
  idx <- which.min(rowSums(d))
  
  # Retornar o modelo correspondente ao medoide
  fits_sub[[idx]]
}


# Separar os modelos dos grupos A e B (séries limpas)
fitsA <- fits_limpo[grepl("^A", names(fits_limpo))]
fitsB <- fits_limpo[grepl("^B", names(fits_limpo))]


# Identificar os medóides de cada grupo
medA <- medoide(fitsA)  # Referência de H0: Grupo A (AR(1), phi = 0)
medB <- medoide(fitsB)  # Referência de H1: Grupo B (AR(1), phi = 0.5)


# Extrair os coeficientes pi e as matrizes de covariância
pi0 <- medA$pi
pi1 <- medB$pi

Sigma0 <- medA$Sigma
Sigma1 <- medB$Sigma


# -----------------------------------------------------------------------------
# 2. CALCULAR AS PROBABILIDADES ASSINTÓTICAS DE ERRO DE CLASSIFICAÇÃO
#    (Equações 17 e 18 do TCC)
# -----------------------------------------------------------------------------

probs_teoricas <- ar_misclassification_prob(
  pi0 = pi0,
  pi1 = pi1,
  Sigma0 = Sigma0,
  Sigma1 = Sigma1,
  n = n_obs
)


# Exibir as probabilidades teóricas de classificação incorreta
cat("Probabilidades Teóricas de Classificação Incorreta:\n")

cat(
  " Distância d^2(pi0, pi1): ",
  round(probs_teoricas$d2, 6),
  "\n"
)

cat(
  " P(H1 | H0 real): ",
  formatC(
    probs_teoricas$P_H1_given_H0,
    format = "e",
    digits = 4
  ),
  "\n"
)

cat(
  " P(H0 | H1 real): ",
  formatC(
    probs_teoricas$P_H0_given_H1,
    format = "e",
    digits = 4
  ),
  "\n\n"
)


# -----------------------------------------------------------------------------
# 3. GERAR UMA NOVA SÉRIE DE TESTE (GRUPO A), SEM E COM OUTLIER
# -----------------------------------------------------------------------------

# Definir a semente para garantir a reprodutibilidade
set.seed(999)


# Gerar uma nova série do grupo A: AR(1) com phi = 0 (ruído branco)
nova_serie <- as.numeric(
  arima.sim(
    model = list(),
    n = n_obs
  )
)

# Inserir dois outliers na nova série
nova_outlier <- insert_outliers(
  nova_serie,
  n_out = 2,
  magnitude = 6,
  seed = 999
)$serie


# Ajustar os modelos e obter os coeficientes pi da série limpa
# (ordem AR(1), a mesma usada para o grupo A na simulação)
fit_nova <- fit_ar_infinito(
  nova_serie,
  order = c(1, 0, 0),
  m = m_trunc
)


# Ajustar os modelos e obter os coeficientes pi da série com outliers
fit_nova_out <- fit_ar_infinito(
  nova_outlier,
  order = c(1, 0, 0),
  m = m_trunc
)


# -----------------------------------------------------------------------------
# 4. APLICAR A REGRA DISCRIMINANTE
#
#    D = d²(pi_x, pi1) - d²(pi_x, pi0)
#
#    A classificação é realizada com base na distância da série
#    em relação aos modelos de referência H0 e H1.
# -----------------------------------------------------------------------------

# Classificação da série sem outlier
res_limpo <- ar_discriminant(
  fit_nova$pi,
  pi0 = pi0,
  pi1 = pi1
)


# Classificação da série com outlier
res_outlier <- ar_discriminant(
  fit_nova_out$pi,
  pi0 = pi0,
  pi1 = pi1
)


# -----------------------------------------------------------------------------
# 5. EXIBIR OS RESULTADOS DA CLASSIFICAÇÃO
# -----------------------------------------------------------------------------

cat("--- Resultado do Teste de Classificação ---\n")


# Resultados da série sem outlier
cat("SÉRIE SEM OUTLIER:\n")

cat(
  " d^2(pi_x, pi0) =",
  round(res_limpo$d2_H0, 6),
  "\n"
)

cat(
  " d^2(pi_x, pi1) =",
  round(res_limpo$d2_H1, 6),
  "\n"
)

cat(
  " Estatística D =",
  round(res_limpo$D, 6),
  "\n"
)

cat(
  " Classe Atribuída =",
  res_limpo$classe,
  "\n\n"
)


# Resultados da série com outlier
cat("SÉRIE COM OUTLIER:\n")

cat(
  " d^2(pi_x, pi0) =",
  round(res_outlier$d2_H0, 6),
  "\n"
)

cat(
  " d^2(pi_x, pi1) =",
  round(res_outlier$d2_H1, 6),
  "\n"
)

cat(
  " Estatística D =",
  round(res_outlier$D, 6),
  "\n"
)

cat(
  " Classe Atribuída =",
  res_outlier$classe,
  "\n"
)