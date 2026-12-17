## =============================================================================
## METODOLOGIA: Distancia Autorregressiva (AR) com Suporte a SARIMA
##              para Classificacao e Clusterizacao de Series Temporais
## Baseado em:
##   - Corduas, M. e Piccolo, D. (2008). Time series clustering and
##     classification by the autoregressive metric. CSDA, 52(4), 1860-1872.
##   - Piccolo, D. (1990). A distance measure for classifying ARIMA models.
##   - TCC: Perseguine, G.M.
##
## VERSAO CORRIGIDA - principais alteracoes em relacao a versao anterior:
##   1. BEA: "bond" entre colunas agora e o produto interno (McCormick et al.,
##      1972), nao a entrada A[i,j]; inclui calculo da ME (eq. 8) e multiplos
##      pontos de partida.
##   2. Avisos explicitos quando o metodo delta falha (antes Sigma virava zero
##      em silencio) e quando m <= grau do polinomio (exigencia m > p+q+Ps+Qs).
##   3. Limiar de autovalores relativo (e nao absoluto) em ar_distance_test().
##   4. Novo ar_medoid() (devolve o NOME do medoide) para uso na discriminante.
##   5. build_binary_matrix() com opcao de ajuste para multiplas comparacoes
##      (padrao "none", como no artigo) e funcao ar_pvalue_matrix().
##   6. n do objeto retornado vem do ajuste (fit$x), nao de x (pode ser NULL).
## =============================================================================

suppressWarnings(suppressMessages({
  if (!requireNamespace("cluster", quietly = TRUE)) install.packages("cluster")
  if (!requireNamespace("numDeriv", quietly = TRUE)) install.packages("numDeriv")
  library(cluster)     # pam() -> k-medoides
  library(numDeriv)    # jacobian() -> metodo delta
}))

## -----------------------------------------------------------------------
## 1. Funcoes Auxiliares para Polinomios e Diferenciacao (Nao-Sazonal e Sazonal)
## -----------------------------------------------------------------------

#' Coeficientes do polinomio (1-B)^d
diff_poly <- function(d) {
  if (d == 0) return(1)
  p <- 1
  for (k in seq_len(d)) p <- c(p, 0) - c(0, p)  # convolucao com (1 - B)
  p
}

#' Coeficientes do polinomio (1 - B^period)^D
diff_poly_s <- function(D, period = 12) {
  if (D == 0) return(1)
  d_base <- diff_poly(D)
  res <- numeric((length(d_base) - 1) * period + 1)
  idx <- seq(1, length(res), by = period)
  res[idx] <- d_base
  res
}

#' Convolucao de dois polinomios (vetores de coeficientes, termo 0 primeiro)
poly_mult <- function(a, b) {
  as.numeric(stats::convolve(a, rev(b), type = "open"))
}

#' Expande polinomio sazonal (1 + c1 B^s + c2 B^{2s} + ...)
expand_seasonal_poly <- function(coefs, period = 12) {
  if (length(coefs) == 0) return(1)
  P <- length(coefs)
  poly <- numeric(P * period + 1)
  poly[1] <- 1
  poly[seq(period + 1, P * period + 1, by = period)] <- coefs
  poly
}

## -----------------------------------------------------------------------
## 2. Coeficientes AR(infinito) (pesos "pi") para SARIMA(p,d,q)x(P,D,Q)_s
## -----------------------------------------------------------------------

#' Extrai os pesos pi (AR(infinito)) de um modelo SARIMA(p,d,q)x(P,D,Q)_s
#'
#' Convencao: Pi(B) = phi(B)Phi(B^s)(1-B)^d(1-B^s)^D / [theta(B)Theta(B^s)]
#'                  = 1 - pi_1 B - pi_2 B^2 - ...
#' (convencao do R: theta(B) = 1 + theta_1 B + ...; phi(B) = 1 - phi_1 B - ...)
#'
#' @param m numero de pesos pi calculados (truncamento). Corduas e Piccolo
#'          sugerem m = comprimento da menor serie envolvida e, em qualquer
#'          caso, m > p + q + P*s + Q*s.
pi_weights <- function(ar_coefs = numeric(0), ma_coefs = numeric(0), d = 0,
                       sar_coefs = numeric(0), sma_coefs = numeric(0), D = 0,
                       period = 12, m = 24) {

  ar_coefs  <- if (is.null(ar_coefs))  numeric(0) else ar_coefs
  ma_coefs  <- if (is.null(ma_coefs))  numeric(0) else ma_coefs
  sar_coefs <- if (is.null(sar_coefs)) numeric(0) else sar_coefs
  sma_coefs <- if (is.null(sma_coefs)) numeric(0) else sma_coefs

  # Polinomio AR completo: phi_full(B) = phi(B) * Phi(B^s) * (1-B)^d * (1-B^s)^D
  ar_poly  <- c(1, -ar_coefs)
  sar_poly <- expand_seasonal_poly(-sar_coefs, period = period)
  dpoly    <- diff_poly(d)
  sdpoly   <- diff_poly_s(D, period = period)

  phi_full <- poly_mult(poly_mult(poly_mult(ar_poly, sar_poly), dpoly), sdpoly)

  # Polinomio MA completo: theta_full(B) = theta(B) * Theta(B^s)
  ma_poly  <- c(1, ma_coefs)
  sma_poly <- expand_seasonal_poly(sma_coefs, period = period)

  theta_full <- poly_mult(ma_poly, sma_poly)

  # Inversao via ARMAtoMA: Pi(B) = phi_full(B) / theta_full(B)
  ar_swap <- -theta_full[-1]
  ma_swap <- phi_full[-1]

  c_k <- tryCatch(
    stats::ARMAtoMA(ar = ar_swap, ma = ma_swap, lag.max = m),
    error = function(e) rep(NA, m)
  )

  # Convencao: Pi(B) = 1 - pi1 B - pi2 B^2 - ... => pi_k = -c_k
  as.numeric(-c_k)
}

## -----------------------------------------------------------------------
## 3. Ajuste SARIMA/ARIMA e Covariancia Assintotica (Metodo Delta)
## -----------------------------------------------------------------------

#' Ajusta SARIMA/ARIMA (ou usa um ajuste pronto em fit_obj) e devolve
#' pi-weights + matriz de covariancia assintotica via metodo delta.
#'
#' Sigma = J %*% vcov(fit) %*% t(J) e a covariancia de pi_hat (= Omega/n na
#' notacao do artigo), de modo que C0 = Sigma_x + Sigma_y corresponde a
#' n_x^-1 Omega_x + n_y^-1 Omega_y.
fit_ar_infinito <- function(x = NULL, order = c(1, 0, 0),
                            seasonal = list(order = c(0, 0, 0), period = 12),
                            m = 24, fit_obj = NULL) {

  if (!is.null(fit_obj)) {
    fit <- fit_obj
  } else {
    fit <- stats::arima(x, order = order, seasonal = seasonal,
                        include.mean = TRUE, method = "ML")
  }

  cf <- stats::coef(fit)

  # Extrai coeficientes por nome (note: "^ar" nao casa com "sar", "^ma" nao casa com "sma")
  ar_idx  <- grep("^ar[0-9]+", names(cf))
  ma_idx  <- grep("^ma[0-9]+", names(cf))
  sar_idx <- grep("^sar[0-9]+", names(cf))
  sma_idx <- grep("^sma[0-9]+", names(cf))

  ar_coefs  <- if (length(ar_idx) > 0)  cf[ar_idx]  else numeric(0)
  ma_coefs  <- if (length(ma_idx) > 0)  cf[ma_idx]  else numeric(0)
  sar_coefs <- if (length(sar_idx) > 0) cf[sar_idx] else numeric(0)
  sma_coefs <- if (length(sma_idx) > 0) cf[sma_idx] else numeric(0)

  # Ordens do objeto ajustado (fit$arma = c(p, q, P, Q, period, d, D))
  if (!is.null(fit$arma)) {
    d <- fit$arma[6]
    D <- fit$arma[7]
    period <- fit$arma[5]
  } else {
    d <- order[2]
    D <- if (!is.null(seasonal$order)) seasonal$order[2] else 0
    period <- if (!is.null(seasonal$period)) seasonal$period else 12
  }
  if (is.na(period) || period < 1) period <- 12

  # Exigencia do artigo: m > p + q + P*s + Q*s
  grau_total <- length(ar_coefs) + length(ma_coefs) +
    period * (length(sar_coefs) + length(sma_coefs))
  if (m <= grau_total) {
    warning(sprintf("m = %d <= p+q+Ps+Qs = %d: truncamento insuficiente (Corduas e Piccolo, 2008).",
                    m, grau_total))
  }

  pihat <- pi_weights(ar_coefs = ar_coefs, ma_coefs = ma_coefs, d = d,
                      sar_coefs = sar_coefs, sma_coefs = sma_coefs, D = D,
                      period = period, m = m)

  par_vec <- c(ar_coefs, ma_coefs, sar_coefs, sma_coefs)
  np <- length(par_vec)

  Sigma_pi <- matrix(0, m, m)
  delta_ok <- TRUE

  if (np == 0) {
    # Sem parametros ARMA estimados: nao ha incerteza a propagar
    if (d > 0 || D > 0) {
      warning("Modelo sem parametros ARMA (apenas diferenciacao): Sigma = 0.")
    }
  } else if (any(is.na(pihat))) {
    delta_ok <- FALSE
    warning("Pesos pi com NA: Sigma foi definida como matriz de zeros.")
  } else {
    f <- function(par) {
      idx_count <- 1
      a <- if (length(ar_coefs) > 0) {
        val <- par[idx_count:(idx_count + length(ar_coefs) - 1)]
        idx_count <<- idx_count + length(ar_coefs)
        val
      } else numeric(0)

      b <- if (length(ma_coefs) > 0) {
        val <- par[idx_count:(idx_count + length(ma_coefs) - 1)]
        idx_count <<- idx_count + length(ma_coefs)
        val
      } else numeric(0)

      sa <- if (length(sar_coefs) > 0) {
        val <- par[idx_count:(idx_count + length(sar_coefs) - 1)]
        idx_count <<- idx_count + length(sar_coefs)
        val
      } else numeric(0)

      sb <- if (length(sma_coefs) > 0) {
        val <- par[idx_count:(idx_count + length(sma_coefs) - 1)]
        idx_count <<- idx_count + length(sma_coefs)
        val
      } else numeric(0)

      pi_weights(ar_coefs = a, ma_coefs = b, d = d,
                 sar_coefs = sa, sma_coefs = sb, D = D,
                 period = period, m = m)
    }

    J <- tryCatch(numDeriv::jacobian(f, par_vec), error = function(e) NULL)
    V_full <- tryCatch(stats::vcov(fit), error = function(e) NULL)

    if (!is.null(J) && !is.null(V_full) && all(names(par_vec) %in% rownames(V_full))) {
      V <- V_full[names(par_vec), names(par_vec), drop = FALSE]
      Sigma_pi <- J %*% V %*% t(J)
    } else {
      delta_ok <- FALSE
      warning("Metodo delta falhou (jacobiano ou vcov indisponivel): Sigma = 0. ",
              "O teste de hipoteses dessa serie ficara NA.")
    }
  }

  n_obs <- if (!is.null(x)) length(x) else if (!is.null(fit$x)) length(fit$x) else NA_integer_

  list(fit = fit, pi = pihat, Sigma = Sigma_pi, n = n_obs,
       d = d, D = D, period = period, m = m, delta_ok = delta_ok)
}

#' Truncamento sugerido pelo artigo: m = comprimento da menor serie
ar_default_m <- function(series_list) {
  min(vapply(series_list, length, integer(1)))
}

## -----------------------------------------------------------------------
## 4. Distancia AR e Teste de Hipoteses H0: pi_x = pi_y
## -----------------------------------------------------------------------

ar_distance2 <- function(pi_x, pi_y) sum((pi_x - pi_y)^2)

#' Teste de H0: d^2 = 0 via aproximacao d2_hat ~ a * chi2_nu + b (eq. 7)
ar_distance_test <- function(obj_x, obj_y) {
  d2_obs <- ar_distance2(obj_x$pi, obj_y$pi)

  C0 <- obj_x$Sigma + obj_y$Sigma
  C0 <- (C0 + t(C0)) / 2

  eig <- tryCatch(eigen(C0, symmetric = TRUE, only.values = TRUE)$values,
                  error = function(e) numeric(0))

  if (length(eig) == 0 || !is.finite(max(eig)) || max(eig) <= 0) {
    return(list(d2 = d2_obs, p_value = NA, a = NA, b = NA, nu = NA))
  }

  # Limiar RELATIVO: descarta autovalores que sao ruido numerico
  lambda <- eig[eig > max(eig) * 1e-8]

  t1 <- sum(lambda)
  t2 <- sum(lambda^2)
  t3 <- sum(lambda^3)

  a  <- t3 / t2
  b  <- t1 - (t2^2 / t3)
  nu <- (t2^3) / (t3^2)

  stat <- (d2_obs - b) / a
  p_val <- if (is.finite(stat) && stat > 0) {
    stats::pchisq(stat, df = nu, lower.tail = FALSE)
  } else 1

  list(d2 = d2_obs, p_value = p_val, a = a, b = b, nu = nu)
}

## -----------------------------------------------------------------------
## 5. Matriz de p-valores, Matriz Binaria e Algoritmo BEA
## -----------------------------------------------------------------------

#' Matriz simetrica de p-valores do teste de homogeneidade (diagonal = 1)
ar_pvalue_matrix <- function(fit_list) {
  n <- length(fit_list)
  P <- matrix(1, n, n)
  rownames(P) <- colnames(P) <- names(fit_list)
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      test <- ar_distance_test(fit_list[[i]], fit_list[[j]])
      P[i, j] <- P[j, i] <- test$p_value   # pode ser NA
    }
  }
  P
}

#' Matriz binaria: 1 se NAO se rejeita H0 (p >= alpha), 0 caso contrario.
#' p_adjust: metodo de stats::p.adjust. Padrao "none" (como no artigo).
#' Com 36 testes (9 series) vale reportar tambem uma versao com "holm" ou "BH".
build_binary_matrix <- function(fit_list, alpha = 0.05, p_adjust = "none", P = NULL) {
  if (is.null(P)) P <- ar_pvalue_matrix(fit_list)
  n <- nrow(P)

  if (p_adjust != "none") {
    up <- upper.tri(P)
    P[up] <- stats::p.adjust(P[up], method = p_adjust)
    P[lower.tri(P)] <- t(P)[lower.tri(P)]
  }

  B <- matrix(0, n, n)
  B[] <- as.numeric(!is.na(P) & P >= alpha)
  diag(B) <- 1
  rownames(B) <- colnames(B) <- rownames(P)
  B
}

#' Medida de eficacia ME (eq. 8 do artigo; McCormick et al., 1972):
#' ME = sum_{j,k} a_jk (a_j,k-1 + a_j,k+1 + a_j-1,k + a_j+1,k), com bordas = 0
#' para a matriz A permutada simetricamente pela ordem `ord`.
bea_me <- function(A, ord) {
  M <- A[ord, ord, drop = FALSE]
  n <- nrow(M)
  Z <- matrix(0, n + 2, n + 2)
  Z[2:(n + 1), 2:(n + 1)] <- M
  centro <- Z[2:(n + 1), 2:(n + 1)]
  viz <- Z[2:(n + 1), 1:n] + Z[2:(n + 1), 3:(n + 2)] +
         Z[1:n, 2:(n + 1)] + Z[3:(n + 2), 2:(n + 1)]
  sum(centro * viz)
}

#' Uma passada do BEA original (insercao gulosa de colunas) a partir de um par
#' inicial `start`. bond(i,j) = produto interno das colunas i e j de A.
#' Como A e simetrica, a mesma ordem vale para linhas e colunas.
bea_reorder <- function(A, start = c(1, 2)) {
  n <- nrow(A)
  if (n <= 2) return(seq_len(n))

  S <- crossprod(A)                      # S[i,j] = sum_r A[r,i] * A[r,j]
  bond <- function(i, j) S[i, j]

  ord <- start
  for (k in setdiff(seq_len(n), start)) {
    L <- length(ord)
    best_gain <- -Inf
    best_pos <- 0
    for (pos in 0:L) {
      left  <- if (pos == 0) NA else ord[pos]
      right <- if (pos == L) NA else ord[pos + 1]

      if (is.na(left)) {
        gain <- 2 * bond(k, right)
      } else if (is.na(right)) {
        gain <- 2 * bond(left, k)
      } else {
        gain <- 2 * bond(left, k) + 2 * bond(k, right) - 2 * bond(left, right)
      }
      if (gain > best_gain) { best_gain <- gain; best_pos <- pos }
    }
    ord <- append(ord, k, after = best_pos)
  }
  ord
}

#' Aplica o BEA com varios pares iniciais e fica com a ordem de maior ME.
#' Para n pequeno (<= 12) testa todos os pares; senao, amostra `max_starts`.
apply_bea <- function(B, max_starts = 200) {
  n <- nrow(B)
  if (n <= 2) {
    ord <- seq_len(n)
    return(list(order = ord, matrix = B[ord, ord, drop = FALSE],
                ME = bea_me(B, ord)))
  }

  pares <- utils::combn(n, 2, simplify = FALSE)
  if (length(pares) > max_starts) pares <- pares[sample(length(pares), max_starts)]

  melhor_ord <- NULL
  melhor_me <- -Inf
  for (p in pares) {
    ord <- bea_reorder(B, start = p)
    me <- bea_me(B, ord)
    if (me > melhor_me) { melhor_me <- me; melhor_ord <- ord }
  }
  list(order = melhor_ord, matrix = B[melhor_ord, melhor_ord, drop = FALSE],
       ME = melhor_me)
}

## -----------------------------------------------------------------------
## 6. Clusterizacao e Matriz de Distancia AR
## -----------------------------------------------------------------------

ar_kmeans <- function(pi_matrix, k, nstart = 25) {
  stats::kmeans(pi_matrix, centers = k, nstart = nstart)
}

ar_kmedoids <- function(dist_matrix, k) {
  cluster::pam(dist_matrix, k = k, diss = TRUE)
}

#' Distancia AR truncada d_m (raiz de d^2_m), euclidiana entre vetores pi
ar_dist_matrix <- function(pi_matrix) {
  stats::dist(pi_matrix, method = "euclidean")
}

## -----------------------------------------------------------------------
## 7. Medoide e Regra Discriminante
## -----------------------------------------------------------------------

#' Nome do modelo medoide: minimiza a soma das distancias AR aos demais
#' (com 2 series ha empate; which.min devolve a primeira).
ar_medoid <- function(fit_list) {
  if (length(fit_list) == 1) return(names(fit_list))
  pim <- t(sapply(fit_list, function(f) f$pi))
  d <- as.matrix(ar_dist_matrix(pim))
  names(fit_list)[which.min(rowSums(d))]
}

#' Regra de Corduas e Piccolo: D = d^2(x, pi_H1) - d^2(x, pi_H0)
#' aqui pi0 <-> primeira categoria (H1 do artigo), pi1 <-> segunda (H2 do artigo)
#' D > 0 => classe "H0" (mais proxima de pi0); D <= 0 => "H1".
ar_discriminant <- function(fit_x, pi0, pi1) {
  pi_x <- fit_x$pi
  d0 <- ar_distance2(pi_x, pi0)
  d1 <- ar_distance2(pi_x, pi1)
  D  <- d1 - d0
  classe <- if (D > 0) "H0" else "H1"
  list(D = D, d2_H0 = d0, d2_H1 = d1, classe = classe)
}
