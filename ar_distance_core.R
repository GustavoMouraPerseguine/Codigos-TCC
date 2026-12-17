## =============================================================================
## METODOLOGIA: Distancia Autorregressiva (AR) para Classificacao e
##              Clusterizacao de Series Temporais
## Baseado em:
##   - Corduas, M. e Piccolo, D. (2008). Time series clustering and
##     classification by the autoregressive metric. CSDA, 52(4), 1860-1872.
##   - TCC: Perseguine, G.M. "Classificacao e Clusterizacao de Series
##     Temporais" (UFSCar, Orientadora: Maria Silvia de Assis Moura)
##
## Este script implementa:
##   1. Ajuste de modelos ARIMA e extracao dos coeficientes pi (AR(infinito))
##   2. Distancia AR (euclidiana entre vetores pi truncados em m termos)
##   3. Covariancia assintotica dos pi's via metodo delta (Jacobiano numerico)
##   4. Teste de hipoteses H0: d^2_m = 0  (aproximacao a*qui^2_nu + b)
##   5. Matriz binaria de significancia + algoritmo BEA (bloco-diagonal)
##   6. Clusterizacao por k-medias (nos coeficientes) e k-medoides (na
##      matriz de distancias AR)
##   7. Regra discriminante D = d^2(pi_x, pi1) - d^2(pi_x, pi0)
## =============================================================================

suppressWarnings(suppressMessages({
  library(cluster)     # pam() -> k-medoides
  library(numDeriv)    # jacobian() -> metodo delta
}))

## -----------------------------------------------------------------------
## 1. Coeficientes AR(infinito) (pesos "pi") de um modelo ARIMA(p,d,q)
## -----------------------------------------------------------------------
## No livro/artigo: phi(B) X_t = theta(B) eps_t  (theta com sinal negativo)
## Na parametrizacao do R (arima()):  X_t = ar1 X_{t-1} + ... + eps_t +
##                                      ma1 eps_{t-1} + ...
## ou seja, os coeficientes retornados por arima() JA seguem a convencao
## usada pela funcao ARMAtoMA(). A representacao AR(infinito),
##      Pi(B) X_t = eps_t ,     Pi(B) = phi(B)/theta(B),
## e obtida invertendo a representacao MA(infinito) X_t = Psi(B) eps_t,
## Psi(B) = theta(B)/phi(B). Como 1/Psi(B) = phi(B)/theta(B), os pesos
## pi_j sao simplesmente os pesos psi_j do modelo "invertido", isto e,
## trocando os papeis de AR e MA:
##      pi_weights = ARMAtoMA(ar = theta_coefs, ma = phi_coefs, lag.max = m)
##
## A parte integrada (1-B)^d entra multiplicando o polinomio AR estacionario
## (ver eq. 1 e 2 do TCC): phi(B) * (1-B)^d. Fazemos a convolucao abaixo.

#' Coeficientes do polinomio (1-B)^d
diff_poly <- function(d) {
  p <- 1
  for (k in seq_len(d)) p <- c(p, 0) - c(0, p)  # convolucao com (1 - B)
  p
}

#' Convolucao de dois polinomios (vetores de coeficientes, termo 0 primeiro)
poly_mult <- function(a, b) {
  as.numeric(stats::convolve(a, rev(b), type = "open"))
}

#' Extrai os pesos pi (AR(infinito)) de um ajuste ARIMA(p,d,q)
#'
#' @param ar_coefs vetor de coeficientes AR estacionarios (pode ser numeric(0))
#' @param ma_coefs vetor de coeficientes MA (convencao arima(): sinal "+")
#' @param d ordem de diferenciacao
#' @param m numero de coeficientes pi a serem calculados (truncamento)
#' @return vetor pi_1, ..., pi_m
pi_weights <- function(ar_coefs, ma_coefs, d, m) {
  ar_coefs <- if (length(ar_coefs) == 0) numeric(0) else ar_coefs
  ma_coefs <- if (length(ma_coefs) == 0) numeric(0) else ma_coefs

  # phi_full(B) = phi(B) * (1-B)^d  -> polinomio "AR completo" (com integracao)
  phi_poly <- c(1, -ar_coefs)              # 1 - phi1 B - phi2 B^2 - ...
  if (d > 0) {
    dpoly <- diff_poly(d)                   # (1-B)^d
    phi_full <- poly_mult(phi_poly, dpoly)
  } else {
    phi_full <- phi_poly
  }
  # theta(B) = 1 + ma1 B + ma2 B^2 + ...  (convencao do R)
  theta_poly <- c(1, ma_coefs)

  # Pi(B) = phi_full(B) / theta(B) = 1 + c1 B + c2 B^2 + ...  (serie de potencias)
  # Para obter os c_k via ARMAtoMA (que calcula os pesos de
  # Psi(B) = (1+ma_swap1 B+...)/(1-ar_swap1 B-...)), igualamos:
  #   numerador   1+ma_swap*B+... = phi_full(B)      => ma_swap =  phi_full[-1]
  #   denominador 1-ar_swap*B-... = theta(B)          => ar_swap = -theta_poly[-1]
  ar_swap <- -theta_poly[-1]
  ma_swap <- phi_full[-1]

  c_k <- tryCatch(
    ARMAtoMA(ar = ar_swap, ma = ma_swap, lag.max = m),
    error = function(e) rep(NA, m)
  )
  # Como Pi(B) = 1 - pi1 B - pi2 B^2 - ... (convencao do TCC/artigo), e
  # Pi(B) = 1 + c1 B + c2 B^2 + ... (serie calculada acima), temos pi_k = -c_k
  as.numeric(-c_k)  # pi_1, ..., pi_m
}

## -----------------------------------------------------------------------
## 2. Distancia AR (truncada em m) e covariancia assintotica (metodo delta)
## -----------------------------------------------------------------------

#' Ajusta um ARIMA(p,d,q) e devolve pi-weights + matriz de covariancia
#' assintotica desses pesos, via metodo delta:
#'     Cov(pi_hat) ~= J %*% vcov(fit) %*% t(J)
#' onde J = Jacobiano de pi_weights(.) em relacao aos parametros (ar,ma).
#'
#' @param x serie temporal (objeto ts ou vetor numerico)
#' @param order c(p,d,q)
#' @param m truncamento (numero de coeficientes pi usados)
fit_ar_infinito <- function(x, order, m) {
  p <- order[1]; d <- order[2]; q <- order[3]

  fit <- stats::arima(x, order = order, include.mean = FALSE,
                       method = "ML")

  cf  <- coef(fit)
  ar_idx <- grep("^ar", names(cf))
  ma_idx <- grep("^ma", names(cf))
  ar_coefs <- if (length(ar_idx)) cf[ar_idx] else numeric(0)
  ma_coefs <- if (length(ma_idx)) cf[ma_idx] else numeric(0)

  pihat <- pi_weights(ar_coefs, ma_coefs, d, m)

  # Jacobiano numerico d(pi)/d(theta_param), theta_param = (ar,ma)
  par_vec <- c(ar_coefs, ma_coefs)
  np <- length(par_vec)

  if (np == 0) {
    Sigma_pi <- matrix(0, m, m)
  } else {
    f <- function(par) {
      a <- if (length(ar_idx)) par[seq_along(ar_idx)] else numeric(0)
      b <- if (length(ma_idx)) par[length(ar_idx) + seq_along(ma_idx)] else numeric(0)
      pi_weights(a, b, d, m)
    }
    J <- numDeriv::jacobian(f, par_vec)          # m x np
    V <- tryCatch(vcov(fit)[names(par_vec), names(par_vec), drop = FALSE],
                  error = function(e) matrix(0, np, np))
    Sigma_pi <- J %*% V %*% t(J)
  }

  list(fit = fit, pi = pihat, Sigma = Sigma_pi, n = length(x),
       order = order, m = m)
}

#' Distancia AR ao quadrado, truncada em m (eq. 6 do TCC / eq. 3 do artigo)
ar_distance2 <- function(pi_x, pi_y) sum((pi_x - pi_y)^2)

## -----------------------------------------------------------------------
## 3. Teste de hipoteses H0: pi_x = pi_y  (eq. 15-18 TCC / eq. 6-9 artigo)
## -----------------------------------------------------------------------

#' Testa H0: as duas series vem do mesmo processo gerador (mesma estrutura
#' temporal), usando a aproximacao a*qui^2_nu + b (metodo dos momentos).
#'
#' @param obj_x,obj_y saidas de fit_ar_infinito()
#' @return lista com estatistica d2, p-valor e parametros da aproximacao
ar_distance_test <- function(obj_x, obj_y) {
  d2_obs <- ar_distance2(obj_x$pi, obj_y$pi)

  # C0 = Cov(pi_x_hat) + Cov(pi_y_hat)  (aproximacao amostras independentes)
  C0 <- obj_x$Sigma + obj_y$Sigma
  C0 <- (C0 + t(C0)) / 2  # forcar simetria numerica

  eig <- eigen(C0, symmetric = TRUE, only.values = TRUE)$values
  lambda <- eig[eig > 1e-10]

  if (length(lambda) == 0) {
    return(list(d2 = d2_obs, p_value = NA, a = NA, b = NA, nu = NA))
  }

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
## 4. Matriz binaria de significancia + algoritmo BEA
## -----------------------------------------------------------------------

#' Constroi a matriz binaria: 1 se a distancia AR^2 entre i e j NAO e
#' significativa a nivel alpha (nao se rejeita H0: mesma estrutura),
#' 0 caso contrario. Diagonal = 1.
build_binary_matrix <- function(fit_list, alpha = 0.05) {
  n <- length(fit_list)
  B <- matrix(0, n, n)
  diag(B) <- 1
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      test <- ar_distance_test(fit_list[[i]], fit_list[[j]])
      B[i, j] <- B[j, i] <- as.numeric(!is.na(test$p_value) && test$p_value >= alpha)
    }
  }
  rownames(B) <- colnames(B) <- names(fit_list)
  B
}

#' Algoritmo BEA (Bond Energy Algorithm, McCormick et al. 1972) por
#' insercao sequencial, para reordenar linhas/colunas de uma matriz
#' simetrica nao-negativa buscando uma estrutura bloco-diagonal.
#' Como a matriz e simetrica, a mesma ordem e usada em linhas e colunas.
bea_reorder <- function(A) {
  n <- nrow(A)
  order_idx <- c(1, 2)  # inicia com os 2 primeiros elementos

  # funcao auxiliar: contribuicao de energia ao inserir o elemento k
  # entre as posicoes pos-1 e pos da ordem atual
  bond <- function(i, j) A[i, j]

  for (k in setdiff(seq_len(n), order_idx)) {
    best_gain <- -Inf
    best_pos <- 1
    L <- length(order_idx)
    for (pos in 0:L) {
      left  <- if (pos == 0) NA else order_idx[pos]
      right <- if (pos == L) NA else order_idx[pos + 1]

      if (is.na(left)) {
        gain <- 2 * bond(k, right)
      } else if (is.na(right)) {
        gain <- 2 * bond(left, k)
      } else {
        gain <- 2 * bond(left, k) + 2 * bond(k, right) - 2 * bond(left, right)
      }
      if (gain > best_gain) { best_gain <- gain; best_pos <- pos }
    }
    order_idx <- append(order_idx, k, after = best_pos)
  }
  order_idx
}

#' Aplica BEA e devolve a matriz reordenada
apply_bea <- function(B) {
  ord <- bea_reorder(B)
  list(order = ord, matrix = B[ord, ord])
}

## -----------------------------------------------------------------------
## 5. Clusterizacao: k-medias (nos coeficientes pi) e k-medoides (na
##    matriz de distancias AR)
## -----------------------------------------------------------------------

#' k-medias sobre a matriz de coeficientes pi (equivale a k-medias com
#' distancia AR, pois a distancia AR e euclidiana nos pi's)
ar_kmeans <- function(pi_matrix, k, nstart = 25) {
  stats::kmeans(pi_matrix, centers = k, nstart = nstart)
}

#' k-medoides (PAM) a partir de uma matriz de distancias AR (dist object)
ar_kmedoids <- function(dist_matrix, k) {
  cluster::pam(dist_matrix, k = k, diss = TRUE)
}

#' Constroi a matriz de distancias AR (m x m coeficientes) entre n series,
#' a partir de uma matriz (n_series x m) de coeficientes pi
ar_dist_matrix <- function(pi_matrix) {
  stats::dist(pi_matrix, method = "euclidean")
}

## -----------------------------------------------------------------------
## 6. Regra discriminante (classificacao em 2 populacoes)
##    D = d^2(pi_x, pi1) - d^2(pi_x, pi0)
##    D > 0  -> classifica em H0 ;   D <= 0 -> classifica em H1
## -----------------------------------------------------------------------

ar_discriminant <- function(pi_x, pi0, pi1) {
  d0 <- ar_distance2(pi_x, pi0)
  d1 <- ar_distance2(pi_x, pi1)
  D  <- d1 - d0
  classe <- if (D > 0) "H0" else "H1"
  list(D = D, d2_H0 = d0, d2_H1 = d1, classe = classe)
}

#' Probabilidades assintoticas de classificacao incorreta (eq. 17-18 TCC)
#' v2_j = (pi0-pi1)' Sigma_j (pi0-pi1)
ar_misclassification_prob <- function(pi0, pi1, Sigma0, Sigma1, n) {
  delta <- pi0 - pi1
  d2_01 <- sum(delta^2)
  v0 <- sqrt(as.numeric(t(delta) %*% Sigma0 %*% delta))
  v1 <- sqrt(as.numeric(t(delta) %*% Sigma1 %*% delta))
  P_H1_given_H0 <- stats::pnorm(-sqrt(n) * d2_01 / (2 * v0))
  P_H0_given_H1 <- 1 - stats::pnorm(sqrt(n) * d2_01 / (2 * v1))
  list(d2 = d2_01, P_H1_given_H0 = P_H1_given_H0, P_H0_given_H1 = P_H0_given_H1)
}
