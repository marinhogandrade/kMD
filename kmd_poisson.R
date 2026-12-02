###############################################################################
## Distribuição Poisson k-modificada (k-MP) — estimação por máxima verossimilhança
## Baseado na Seção 3 de Conceição et al., "Modeling count data by k-modified
## distributions".
##
## Parametrização tipo hurdle (eq. 5):
##   P(Y = y) = (1 - omega) * I{k}(y) + omega * piZ(y; lambda),   y = 0, 1, 2, ...
##   piZ(y; lambda) = dpois(y, lambda) / (1 - dpois(k, lambda)) * (1 - I{k}(y))
##
## Para k fixo:
##   omega_hat(k)  = (n - n_k) / n                         (forma fechada)
##   lambda_hat(k) = argmax l(lambda, k; D)                (numérico, eq. 8)
## Perfilada (eq. 9): k_hat = argmax_k l_p(k; D)
## Tipo de modificação: p_hat = omega_hat / (1 - pi_X(k_hat; lambda_hat))
##   p < 1 : k-inflação | p = 1 : Poisson | p > 1 : k-deflação
###############################################################################

rm(list=ls(all=TRUE))
setwd("C:\\Marinho\\Trabalho\\Orientacoes\\k_MPS\\Programa")

## ---------------------------------------------------------------------------
## 1. Funções da distribuição
## ---------------------------------------------------------------------------

## f.m.p. da k-MP, parametrizada por omega
dkmpois <- function(y, lambda, omega, k, log = FALSE) {
  pk  <- dpois(k, lambda)
  out <- ifelse(y == k, 1 - omega, omega * dpois(y, lambda) / (1 - pk))
  if (log) log(out) else out
}

## Geração de amostras: com prob. (1 - omega) gera k; caso contrário,
## gera da k-subtraída (Poisson sem o valor k) por rejeição.
## Pode-se informar p (eq. 2) em vez de omega: omega = p * (1 - pi_X(k)).
rkmpois <- function(n, lambda, k, omega = NULL, p = NULL) {
  pk <- dpois(k, lambda)
  if (is.null(omega)) {
    if (is.null(p)) stop("Informe omega ou p.")
    if (p < 0 || p > 1 / (1 - pk))
      stop(sprintf("p deve estar em [0, %.4f] (eq. 3).", 1 / (1 - pk)))
    omega <- p * (1 - pk)
  }
  y   <- rep(k, n)
  nao <- which(runif(n) < omega)          # observações vindas da k-SD
  for (i in nao) {
    repeat { z <- rpois(1, lambda); if (z != k) break }
    y[i] <- z
  }
  y
}

## ---------------------------------------------------------------------------
## 2. Log-verossimilhança, escore e informação observada para lambda (k fixo)
## ---------------------------------------------------------------------------

## l(theta, k; D) da eq. (8): parte que depende apenas de lambda
loglik_lambda <- function(lambda, freq, k) {
  j   <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk  <- sum(nj[j == k]); n <- sum(nj)
  sel <- j != k
  log1mpk <- log(-expm1(dpois(k, lambda, log = TRUE)))   # log(1 - pi_X(k))
  -(n - nk) * log1mpk + sum(nj[sel] * dpois(j[sel], lambda, log = TRUE))
}

## Escore U_lambda (Seção 3), usando d/dlambda pi(j) = pi(j) * (j/lambda - 1)
score_lambda <- function(lambda, freq, k) {
  j  <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  pk  <- dpois(k, lambda)
  dpk <- pk * (k / lambda - 1)
  (n - nk) * dpk / (1 - pk) + sum(nj[sel] * (j[sel] / lambda - 1))
}

## U_{lambda lambda} (Seção 3); a informação observada é J = -U_{lambda lambda}
hess_lambda <- function(lambda, freq, k) {
  j  <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  pk   <- dpois(k, lambda)
  dpk  <- pk * (k / lambda - 1)
  d2pk <- pk * ((k / lambda - 1)^2 - k / lambda^2)
  ## Para a Poisson: d2/dlambda2 log pi(j) = -j / lambda^2
  (n - nk) * (d2pk * (1 - pk) + dpk^2) / (1 - pk)^2 +
    sum(nj[sel] * (-j[sel] / lambda^2))
}

## ---------------------------------------------------------------------------
## 3. Ajuste para k fixo
## ---------------------------------------------------------------------------
fit_kmpois_fixed_k <- function(y, k, freq = table(y)) {
  n  <- length(y)
  nk <- sum(y == k)
  if (nk == n) return(NULL)                       # degenerada em k: sem info sobre lambda

  ## omega: forma fechada
  omega_hat <- (n - nk) / n

  ## lambda: maximização numérica em eta = log(lambda) (garante lambda > 0)
  ystar <- y[y != k]                              # Teorema 3.1: só as obs. != k
  upper <- log(max(ystar) + 10) + 1
  opt <- optimize(function(eta) loglik_lambda(exp(eta), freq, k),
                  interval = c(log(1e-8), upper), maximum = TRUE)
  lambda_hat <- exp(opt$maximum)

  ## Refinamento por Newton-Raphson usando escore e hessiana analíticos
  for (it in 1:50) {
    U <- score_lambda(lambda_hat, freq, k)
    H <- hess_lambda(lambda_hat, freq, k)
    if (!is.finite(U) || !is.finite(H) || H >= 0) break
    novo <- lambda_hat - U / H
    if (novo <= 0) break
    if (abs(novo - lambda_hat) < 1e-10) { lambda_hat <- novo; break }
    lambda_hat <- novo
  }

  ## Log-verossimilhança perfilada (eq. 9); convenção 0 * log(0) = 0
  l_omega <- (if (nk > 0) nk * log((1 - omega_hat) / omega_hat) else 0) +
             n * log(omega_hat)
  l_theta <- loglik_lambda(lambda_hat, freq, k)
  lp      <- l_omega + l_theta

  ## Tipo de modificação
  pk    <- dpois(k, lambda_hat)
  p_hat <- omega_hat / (1 - pk)

  ## Medidas de evidência (Seção 3.1) sobre os valores distintos observados J
  J     <- as.numeric(names(freq))
  Pj    <- as.numeric(freq) / n
  pihat <- dkmpois(J, lambda_hat, omega_hat, k)
  Ed  <- sqrt(sum((Pj - pihat)^2))
  KL  <- sum(Pj * log(Pj / pihat))
  SKL <- KL + sum(pihat * log(pihat / Pj))

  list(k = k, nk = nk, lambda = lambda_hat, omega = omega_hat, p = p_hat,
       logLik = lp, score = score_lambda(lambda_hat, freq, k),
       hess = hess_lambda(lambda_hat, freq, k), Ed = Ed, KL = KL, SKL = SKL)
}

## ---------------------------------------------------------------------------
## 4. Perfilada em k e ajuste final
## ---------------------------------------------------------------------------
## k_grid: valores candidatos de k (por padrão, os valores distintos observados,
## k em D, como na Seção 3).

fit_kmpois <- function(y, k_grid = sort(unique(y)), plot = TRUE) {
  y    <- as.integer(y)
  n    <- length(y)
  freq <- table(y)

  fits <- lapply(k_grid, function(k) fit_kmpois_fixed_k(y, k, freq))
  ok   <- !vapply(fits, is.null, logical(1))
  fits <- fits[ok]; k_grid <- k_grid[ok]

  perfil <- data.frame(
    k      = k_grid,
    n_k    = sapply(fits, `[[`, "nk"),
    lambda = sapply(fits, `[[`, "lambda"),
    omega  = sapply(fits, `[[`, "omega"),
    p      = sapply(fits, `[[`, "p"),
    logLik = sapply(fits, `[[`, "logLik"),
    Ed     = sapply(fits, `[[`, "Ed"),
    KL     = sapply(fits, `[[`, "KL"),
    SKL    = sapply(fits, `[[`, "SKL")
  )

  i_hat <- which.max(perfil$logLik)
  best  <- fits[[i_hat]]
  k_hat <- best$k

  ## Erros-padrão via informação observada (J é bloco-diagonal em (omega, lambda))
  nk     <- best$nk
  J_ll   <- -best$hess
  J_ww   <- nk / (1 - best$omega)^2 + (n - nk) / best$omega^2   # = -U_omega,omega
  var_l  <- 1 / J_ll
  var_w  <- if (nk > 0 && nk < n) 1 / J_ww else NA
  ## Método delta para p = omega / (1 - pi_X(k; lambda))
  pk     <- dpois(k_hat, best$lambda)
  dpk    <- pk * (k_hat / best$lambda - 1)
  grad_p <- c(1 / (1 - pk), best$omega * dpk / (1 - pk)^2)   # (d/domega, d/dlambda)
  var_p  <- grad_p[1]^2 * var_w + grad_p[2]^2 * var_l

  est <- data.frame(
    parametro = c("k", "lambda", "omega", "p"),
    estimativa = c(k_hat, best$lambda, best$omega, best$p),
    erro_padrao = c(NA, sqrt(var_l), sqrt(var_w), sqrt(var_p))
  )

  tipo <- if (abs(best$p - 1) < 1e-8) "sem modificação (Poisson)" else
          if (best$p < 1) sprintf("%d-inflação", k_hat) else
          sprintf("%d-deflação", k_hat)

  ## Poisson usual para referência
  ll_pois <- sum(dpois(y, mean(y), log = TRUE))
  comparacao <- data.frame(
    modelo = c("Poisson", sprintf("%d-MP", k_hat)),
    logLik = c(ll_pois, best$logLik),
    npar   = c(1, 3),                         # k-MP: lambda, omega e k
    AIC    = c(-2 * ll_pois + 2, -2 * best$logLik + 2 * 3)
  )

  if (plot) {
    op <- par(mfrow = c(1, 2)); on.exit(par(op))
    plot(perfil$k, perfil$logLik, type = "b", pch = 19,
         xlab = "k", ylab = expression(l[p](k)),
         main = "Profile log-likelihood")
    points(k_hat, best$logLik, col = "red", pch = 19, cex = 1.6)
    abline(v = k_hat, lty = 2, col = "red")

    J  <- as.numeric(names(freq))
    tt <- 0:max(J)
    ef <- n * dkmpois(tt, best$lambda, best$omega, k_hat)
    bp <- barplot(tabulate(y + 1, nbins = max(J) + 1), names.arg = tt,
                  ylim = c(0, max(c(freq, ef)) * 1.25), col = "grey85",
                  xlab = "y", ylab = "Frequency",
                  main = sprintf("Fit %d-MP", k_hat))
    points(bp, ef, pch = 19, col = "red", type = "b")
    points(bp, n * dpois(tt, mean(y)), pch = 17, col = "blue", type = "b", lty = 3)

    usr <- par("usr")                      # limites do 2º quadro: x1, x2, y1, y2
    legend(x = usr[2], y = usr[4],         # canto superior direito do 2º quadro
    legend = c("Observed", sprintf("%d-MP", k_hat), "Poisson"),
       pch = c(15, 19, 17), col = c("grey70", "red", "blue"),
       xjust = 1, yjust = 1, bty = "n", cex = 0.85)

   # legend("topright", c("Observed", sprintf("%d-MP", k_hat), "Poisson"),
   #        pch = c(15, 19, 17), col = c("grey70", "red", "blue"), bty = "n")
  }

  list(estimativas = est, tipo = tipo, perfil = perfil,
       comparacao = comparacao, k_hat = k_hat)
}

###############################################################################
## 5. Exemplos com dados simulados
###############################################################################
set.seed(2026)

## (a) k-inflação: lambda = 0.5, p = 0.7  (0 < p < 1)
y1   <- rkmpois(n = 200, lambda = 0.5, k = 2, p = 0.7)
x11()
fit1 <- fit_kmpois(y1)
fit1$estimativas
fit1$tipo
fit1$perfil
fit1$comparacao

## k pelas medidas de evidência da Seção 3.1 (menor valor = melhor)
with(fit1$perfil, c(Ed = k[which.min(Ed)], KL = k[which.min(KL)],
                    SKL = k[which.min(SKL)]))


## (b) k-deflação: lambda = 0.5, p = 1.2 (1 < p < 1/(1 - dpois(k, lambda)) ≈ 1.243)
y2   <- rkmpois(n = 200, lambda = 0.5, k = 1, p = 1.2)
x11()
fit2 <- fit_kmpois(y2, k_grid = 0:12)
fit2$estimativas
fit2$tipo
fit2$perfil
fit2$comparacao


## k pelas medidas de evidência da Seção 3.1 (menor valor = melhor)
with(fit2$perfil, c(Ed = k[which.min(Ed)], KL = k[which.min(KL)],
                    SKL = k[which.min(SKL)]))



