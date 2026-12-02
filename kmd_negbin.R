###############################################################################
## Distribuição Binomial Negativa k-modificada (k-MNB) — estimação por MV
## Baseado na Seção 3 de Conceição et al., "Modeling count data by k-modified
## distributions".
##
## Parametrização da Tabela B12 (família PS, linha NB):
##   f(mu, phi) = (phi / (mu + phi))^(-phi),   g(mu, phi) = mu / (mu + phi),
##   a(y, phi)  = Gamma(phi + y) / (y! Gamma(phi)),   mu > 0, phi > 0
##   pi_X(y; mu, phi) = a(y, phi) g^y / f
##                    = Gamma(phi+y)/(y! Gamma(phi)) * (mu/(mu+phi))^y * (phi/(mu+phi))^phi
##   E(X) = mu,  Var(X) = mu (1 + mu/phi)
##   -> equivale a dnbinom(y, size = phi, mu = mu) no R.
##
## Parametrização tipo hurdle (eq. 5):
##   P(Y = y) = (1 - omega) * I{k}(y) + omega * piZ(y; theta),   theta = (mu, phi)
##   piZ(y; theta) = pi_X(y; theta) / (1 - pi_X(k; theta)) * (1 - I{k}(y))
##
## Para k fixo:
##   omega_hat(k) = (n - n_k) / n                         (forma fechada)
##   theta_hat(k) = argmax l(theta, k; D)                 (numérico, eq. 8)
## Perfilada (eq. 9): k_hat = argmax_k l_p(k; D)
## Tipo de modificação: p_hat = omega_hat / (1 - pi_X(k_hat; theta_hat))
##   p < 1 : k-inflação | p = 1 : NB | p > 1 : k-deflação
###############################################################################

rm(list=ls(all=TRUE))
setwd("C:\\Marinho\\Trabalho\\Orientacoes\\k_MPS\\Programa")

## ---------------------------------------------------------------------------
## 1. Funções da distribuição
## ---------------------------------------------------------------------------

## f.m.p. da NB na parametrização da Tabela B12
dnb_b12 <- function(y, mu, phi, log = FALSE) dnbinom(y, size = phi, mu = mu, log = log)

## f.m.p. da k-MNB, parametrizada por omega
dkmnb <- function(y, mu, phi, omega, k, log = FALSE) {
  pk  <- dnb_b12(k, mu, phi)
  out <- ifelse(y == k, 1 - omega, omega * dnb_b12(y, mu, phi) / (1 - pk))
  if (log) log(out) else out
}

## Geração de amostras: com prob. (1 - omega) gera k; caso contrário,
## gera da k-subtraída (NB sem o valor k) por rejeição.
## Pode-se informar p (eq. 2) em vez de omega: omega = p * (1 - pi_X(k)).
rkmnb <- function(n, mu, phi, k, omega = NULL, p = NULL) {
  pk <- dnb_b12(k, mu, phi)
  if (is.null(omega)) {
    if (is.null(p)) stop("Informe omega ou p.")
    if (p < 0 || p > 1 / (1 - pk))
      stop(sprintf("p deve estar em [0, %.4f] (eq. 3).", 1 / (1 - pk)))
    omega <- p * (1 - pk)
  }
  y   <- rep(k, n)
  nao <- which(runif(n) < omega)          # observações vindas da k-SD
  for (i in nao) {
    repeat { z <- rnbinom(1, size = phi, mu = mu); if (z != k) break }
    y[i] <- z
  }
  y
}

## ---------------------------------------------------------------------------
## 2. Derivadas de log pi_X(j; mu, phi) (vetorizadas em j)
## ---------------------------------------------------------------------------
## log pi(j) = lgamma(phi+j) - lgamma(phi) - lgamma(j+1) + j log(mu)
##             + phi log(phi) - (j+phi) log(mu+phi)

## Gradiente: matriz length(j) x 2, colunas (d/dmu, d/dphi)
dlogpi <- function(j, mu, phi) {
  cbind(mu  = j / mu - (j + phi) / (mu + phi),
        phi = digamma(phi + j) - digamma(phi) + log(phi) + 1 -
              log(mu + phi) - (j + phi) / (mu + phi))
}

## Segundas derivadas: lista com d2/dmu2, d2/dmu dphi, d2/dphi2
d2logpi <- function(j, mu, phi) {
  list(mm = -j / mu^2 + (j + phi) / (mu + phi)^2,
       mp = (j - mu) / (mu + phi)^2,
       pp = trigamma(phi + j) - trigamma(phi) + 1 / phi -
            1 / (mu + phi) - (mu - j) / (mu + phi)^2)
}

## ---------------------------------------------------------------------------
## 3. Log-verossimilhança, escore e hessiana para theta = (mu, phi) (k fixo)
## ---------------------------------------------------------------------------

## l(theta, k; D) da eq. (8): parte que depende apenas de theta
loglik_theta <- function(theta, freq, k) {
  mu <- theta[1]; phi <- theta[2]
  j   <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk  <- sum(nj[j == k]); n <- sum(nj)
  sel <- j != k
  log1mpk <- log(-expm1(dnb_b12(k, mu, phi, log = TRUE)))   # log(1 - pi_X(k))
  -(n - nk) * log1mpk + sum(nj[sel] * dnb_b12(j[sel], mu, phi, log = TRUE))
}

## Escore U_theta = (U_mu, U_phi)
## d/dtheta [-log(1 - pk)] = pk / (1 - pk) * d log pk / dtheta
score_theta <- function(theta, freq, k) {
  mu <- theta[1]; phi <- theta[2]
  j  <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  pk <- dnb_b12(k, mu, phi)
  gk <- dlogpi(k, mu, phi)[1, ]
  U  <- (n - nk) * pk / (1 - pk) * gk +
        colSums(nj[sel] * dlogpi(j[sel], mu, phi))
  setNames(U, c("mu", "phi"))
}

## U_{theta theta} (2 x 2); a informação observada é J = -U_{theta theta}
## d2/dtheta2 [-log(1 - pk)] = pk/(1-pk) * H_k + pk/(1-pk)^2 * g_k g_k'
hess_theta <- function(theta, freq, k) {
  mu <- theta[1]; phi <- theta[2]
  j  <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  pk <- dnb_b12(k, mu, phi)
  gk <- dlogpi(k, mu, phi)[1, ]
  hk <- d2logpi(k, mu, phi)
  Hk <- matrix(c(hk$mm, hk$mp, hk$mp, hk$pp), 2, 2)
  hj <- d2logpi(j[sel], mu, phi)
  Hj <- matrix(c(sum(nj[sel] * hj$mm), sum(nj[sel] * hj$mp),
                 sum(nj[sel] * hj$mp), sum(nj[sel] * hj$pp)), 2, 2)
  H  <- (n - nk) * (pk / (1 - pk) * Hk + pk / (1 - pk)^2 * tcrossprod(gk)) + Hj
  dimnames(H) <- list(c("mu", "phi"), c("mu", "phi"))
  H
}

## ---------------------------------------------------------------------------
## 4. Ajuste para k fixo
## ---------------------------------------------------------------------------
## phi_max: limite superior para phi (phi -> Inf corresponde à Poisson).
fit_kmnb_fixed_k <- function(y, k, freq = table(y), phi_max = 1e6) {
  n  <- length(y)
  nk <- sum(y == k)
  ystar <- y[y != k]                              # Teorema 3.1: só as obs. != k
  ## São necessários ao menos 2 valores distintos != k para identificar (mu, phi)
  if (length(unique(ystar)) < 2) return(NULL)

  ## omega: forma fechada
  omega_hat <- (n - nk) / n

  ## theta: maximização numérica em eta = (log mu, log phi) (garante mu, phi > 0)
  ## Valores iniciais por momentos (das obs. != k)
  m0  <- mean(ystar); v0 <- var(ystar)
  phi0 <- if (v0 > m0) m0^2 / (v0 - m0) else 100
  phi0 <- min(max(phi0, 0.05), phi_max / 10)
  lo <- c(log(1e-8), log(1e-8))
  up <- c(log(max(ystar) + 10) + 2, log(phi_max))
  ini <- pmin(pmax(log(c(m0, phi0)), lo), up)

  ## Proteções numéricas: o L-BFGS-B do R para com erro se fn não for finita.
  ## Pontos com log-verossimilhança Inf/NaN recebem um valor grande e finito.
  grande <- 1e100
  fn <- function(eta) {
    v <- -loglik_theta(exp(eta), freq, k)
    if (is.finite(v)) v else grande
  }
  gr <- function(eta) {
    th <- exp(eta)
    g  <- -score_theta(th, freq, k) * th
    g[!is.finite(g)] <- 0
    g
  }
  opt <- tryCatch(optim(ini, fn, gr, method = "L-BFGS-B", lower = lo, upper = up),
                  error = function(e) NULL)
  ## Plano B: Nelder-Mead (sem gradiente), com os parâmetros projetados na caixa
  if (is.null(opt) || !is.finite(opt$value) || opt$value >= grande) {
    fn_caixa <- function(eta) fn(pmin(pmax(eta, lo), up))
    opt <- tryCatch(optim(ini, fn_caixa, method = "Nelder-Mead",
                          control = list(maxit = 2000)),
                    error = function(e) NULL)
    if (!is.null(opt)) opt$par <- pmin(pmax(opt$par, lo), up)
  }
  if (is.null(opt) || !is.finite(opt$value) || opt$value >= grande) return(NULL)
  theta_hat <- exp(opt$par)

  ## Refinamento por Newton-Raphson usando escore e hessiana analíticos
  for (it in 1:50) {
    U <- score_theta(theta_hat, freq, k)
    H <- hess_theta(theta_hat, freq, k)
    if (any(!is.finite(U)) || any(!is.finite(H))) break
    ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    if (any(ev >= 0)) break                      # hessiana não negativa-definida
    if (rcond(H) < 1e-12) break                  # hessiana mal condicionada
    novo <- tryCatch(theta_hat - solve(H, U), error = function(e) NULL)
    if (is.null(novo) || any(!is.finite(novo))) break
    if (any(novo <= 0) || novo[2] > phi_max) break
    l_novo  <- loglik_theta(novo, freq, k)
    l_atual <- loglik_theta(theta_hat, freq, k)
    if (!is.finite(l_novo) || l_novo < l_atual - 1e-8) break
    if (max(abs(novo - theta_hat)) < 1e-10) { theta_hat <- novo; break }
    theta_hat <- novo
  }
  mu_hat <- theta_hat[1]; phi_hat <- theta_hat[2]

  ## Log-verossimilhança perfilada (eq. 9); convenção 0 * log(0) = 0
  l_omega <- (if (nk > 0) nk * log((1 - omega_hat) / omega_hat) else 0) +
             n * log(omega_hat)
  l_theta <- loglik_theta(theta_hat, freq, k)
  lp      <- l_omega + l_theta
  if (!is.finite(lp)) return(NULL)

  ## Tipo de modificação
  pk    <- dnb_b12(k, mu_hat, phi_hat)
  p_hat <- omega_hat / (1 - pk)

  ## Medidas de evidência (Seção 3.1) sobre os valores distintos observados J
  J     <- as.numeric(names(freq))
  Pj    <- as.numeric(freq) / n
  pihat <- dkmnb(J, mu_hat, phi_hat, omega_hat, k)
  Ed  <- sqrt(sum((Pj - pihat)^2))
  KL  <- sum(Pj * log(Pj / pihat))
  SKL <- KL + sum(ifelse(pihat > 0, pihat * log(pihat / Pj), 0))   # 0 log 0 = 0

  list(k = k, nk = nk, mu = mu_hat, phi = phi_hat, omega = omega_hat,
       p = p_hat, logLik = lp, score = score_theta(theta_hat, freq, k),
       hess = hess_theta(theta_hat, freq, k), phi_na_fronteira = phi_hat >= 0.999 * phi_max,
       Ed = Ed, KL = KL, SKL = SKL)
}

## ---------------------------------------------------------------------------
## 5. NB usual (sem modificação), para comparação
## ---------------------------------------------------------------------------
fit_nb <- function(y, phi_max = 1e6) {
  m0 <- mean(y); v0 <- var(y)
  phi0 <- if (v0 > m0) m0^2 / (v0 - m0) else 100
  ## Para a NB, o EMV de mu é a média amostral; otimiza-se só em phi
  opt <- optimize(function(lp) sum(dnb_b12(y, m0, exp(lp), log = TRUE)),
                  interval = c(log(1e-8), log(phi_max)), maximum = TRUE)
  list(mu = m0, phi = exp(opt$maximum), logLik = opt$objective)
}

## ---------------------------------------------------------------------------
## 6. Perfilada em k e ajuste final
## ---------------------------------------------------------------------------
## k_grid: valores candidatos de k (por padrão, os valores distintos observados,
## k em D, como na Seção 3).
fit_kmnb <- function(y, k_grid = sort(unique(y)), plot = TRUE, phi_max = 1e6) {
  y    <- as.integer(y)
  n    <- length(y)
  freq <- table(y)

  ## Um k candidato com problema numérico sai do perfil, sem derrubar o ajuste
  fits <- lapply(k_grid, function(k)
    tryCatch(fit_kmnb_fixed_k(y, k, freq, phi_max), error = function(e) NULL))
  ok   <- !vapply(fits, is.null, logical(1))
  if (!any(ok)) stop("nenhum valor de k pôde ser ajustado")
  fits <- fits[ok]; k_grid <- k_grid[ok]

  perfil <- data.frame(
    k      = k_grid,
    n_k    = sapply(fits, `[[`, "nk"),
    mu     = sapply(fits, `[[`, "mu"),
    phi    = sapply(fits, `[[`, "phi"),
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
  if (best$phi_na_fronteira)
    warning("phi_hat atingiu phi_max: o ajuste se aproxima da k-MP (Poisson).")

  ## Erros-padrão via informação observada
  ## (J é bloco-diagonal em omega e theta = (mu, phi))
  nk     <- best$nk
  J_tt   <- -best$hess
  V_t    <- matrix(NA_real_, 2, 2)
  if (all(is.finite(J_tt)) &&
      all(eigen(J_tt, symmetric = TRUE, only.values = TRUE)$values > 0) &&
      rcond(J_tt) > 1e-12)                      # informação bem condicionada
    V_t <- tryCatch(solve(J_tt), error = function(e) matrix(NA_real_, 2, 2))
  J_ww   <- nk / (1 - best$omega)^2 + (n - nk) / best$omega^2   # = -U_omega,omega
  var_w  <- if (nk > 0 && nk < n) 1 / J_ww else NA
  ## Método delta para p = omega / (1 - pi_X(k; mu, phi))
  pk     <- dnb_b12(k_hat, best$mu, best$phi)
  dpk    <- pk * dlogpi(k_hat, best$mu, best$phi)[1, ]            # (d/dmu, d/dphi)
  grad_w <- 1 / (1 - pk)
  grad_t <- best$omega * dpk / (1 - pk)^2
  var_p  <- grad_w^2 * var_w + drop(t(grad_t) %*% V_t %*% grad_t)

  est <- data.frame(
    parametro   = c("k", "mu", "phi", "omega", "p"),
    estimativa  = c(k_hat, best$mu, best$phi, best$omega, best$p),
    erro_padrao = c(NA, sqrt(V_t[1, 1]), sqrt(V_t[2, 2]), sqrt(var_w), sqrt(var_p))
  )

  tipo <- if (!is.finite(best$p)) "indefinido" else
          if (abs(best$p - 1) < 1e-8) "sem modificação (NB)" else
          if (best$p < 1) sprintf("%d-inflação", k_hat) else
          sprintf("%d-deflação", k_hat)

  ## Poisson e NB usuais para referência
  ll_pois <- sum(dpois(y, mean(y), log = TRUE))
  nb      <- fit_nb(y, phi_max)
  comparacao <- data.frame(
    modelo = c("Poisson", "NB", sprintf("%d-MNB", k_hat)),
    logLik = c(ll_pois, nb$logLik, best$logLik),
    npar   = c(1, 2, 4),                        # k-MNB: mu, phi, omega e k
    AIC    = c(-2 * ll_pois + 2, -2 * nb$logLik + 2 * 2, -2 * best$logLik + 2 * 4)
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
    ef    <- n * dkmnb(tt, best$mu, best$phi, best$omega, k_hat)
    ef_nb <- n * dnb_b12(tt, nb$mu, nb$phi)
    bp <- barplot(tabulate(y + 1, nbins = max(J) + 1), names.arg = tt,
                  ylim = c(0, max(c(freq, ef, ef_nb)) * 1.25), col = "grey85",
                  xlab = "y", ylab = "Frequency",
                  main = sprintf("Fit %d-MNB", k_hat))
    points(bp, ef, pch = 19, col = "red", type = "b")
    points(bp, ef_nb, pch = 17, col = "blue", type = "b", lty = 3)

    usr <- par("usr")                      # limites do 2º quadro: x1, x2, y1, y2
    legend(x = usr[2], y = usr[4],         # canto superior direito do 2º quadro
           legend = c("Observed", sprintf("%d-MNB", k_hat), "NB"),
           pch = c(15, 19, 17), col = c("grey70", "red", "blue"),
           xjust = 1, yjust = 1, bty = "n", cex = 0.85)
  }

  list(estimativas = est, tipo = tipo, perfil = perfil,
       comparacao = comparacao, k_hat = k_hat)
}

###############################################################################
## 7. Exemplos com dados simulados
###############################################################################
set.seed(2026)

## (a) 6-inflação: mu = 4, phi = 3, p = 0.7  (0 < p < 1)
y1   <- rkmnb(n = 300, mu = 4, phi = 3, k = 6, p = 0.7)
x11()
fit1 <- fit_kmnb(y1)
fit1$estimativas
fit1$tipo
fit1$perfil
fit1$comparacao

## k pelas medidas de evidência da Seção 3.1 (menor valor = melhor)
with(fit1$perfil, c(Ed = k[which.min(Ed)], KL = k[which.min(KL)],
                    SKL = k[which.min(SKL)]))


## (b) 3-deflação: mu = 4, phi = 3, p = 1.12
##     (1 < p < 1/(1 - dnbinom(3, size = 3, mu = 4)) ≈ 1.172)
y2   <- rkmnb(n = 300, mu = 4, phi = 3, k = 3, p = 1.12)
x11()
fit2 <- fit_kmnb(y2, k_grid = 0:15)
fit2$estimativas
fit2$tipo
fit2$perfil
fit2$comparacao

## k pelas medidas de evidência da Seção 3.1 (menor valor = melhor)
with(fit2$perfil, c(Ed = k[which.min(Ed)], KL = k[which.min(KL)],
                    SKL = k[which.min(SKL)]))
