###############################################################################
## Ilustração 5.3 (k-MG): número de dias consecutivos com retorno diário negativo
## do dólar (em reais) até a ocorrência de um retorno positivo (n = 173).
## Ajuste da k-MG para k = 0, ..., 5, k_hat pela perfilada, ICs de Wald
## (informação observada + delta), IC de Bonferroni para p e TRV contra a geométrica.
## Parametrização da Tabela B12 (linha G): média mu > 0,
##   pi_X(y; mu) = (mu / (1 + mu))^y / (1 + mu)  = dgeom(y, prob = 1 / (1 + mu))
## Gera Fig_Profile_VarDolar.eps e Fig_Fit_VarDolar.eps.
###############################################################################
rm(list = ls(all = TRUE))
setwd("C:\\Marinho\\Trabalho\\Orientacoes\\k_MPS\\Programa")

## ---------------------------------------------------------------------------
## Funções da k-MG (mesma estrutura de kmd_poisson.R)
## ---------------------------------------------------------------------------
dg_b12 <- function(y, mu, log = FALSE) dgeom(y, prob = 1 / (1 + mu), log = log)
dkmg   <- function(y, mu, omega, k) {
  pk <- dg_b12(k, mu)
  ifelse(y == k, 1 - omega, omega * dg_b12(y, mu) / (1 - pk))
}
g1 <- function(j, mu) j / mu - (j + 1) / (1 + mu)              # d log pi / d mu
g2 <- function(j, mu) -j / mu^2 + (j + 1) / (1 + mu)^2         # d2 log pi / d mu2

loglik_mu <- function(mu, freq, k) {
  j <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  -(n - nk) * log(-expm1(dg_b12(k, mu, log = TRUE))) +
    sum(nj[sel] * dg_b12(j[sel], mu, log = TRUE))
}
score_mu <- function(mu, freq, k) {
  j <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  pk <- dg_b12(k, mu)
  (n - nk) * pk / (1 - pk) * g1(k, mu) + sum(nj[sel] * g1(j[sel], mu))
}
hess_mu <- function(mu, freq, k) {
  j <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  pk <- dg_b12(k, mu); dpk <- pk * g1(k, mu)
  d2pk <- pk * (g1(k, mu)^2 + g2(k, mu))
  (n - nk) * (d2pk * (1 - pk) + dpk^2) / (1 - pk)^2 + sum(nj[sel] * g2(j[sel], mu))
}

fit_kmg_fixed_k <- function(y, k, freq = table(y)) {
  n <- length(y); nk <- sum(y == k)
  if (nk == n) return(NULL)
  omega <- (n - nk) / n
  opt <- optimize(function(e) loglik_mu(exp(e), freq, k),
                  interval = c(log(1e-6), log(max(y) + 50)), maximum = TRUE)
  mu <- exp(opt$maximum)
  for (it in 1:50) {                                 # refinamento Newton-Raphson
    U <- score_mu(mu, freq, k); H <- hess_mu(mu, freq, k)
    if (!is.finite(U) || !is.finite(H) || H >= 0) break
    novo <- mu - U / H
    if (!(novo > 0)) break
    if (abs(novo - mu) < 1e-12) { mu <- novo; break }
    mu <- novo
  }
  lp <- (if (nk > 0) nk * log((1 - omega) / omega) else 0) + n * log(omega) +
        loglik_mu(mu, freq, k)
  pk <- dg_b12(k, mu)
  J  <- as.numeric(names(freq)); Pj <- as.numeric(freq) / n
  pihat <- dkmg(J, mu, omega, k)
  Ed  <- sqrt(sum((Pj - pihat)^2)); KL <- sum(Pj * log(Pj / pihat))
  SKL <- KL + sum(pihat * log(pihat / Pj))
  list(k = k, nk = nk, mu = mu, omega = omega, p = omega / (1 - pk), logLik = lp,
       hess = hess_mu(mu, freq, k), Ed = Ed, KL = KL, SKL = SKL)
}

## ---------------------------------------------------------------------------
## Dados e ajustes
## ---------------------------------------------------------------------------
y    <- rep(0:5, c(81, 57, 25, 7, 2, 1))
n    <- length(y); freq <- table(y)
alfa <- 0.05; z <- qnorm(1 - alfa / 2)

ks    <- sort(unique(y))
fits  <- lapply(ks, function(k) fit_kmg_fixed_k(y, k, freq))
delta <- length(fits)
zB    <- qnorm(1 - alfa / (2 * delta))

tab <- do.call(rbind, lapply(fits, function(f) {
  var_mu <- -1 / f$hess
  var_w  <- f$omega * (1 - f$omega) / n
  pk     <- dg_b12(f$k, f$mu); dpk <- pk * g1(f$k, f$mu)
  ep_p   <- sqrt(var_w / (1 - pk)^2 + (f$omega * dpk / (1 - pk)^2)^2 * var_mu)
  p_max  <- 1 / (1 - pk)
  data.frame(k = f$k, lp = f$logLik,
             mu = f$mu, mu_li = f$mu - z * sqrt(var_mu), mu_ls = f$mu + z * sqrt(var_mu),
             p = f$p, p_li = max(0, f$p - z * ep_p), p_ls = min(p_max, f$p + z * ep_p),
             pB_li = max(0, f$p - zB * ep_p), pB_ls = min(p_max, f$p + zB * ep_p),
             p_max = p_max, Ed = f$Ed, KL = f$KL, SKL = f$SKL)
}))
k_hat <- tab$k[which.max(tab$lp)]

## Geométrica tradicional: mu_hat = media; Var(mu_hat) = mu (1 + mu) / n
mu_G <- mean(y); ep_G <- sqrt(mu_G * (1 + mu_G) / n)
ll_G <- sum(dg_b12(y, mu_G, log = TRUE))
Pj   <- as.numeric(freq) / n; piG <- dg_b12(ks, mu_G)
medG <- c(Ed = sqrt(sum((Pj - piG)^2)), KL = sum(Pj * log(Pj / piG)))
medG["SKL"] <- medG[["KL"]] + sum(piG * log(piG / Pj))

## TRV k_hat-MG contra geométrica, com correção de Bonferroni pelos delta candidatos
T_trv <- 2 * (max(tab$lp) - ll_G)
cat(sprintf("TRV = %.2f | crítico (Bonferroni) = %.2f | p-valor ajustado = %.4f\n",
            T_trv, qchisq(1 - alfa / delta, 1), min(1, delta * pchisq(T_trv, 1, lower.tail = FALSE))))

cat(sprintf("Geométrica: mu = %.2f (%.2f; %.2f), logLik = %.2f\n",
            mu_G, mu_G - z * ep_G, mu_G + z * ep_G, ll_G)); print(round(medG, 3))
print(round(tab, 3)); cat("k_hat =", k_hat, "| delta =", delta, "| z_Bonf =", round(zB, 3), "\n")

## ---------------------------------------------------------------------------
## Figura (a): perfilada
## ---------------------------------------------------------------------------
setEPS()
postscript("Fig_Profile_VarDolar.eps", width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
plot(tab$k, tab$lp, type = "b", pch = 21, bg = "white", lwd = 1.5,
     ylim = range(c(tab$lp, ll_G)) + c(-0.8, 0.9), xaxt = "n",
     xlab = expression(italic(k)), ylab = expression(italic(l)[p](italic(k))))
axis(1, at = tab$k)
abline(h = ll_G, lty = 2, col = "grey40")
text(1, ll_G, "Geometric", pos = 3, cex = 0.85, col = "grey30")
points(k_hat, max(tab$lp), pch = 19, cex = 1.5)
text(k_hat, max(tab$lp), bquote(hat(italic(k)) == .(k_hat)), pos = 4, cex = 0.9)
dev.off()

## ---------------------------------------------------------------------------
## Figura (b): observado x esperado
## ---------------------------------------------------------------------------
yy  <- 0:max(y)
obs <- tabulate(y + 1, nbins = max(y) + 1)
f   <- fits[[which(ks == k_hat)]]
ek  <- n * dkmg(yy, f$mu, f$omega, k_hat)
eG  <- n * dg_b12(yy, mu_G)
setEPS()
postscript("Fig_Fit_VarDolar.eps", width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
bp <- barplot(obs, names.arg = yy, col = "grey85", border = "grey55",
              ylim = c(0, max(obs, ek, eG) * 1.15),
              xlab = expression(italic(y)), ylab = "Frequency")
lines(bp, eG, type = "b", pch = 24, bg = "white", lty = 2, col = "grey40")
lines(bp, ek, type = "b", pch = 19, lwd = 1.5)
legend("topright", c("Observed", sprintf("%d-MG", k_hat), "Geometric"),
       pch = c(22, 19, 24), pt.bg = c("grey85", "black", "white"),
       col = c("grey55", "black", "grey40"), lty = c(NA, 1, 2), bty = "n", cex = 0.85)
dev.off()
