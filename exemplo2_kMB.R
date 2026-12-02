###############################################################################
## Ilustração 5.2 (k-MB): número de consoantes em palavras de três letras
## em inglês (m = 3, n = 470). Ajuste da k-MB para k = 1, 2, 3, k_hat pela
## perfilada, ICs de Wald (informação observada + delta) e IC de Bonferroni para p.
## Parametrização da Tabela B12 (linha B): média mu, 0 < mu < m,
##   pi_X(y; mu) = C(m, y) (mu/m)^y (1 - mu/m)^(m - y)  = dbinom(y, m, mu/m)
## Gera Fig_Profile_Words.eps e Fig_Fit_Words.eps.
###############################################################################
rm(list = ls(all = TRUE))
setwd("C:\\Marinho\\Trabalho\\Orientacoes\\k_MPS\\Programa")

## ---------------------------------------------------------------------------
## Funções da k-MB (mesma estrutura de kmd_poisson.R)
## ---------------------------------------------------------------------------
db_b12 <- function(y, mu, m, log = FALSE) dbinom(y, m, mu / m, log = log)
dkmb   <- function(y, mu, omega, k, m) {
  pk <- db_b12(k, mu, m)
  ifelse(y == k, 1 - omega, omega * db_b12(y, mu, m) / (1 - pk))
}
g1 <- function(j, mu, m) j / mu - (m - j) / (m - mu)            # d log pi / d mu
g2 <- function(j, mu, m) -j / mu^2 - (m - j) / (m - mu)^2       # d2 log pi / d mu2

loglik_mu <- function(mu, freq, k, m) {
  j <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  -(n - nk) * log(-expm1(db_b12(k, mu, m, log = TRUE))) +
    sum(nj[sel] * db_b12(j[sel], mu, m, log = TRUE))
}
score_mu <- function(mu, freq, k, m) {
  j <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  pk <- db_b12(k, mu, m)
  (n - nk) * pk / (1 - pk) * g1(k, mu, m) + sum(nj[sel] * g1(j[sel], mu, m))
}
hess_mu <- function(mu, freq, k, m) {
  j <- as.numeric(names(freq)); nj <- as.numeric(freq)
  nk <- sum(nj[j == k]); n <- sum(nj); sel <- j != k
  pk <- db_b12(k, mu, m); dpk <- pk * g1(k, mu, m)
  d2pk <- pk * (g1(k, mu, m)^2 + g2(k, mu, m))
  (n - nk) * (d2pk * (1 - pk) + dpk^2) / (1 - pk)^2 + sum(nj[sel] * g2(j[sel], mu, m))
}

fit_kmb_fixed_k <- function(y, k, m, freq = table(y)) {
  n <- length(y); nk <- sum(y == k)
  if (nk == n) return(NULL)
  omega <- (n - nk) / n
  ## mu em (0, m): maximização em t = logit(mu/m)
  opt <- optimize(function(t) loglik_mu(m * plogis(t), freq, k, m),
                  interval = c(-20, 20), maximum = TRUE)
  mu <- m * plogis(opt$maximum)
  for (it in 1:50) {                                 # refinamento Newton-Raphson
    U <- score_mu(mu, freq, k, m); H <- hess_mu(mu, freq, k, m)
    if (!is.finite(U) || !is.finite(H) || H >= 0) break
    novo <- mu - U / H
    if (!(novo > 0 && novo < m)) break
    if (abs(novo - mu) < 1e-12) { mu <- novo; break }
    mu <- novo
  }
  lp <- (if (nk > 0) nk * log((1 - omega) / omega) else 0) + n * log(omega) +
        loglik_mu(mu, freq, k, m)
  pk <- db_b12(k, mu, m)
  J  <- as.numeric(names(freq)); Pj <- as.numeric(freq) / n
  pihat <- dkmb(J, mu, omega, k, m)
  Ed  <- sqrt(sum((Pj - pihat)^2)); KL <- sum(Pj * log(Pj / pihat))
  SKL <- KL + sum(pihat * log(pihat / Pj))
  list(k = k, nk = nk, mu = mu, omega = omega, p = omega / (1 - pk), logLik = lp,
       hess = hess_mu(mu, freq, k, m), Ed = Ed, KL = KL, SKL = SKL)
}

## ---------------------------------------------------------------------------
## Dados e ajustes
## ---------------------------------------------------------------------------
m    <- 3
y    <- rep(1:3, c(76, 378, 16))
n    <- length(y); freq <- table(y)
alfa <- 0.05; z <- qnorm(1 - alfa / 2)

ks    <- sort(unique(y))
fits  <- lapply(ks, function(k) fit_kmb_fixed_k(y, k, m, freq))
delta <- length(fits)
zB    <- qnorm(1 - alfa / (2 * delta))

tab <- do.call(rbind, lapply(fits, function(f) {
  var_mu <- -1 / f$hess
  var_w  <- f$omega * (1 - f$omega) / n
  pk     <- db_b12(f$k, f$mu, m); dpk <- pk * g1(f$k, f$mu, m)
  ep_p   <- sqrt(var_w / (1 - pk)^2 + (f$omega * dpk / (1 - pk)^2)^2 * var_mu)
  p_max  <- 1 / (1 - pk)
  data.frame(k = f$k, lp = f$logLik,
             mu = f$mu, mu_li = f$mu - z * sqrt(var_mu), mu_ls = f$mu + z * sqrt(var_mu),
             p = f$p, p_li = f$p - z * ep_p, p_ls = f$p + z * ep_p,
             pB_li = max(0, f$p - zB * ep_p), pB_ls = min(p_max, f$p + zB * ep_p),
             p_max = p_max, Ed = f$Ed, KL = f$KL, SKL = f$SKL)
}))
k_hat <- tab$k[which.max(tab$lp)]

## Binomial tradicional: mu_hat = media; Var(mu_hat) = mu (m - mu) / (m n)
mu_B <- mean(y); ep_B <- sqrt(mu_B * (m - mu_B) / (m * n))
ll_B <- sum(db_b12(y, mu_B, m, log = TRUE))
Pj   <- as.numeric(freq) / n; piB <- db_b12(ks, mu_B, m)
medB <- c(Ed = sqrt(sum((Pj - piB)^2)), KL = sum(Pj * log(Pj / piB)))
medB["SKL"] <- medB[["KL"]] + sum(piB * log(piB / Pj))

cat(sprintf("Binomial: mu = %.2f (%.2f; %.2f), logLik = %.2f\n",
            mu_B, mu_B - z * ep_B, mu_B + z * ep_B, ll_B)); print(round(medB, 3))
print(round(tab, 3)); cat("k_hat =", k_hat, "| delta =", delta, "| z_Bonf =", round(zB, 3), "\n")

## ---------------------------------------------------------------------------
## Figura (a): perfilada
## ---------------------------------------------------------------------------
setEPS()
postscript("Fig_Profile_Words.eps", width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
plot(tab$k, tab$lp, type = "b", pch = 21, bg = "white", lwd = 1.5,
     ylim = range(c(tab$lp, ll_B)) + c(-12, 15), xaxt = "n",
     xlab = expression(italic(k)), ylab = expression(italic(l)[p](italic(k))))
axis(1, at = tab$k)
abline(h = ll_B, lty = 2, col = "grey40")
text(max(tab$k), ll_B, "Binomial", pos = 3, cex = 0.85, col = "grey30")
points(k_hat, max(tab$lp), pch = 19, cex = 1.5)
text(k_hat, max(tab$lp), bquote(hat(italic(k)) == .(k_hat)), pos = 2, cex = 0.9)
dev.off()

## ---------------------------------------------------------------------------
## Figura (b): observado x esperado, y = 0, ..., m
## ---------------------------------------------------------------------------
yy  <- 0:m
obs <- tabulate(y + 1, nbins = m + 1)
f   <- fits[[which(ks == k_hat)]]
ek  <- n * dkmb(yy, f$mu, f$omega, k_hat, m)
eB  <- n * db_b12(yy, mu_B, m)
setEPS()
postscript("Fig_Fit_Words.eps", width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
bp <- barplot(obs, names.arg = yy, col = "grey85", border = "grey55",
              ylim = c(0, max(obs, ek, eB) * 1.15),
              xlab = expression(italic(y)), ylab = "Frequency")
lines(bp, eB, type = "b", pch = 24, bg = "white", lty = 2, col = "grey40")
lines(bp, ek, type = "b", pch = 19, lwd = 1.5)
legend("topleft", c("Observed", sprintf("%d-MB", k_hat), "Binomial"),
       pch = c(22, 19, 24), pt.bg = c("grey85", "black", "white"),
       col = c("grey55", "black", "grey40"), lty = c(NA, 1, 2), bty = "n", cex = 0.85)
dev.off()
