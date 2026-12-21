###############################################################################
## Example 3 (Section 5.3, Tables 12-13, Figures 10-11), k-MNB distribution:
## índice CPOD (DMFT) de crianças de 12 anos no Irã (1991),
## n = 1045. Ajuste da k-MNB para os 18 valores observados, k_hat pela perfilada,
## ICs de Wald (informação observada + delta), IC de Bonferroni para p e
## TRV contra a NB. Usa as funções de kmd_negbin.R.
## Gera Fig_Profile_DMFT.eps e Fig_Fit_DMFT.eps.
###############################################################################
## Run from the root of the repository, e.g.  Rscript examples/example3_kMNB_DMFT.R
## Outputs are written to output/.
dir.create("output", showWarnings = FALSE)

## Carrega SOMENTE as funções de kmd_negbin.R
carregar_funcoes <- function(arquivo, encoding = "UTF-8", envir = globalenv()) {
  ex <- parse(arquivo, encoding = encoding)
  eh_funcao <- vapply(ex, function(e)
    is.call(e) &&
      (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
      is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function")),
    logical(1))
  for (e in ex[eh_funcao]) eval(e, envir)
  invisible(vapply(ex[eh_funcao], function(e) as.character(e[[2]]), ""))
}
carregar_funcoes(file.path("R", "kmd_negbin.R"))

## Dados
vals <- c(0:15, 17, 19)
fq   <- c(652, 55, 69, 56, 75, 36, 29, 22, 22, 11, 6, 2, 2, 1, 4, 1, 1, 1)
y    <- rep(vals, fq)
n    <- length(y); freq <- table(y)
alfa <- 0.05; z <- qnorm(1 - alfa / 2)

## Ajuste da k-MNB para cada k candidato
ks    <- sort(unique(y))
fits  <- lapply(ks, function(k)
  tryCatch(fit_kmnb_fixed_k(y, k, freq), error = function(e) NULL))
ok    <- !vapply(fits, is.null, logical(1)); fits <- fits[ok]; ks <- ks[ok]
delta <- length(fits)
zB    <- qnorm(1 - alfa / (2 * delta))

ic <- function(est, ep, zz, lim_sup = Inf)
  c(li = max(0, est - zz * ep), ls = min(lim_sup, est + zz * ep))

tab <- do.call(rbind, lapply(fits, function(f) {
  Jt <- -f$hess
  V  <- if (all(eigen(Jt, symmetric = TRUE, only.values = TRUE)$values > 0))
          solve(Jt) else matrix(NA, 2, 2)
  var_w <- f$omega * (1 - f$omega) / n
  pk    <- dnb_b12(f$k, f$mu, f$phi)
  dpk   <- pk * dlogpi(f$k, f$mu, f$phi)[1, ]
  g     <- f$omega * dpk / (1 - pk)^2
  ep_p  <- sqrt(var_w / (1 - pk)^2 + drop(t(g) %*% V %*% g))
  p_max <- 1 / (1 - pk)
  a  <- ic(f$mu,  sqrt(V[1, 1]), z); b <- ic(f$phi, sqrt(V[2, 2]), z)
  c95 <- ic(f$p, ep_p, z, p_max);    cB <- ic(f$p, ep_p, zB, p_max)
  data.frame(k = f$k, lp = f$logLik, mu = f$mu, mu_li = a[1], mu_ls = a[2],
             phi = f$phi, phi_li = b[1], phi_ls = b[2],
             p = f$p, p_li = c95[1], p_ls = c95[2], pB_li = cB[1], pB_ls = cB[2],
             p_max = p_max, Ed = f$Ed, KL = f$KL, SKL = f$SKL, row.names = NULL)
}))
k_hat <- tab$k[which.max(tab$lp)]

## NB tradicional: EPs pela informação observada 2 x 2
nb   <- fit_nb(y)
j    <- as.numeric(names(freq)); nj <- as.numeric(freq)
h    <- d2logpi(j, nb$mu, nb$phi)
JN   <- -matrix(c(sum(nj * h$mm), sum(nj * h$mp), sum(nj * h$mp), sum(nj * h$pp)), 2, 2)
VN   <- solve(JN)
Pj   <- nj / n; piN <- dnb_b12(j, nb$mu, nb$phi)
medN <- c(Ed = sqrt(sum((Pj - piN)^2)), KL = sum(Pj * log(Pj / piN)))
medN["SKL"] <- medN[["KL"]] + sum(piN * log(piN / Pj))
cat(sprintf("NB: mu = %.2f (%.2f; %.2f), phi = %.2f (%.2f; %.2f), logLik = %.2f\n",
            nb$mu, nb$mu - z * sqrt(VN[1, 1]), nb$mu + z * sqrt(VN[1, 1]),
            nb$phi, nb$phi - z * sqrt(VN[2, 2]), nb$phi + z * sqrt(VN[2, 2]), nb$logLik))
print(round(medN, 3))
print(round(tab, 3))

## TRV k_hat-MNB contra NB, com correção de Bonferroni
T_trv <- 2 * (max(tab$lp) - nb$logLik)
cat(sprintf("k_hat = %d | delta = %d | z_Bonf = %.2f | TRV = %.2f | crítico = %.2f\n",
            k_hat, delta, zB, T_trv, qchisq(1 - alfa / delta, 1)))

## Figura: perfilada
setEPS()
postscript(file.path("output", "Fig_Profile_DMFT.eps"), width = 4.6, height = 3.6, family = "Times")
par(mar = c(4, 4.6, 1, 1), las = 1)
plot(tab$k, tab$lp, type = "p", pch = 21, bg = "white", lwd = 1.3,
     ylim = range(c(tab$lp, nb$logLik)) + c(-9, 6), xaxt = "n",
     xlab = expression(italic(k)), ylab = expression(italic(l)[p](italic(k))))
axis(1, at = seq(0, 18, 2))
abline(h = nb$logLik, lty = 2, col = "grey40")
text(19, nb$logLik, "Negative binomial", pos = 1, cex = 0.85, col = "grey30", adj = 1)
points(k_hat, max(tab$lp), pch = 19, cex = 1.4)
text(k_hat, max(tab$lp), bquote(hat(italic(k)) == .(k_hat)), pos = 4, cex = 0.9)
dev.off()

## Figura: observado x esperado (barra de y = 0 truncada em YMAX)
yy  <- 0:max(y)
obs <- tabulate(y + 1, nbins = max(y) + 1)
f   <- fits[[which(ks == k_hat)]]
ek  <- n * dkmnb(yy, f$mu, f$phi, f$omega, k_hat)
eN  <- n * dnb_b12(yy, nb$mu, nb$phi)
YMAX <- 160
setEPS()
postscript(file.path("output", "Fig_Fit_DMFT.eps"), width = 4.6, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
bp <- barplot(pmin(obs, YMAX), names.arg = yy, col = "grey85", border = "grey55",
              ylim = c(0, YMAX), xlab = expression(italic(y)), ylab = "Frequency")
lines(bp, pmin(eN, YMAX * 1.5), type = "b", pch = 24, bg = "white", lty = 2,
      col = "grey40", xpd = FALSE)
lines(bp, pmin(ek, YMAX * 1.5), type = "b", pch = 19, lwd = 1.4, xpd = FALSE)
text(bp[8], YMAX * 0.62, sprintf("y = 0: observed %d\n%d-MNB %.1f, NB %.1f",
                                 obs[1], k_hat, ek[1], eN[1]), adj = 0, cex = 0.75)
legend("topright", c("Observed", sprintf("%d-MNB", k_hat), "Negative binomial"),
       pch = c(22, 19, 24), pt.bg = c("grey85", "black", "white"),
       col = c("grey55", "black", "grey40"), lty = c(NA, 1, 2), bty = "n", cex = 0.85)
dev.off()
