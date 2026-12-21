###############################################################################
## Example 1 (Section 5.1, Tables 8-9, Figures 5-6), k-MP distribution:
## número de infecções urinárias em homens com HIV
## (Hoepelman et al., 1992). Ajuste da k-MP para k = 0, 1, 2, 3, k_hat pela
## perfilada, ICs de Wald (informação observada + delta) e IC de Bonferroni para p.
## Gera Fig_Profile_RegUTI.eps e Fig_Fit_RegUTI.eps.
###############################################################################
## Run from the root of the repository, e.g.  Rscript examples/example1_kMP_UTI.R
## Outputs are written to output/.
dir.create("output", showWarnings = FALSE)

## Carrega SOMENTE as funções de kmd_poisson.R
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
carregar_funcoes(file.path("R", "kmd_poisson.R"))

## Dados
y    <- rep(0:3, c(81, 9, 7, 1))
n    <- length(y)
freq <- table(y)
alfa <- 0.05
z    <- qnorm(1 - alfa / 2)

## Ajuste para cada k candidato
ks   <- sort(unique(y))
fits <- lapply(ks, function(k) fit_kmpois_fixed_k(y, k, freq))
delta <- length(fits)
zB    <- qnorm(1 - alfa / (2 * delta))                 # Bonferroni

tab <- do.call(rbind, lapply(fits, function(f) {
  nk    <- f$nk
  var_l <- -1 / f$hess
  var_w <- f$omega * (1 - f$omega) / n                   # = 1 / (-U_ww)
  pk    <- dpois(f$k, f$lambda)
  dpk   <- pk * (f$k / f$lambda - 1)
  ep_p  <- sqrt(var_w / (1 - pk)^2 + (f$omega * dpk / (1 - pk)^2)^2 * var_l)
  p_max <- 1 / (1 - pk)                                  # limite do espaço paramétrico
  data.frame(k = f$k, lp = f$logLik,
             mu = f$lambda, mu_li = f$lambda - z * sqrt(var_l),
             mu_ls = f$lambda + z * sqrt(var_l),
             p = f$p, p_li = f$p - z * ep_p, p_ls = f$p + z * ep_p,
             pB_li = max(0, f$p - zB * ep_p), pB_ls = min(p_max, f$p + zB * ep_p),
             p_max = p_max, Ed = f$Ed, KL = f$KL, SKL = f$SKL)
}))
k_hat <- tab$k[which.max(tab$lp)]

## Poisson tradicional
mu_P  <- mean(y); ep_P <- sqrt(mu_P / n)
ll_P  <- sum(dpois(y, mu_P, log = TRUE))
Pj    <- as.numeric(freq) / n; piP <- dpois(ks, mu_P)
medP  <- c(Ed = sqrt(sum((Pj - piP)^2)), KL = sum(Pj * log(Pj / piP)))
medP["SKL"] <- medP[["KL"]] + sum(piP * log(piP / Pj))

cat(sprintf("Poisson: mu = %.2f (%.2f; %.2f), logLik = %.2f\n",
            mu_P, mu_P - z * ep_P, mu_P + z * ep_P, ll_P)); print(round(medP, 3))
print(round(tab, 3)); cat("k_hat =", k_hat, "| delta =", delta, "| z_Bonf =", round(zB, 3), "\n")

## Figura (a): perfilada
setEPS()
postscript(file.path("output", "Fig_Profile_RegUTI.eps"), width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
plot(tab$k, tab$lp, type = "p", pch = 21, bg = "white", lwd = 1.5,
     ylim = range(c(tab$lp, ll_P)) + c(-0.8, 1), xaxt = "n",
     xlab = expression(italic(k)), ylab = expression(italic(l)[p](italic(k))))
axis(1, at = tab$k)
abline(h = ll_P, lty = 2, col = "grey40")
text(max(tab$k), ll_P, "Poisson", pos = 3, cex = 0.85, col = "grey30")
points(k_hat, max(tab$lp), pch = 19, cex = 1.5)
text(k_hat, max(tab$lp), bquote(hat(italic(k)) == .(k_hat)), pos = 4, cex = 0.9)
dev.off()

## Figura (b): observado x esperado (k_hat-MP e Poisson)
f  <- fits[[which(ks == k_hat)]]
ek <- n * dkmpois(ks, f$lambda, f$omega, k_hat)
eP <- n * dpois(ks, mu_P)
f0 <- fits[[which(ks == 0)]]                              # 0-MP (ZIP) da referência original
e0 <- n * dkmpois(ks, f0$lambda, f0$omega, 0)
setEPS()
postscript(file.path("output", "Fig_Fit_RegUTI.eps"), width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
bp <- barplot(as.numeric(freq), names.arg = ks, col = "grey85", border = "grey55",
              ylim = c(0, max(freq, ek, eP, e0) * 1.15),
              xlab = expression(italic(y)), ylab = "Frequency")
lines(bp, ek, type = "b", pch = 19, lwd = 1.5)
lines(bp, e0, type = "b", pch = 22, bg = "white", cex = 1.4, lty = 3, col = "grey25")
lines(bp, eP, type = "b", pch = 24, bg = "white", lty = 2, col = "grey40")
lines(bp, ek, type = "b", pch = 19, lwd = 1.5)            # redesenha o k_hat-MP por cima
legend("topright", c("Observed", sprintf("%d-MP", k_hat), "0-MP", "Poisson"),
       pch = c(22, 19, 22, 24), pt.bg = c("grey85", "black", "white", "white"),
       pt.cex = c(1, 1, 1.4, 1), col = c("grey55", "black", "grey25", "grey40"),
       lty = c(NA, 1, 3, 2), bty = "n", cex = 0.85)
dev.off()
