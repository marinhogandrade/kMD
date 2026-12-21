###############################################################################
## Example 2 (Section 5.2): k-modified geometric (k-MG) distribution.
## Number of consecutive days with negative daily gross return of USD/BRL until
## the next day with positive return, 02/01/2019 - 27/03/2020 (Investing.com).
##
## Data: USD_BRL_investing_2019-01-02_2020-03-31.csv (daily closing values,
##       downloaded from https://br.investing.com/currencies/usd-brl-historical-data).
## Rules: R(%) = (close_t / close_{t-1} - 1) * 100; days with R = 0 are excluded;
##        the series ends with a positive return, so no run is censored.
## Output: Table 10 (frequencies), Table 11 (fits), Markov reading, runs test,
##         robustness without the March 2020 shock, Figures 7-9 (EPS).
## Base R only.
###############################################################################

arq <- file.path("data", "USD_BRL_investing_2019-01-02_2020-03-31.csv")
FIM <- as.Date("2020-03-27")                 # last business day before 28/03/2020

## ---------------------------------------------------------------------------
## 1. Data, returns and runs
## ---------------------------------------------------------------------------
d <- read.csv(arq)
d$date <- as.Date(d$date)
d <- d[d$date <= FIM, ]
d <- d[order(d$date), ]
R <- (d$close[-1] / d$close[-nrow(d)] - 1) * 100
dias_R <- d$date[-1]
cat("Returns:", length(R), " zero returns (excluded):", sum(R == 0), "\n")

sinal <- R[R != 0] > 0                       # TRUE = positive return (success)
corridas <- function(s) {                    # downs before each up; trailing downs = censored
  y <- integer(0); c <- 0L
  for (u in s) if (u) { y <- c(y, c); c <- 0L } else c <- c + 1L
  list(y = y, censurada = c)
}
cr <- corridas(sinal)
cat("Censored final run (downs without a following up):", cr$censurada, "\n")
y  <- cr$y
nj <- tabulate(y + 1); j <- seq_along(nj) - 1
keep <- nj > 0; j <- j[keep]; nj <- nj[keep]
n  <- sum(nj)
cat("Table 10:\n"); print(rbind(y = j, f = nj))
cat(sprintf("n = %d, mean = %.2f, sd = %.2f\n", n, mean(y), sd(y)))

## ---------------------------------------------------------------------------
## 2. k-MG fits (hurdle parameterization; geometric with mean mu)
## ---------------------------------------------------------------------------
dgeo_mu <- function(y, mu) dgeom(y, prob = 1 / (1 + mu))
dpi_dmu <- function(y, mu) dgeo_mu(y, mu) * (y / mu - (y + 1) / (1 + mu))

fit_kmg <- function(j, nj, k) {
  n <- sum(nj); nk <- sum(nj[j == k]); om <- (n - nk) / n
  f <- function(m) -(n - nk) * log1p(-dgeo_mu(k, m)) + sum(nj[j != k] * log(dgeo_mu(j[j != k], m)))
  o  <- optimize(function(l) f(exp(l)), c(-10, 5), maximum = TRUE, tol = 1e-12)
  mu <- exp(o$maximum)
  h  <- 1e-5 * mu; H <- (f(mu + h) - 2 * f(mu) + f(mu - h)) / h^2   # observed information
  var_mu <- -1 / H
  lp <- (if (nk > 0) nk * log(1 - om) else 0) + (n - nk) * log(om) + o$objective
  pk <- dgeo_mu(k, mu); p <- om / (1 - pk); var_om <- om * (1 - om) / n
  se_p <- sqrt(var_om / (1 - pk)^2 + (om * dpi_dmu(k, mu) / (1 - pk)^2)^2 * var_mu)
  pih <- ifelse(j == k, 1 - om, om * dgeo_mu(j, mu) / (1 - pk)); P <- nj / n
  list(k = k, lp = lp, mu = mu, se_mu = sqrt(var_mu), p = p, se_p = se_p,
       pmax = 1 / (1 - pk), om = om, pih = pih,
       Ed = sqrt(sum((P - pih)^2)), KL = sum(P * log(P / pih)),
       SKL = sum(P * log(P / pih)) + sum(pih * log(pih / P)))
}

alfa <- 0.05; z <- qnorm(1 - alfa / 2); delta <- length(j); zB <- qnorm(1 - alfa / (2 * delta))
mu0 <- sum(j * nj) / n; pi0 <- dgeo_mu(j, mu0); l0 <- sum(nj * log(pi0)); P <- nj / n
se0 <- sqrt(mu0 * (1 + mu0) / n)
fits <- lapply(j, function(k) fit_kmg(j, nj, k))

tab13 <- rbind(
  data.frame(Dist = "G", k = NA, lp = l0, mu = mu0, mu_li = mu0 - z * se0, mu_ls = mu0 + z * se0,
             p = NA, p_li = NA, p_ls = NA, pB_li = NA, pB_ls = NA, pmax = NA,
             Ed = sqrt(sum((P - pi0)^2)), KL = sum(P * log(P / pi0)),
             SKL = sum(P * log(P / pi0)) + sum(pi0 * log(pi0 / P)),
             AIC = -2 * l0 + 2, BIC = -2 * l0 + log(n), Lambda = NA, p_adj = NA),
  do.call(rbind, lapply(fits, function(f) data.frame(
    Dist = "k-MG", k = f$k, lp = f$lp, mu = f$mu, mu_li = f$mu - z * f$se_mu, mu_ls = f$mu + z * f$se_mu,
    p = f$p, p_li = f$p - z * f$se_p, p_ls = f$p + z * f$se_p,
    pB_li = max(0, f$p - zB * f$se_p), pB_ls = min(f$pmax, f$p + zB * f$se_p), pmax = f$pmax,
    Ed = f$Ed, KL = f$KL, SKL = f$SKL, AIC = -2 * f$lp + 4, BIC = -2 * f$lp + 2 * log(n),
    Lambda = 2 * (f$lp - l0), p_adj = min(1, delta * pchisq(2 * (f$lp - l0), 1, lower.tail = FALSE))))))
cat("\nTable 11 (delta =", delta, ", z_Bonf =", round(zB, 2), ", chi2 crit =",
    round(qchisq(1 - alfa / delta, 1), 2), "):\n")
num <- sapply(tab13, is.numeric); tab13r <- tab13; tab13r[num] <- lapply(tab13[num], round, 3)
print(tab13r, row.names = FALSE)
dir.create("output", showWarnings = FALSE)
write.csv(tab13, file.path("output", "table11_kMG.csv"), row.names = FALSE)
k_hat <- j[which.max(sapply(fits, `[[`, "lp"))]; fh <- fits[[which(j == k_hat)]]
cat("k_hat =", k_hat, "\n")

## ---------------------------------------------------------------------------
## 3. Markov reading and runs test (Comment 5.2) and robustness (Comment 5.4)
## ---------------------------------------------------------------------------
markov <- function(s) {
  cr <- corridas(s); y <- cr$y; nr <- length(y); S <- sum(y)
  th <- nr / (nr + S); l0 <- nr * log(th) + S * log(1 - th)
  a <- mean(y == 0); n1 <- sum(y > 0); b <- n1 / S
  l1 <- sum(y == 0) * log(a) + n1 * log(1 - a) + n1 * log(b) + (S - n1) * log(1 - b)
  LR <- 2 * (l1 - l0)
  Rr <- 1 + sum(s[-1] != s[-length(s)]); nu <- sum(s); nd <- sum(!s); N <- length(s)
  ER <- 1 + 2 * nu * nd / N; VR <- 2 * nu * nd * (2 * nu * nd - N) / (N^2 * (N - 1))
  zr <- (Rr - ER) / sqrt(VR)
  c(n_up = nu, n_down = nd, a = a, b = b, LR = LR, p_LR = pchisq(LR, 1, lower.tail = FALSE),
    runs = Rr, E_runs = ER, z_runs = zr, p_runs = 2 * pnorm(-abs(zr)))
}
cat("\nMarkov reading and runs test, whole period:\n"); print(round(markov(sinal), 4))
for (fim in c("2019-12-31", "2020-02-28")) {
  s <- R[R != 0 & dias_R <= as.Date(fim)] > 0
  cat("\nUp to", fim, ":\n"); print(round(markov(s), 4))
}

## ---------------------------------------------------------------------------
## 4. Figures 9-11
## ---------------------------------------------------------------------------
setEPS()
postscript(file.path("output", "Fig_VarDolar.eps"), width = 5, height = 3.8, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
plot(R, type = "l", xlab = "Day", ylab = "R (%)"); abline(h = 0, lty = 2, col = "grey40")
dev.off()
postscript(file.path("output", "Fig_ACF_VarDolar.eps"), width = 5, height = 3.8, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
acf(R, main = "", xlab = "Lag", ylab = "ACF")
dev.off()

lp <- sapply(fits, `[[`, "lp")
postscript(file.path("output", "Fig_Profile_VarDolar.eps"), width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
plot(j, lp, type = "p", pch = 21, bg = "white", lwd = 1.5, ylim = range(c(lp, l0)) + c(-0.8, 1),
     xaxt = "n", xlab = expression(italic(k)), ylab = expression(italic(l)[p](italic(k))))
axis(1, at = j); abline(h = l0, lty = 2, col = "grey40")
text(max(j) - 0.5, l0, "Geometric", pos = 3, cex = 0.85, col = "grey30")
points(k_hat, max(lp), pch = 19, cex = 1.5)
text(k_hat, max(lp), bquote(hat(italic(k)) == .(k_hat)), pos = 4, cex = 0.9)
dev.off()

ek <- n * fh$pih; eG <- n * pi0
postscript(file.path("output", "Fig_Bar_VarDolar.eps"), width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
bp <- barplot(nj, names.arg = j, col = "grey85", border = "grey55", ylim = c(0, max(nj, ek, eG) * 1.15),
              xlab = expression(italic(y)), ylab = "Frequency")
lines(bp, ek, type = "b", pch = 19, lwd = 1.5)
lines(bp, eG, type = "b", pch = 24, bg = "white", lty = 2, col = "grey30")
legend("topright", c(expression(f[i]), sprintf("fe(%d-%s)", k_hat, ifelse(fh$p > 1, "DG", "IG")), "fe(G)"),
       pch = c(22, 19, 24), pt.bg = c("grey85", "black", "white"), col = c("grey55", "black", "grey30"),
       lty = c(NA, 1, 2), bty = "n", cex = 0.85)
dev.off()

## k-MGeometricness plot: log(pi_{j-1}/pi_j) versus log(j), j = 1, ..., max(y)
jj <- j[j > 0]
emp <- log(nj[match(jj - 1, j)] / nj[match(jj, j)])
rel <- function(pr) log(pr[match(jj - 1, j)] / pr[match(jj, j)])
postscript(file.path("output", "Fig_kMGeom_plot_VarDolar.eps"), width = 5, height = 4.5, family = "Times")
par(mar = c(4, 4.5, 1, 1), las = 1)
curvas <- c(list(G = pi0), setNames(lapply(fits, `[[`, "pih"), paste0(j, "-MG")))
yl <- range(c(emp, unlist(lapply(curvas, rel))), finite = TRUE)
plot(log(jj), emp, pch = 8, col = "red", ylim = yl, xlab = expression(log(italic(y))),
     ylab = expression(log(hat(pi)[italic(y)-1] / hat(pi)[italic(y)])))
for (i in seq_along(curvas)) lines(log(jj), rel(curvas[[i]]), type = "b", pch = i, lty = ifelse(i == which(j == k_hat) + 1, 1, 3))
legend("topleft", c(expression(log(f[i-1]/f[i])), names(curvas)), pch = c(8, seq_along(curvas)),
       col = c("red", rep("black", length(curvas))), bty = "n", cex = 0.8)
dev.off()

postscript(file.path("output", "Fig_Res_VarDolar.eps"), width = 4.2, height = 3.6, family = "Times")
par(mar = c(4, 4.2, 1, 1), las = 1)
dv <- rbind(nj - ek, nj - eG)
barplot(dv, beside = TRUE, names.arg = j, col = c("grey30", "grey80"), ylab = "Deviations",
        ylim = c(-1, 1) * max(abs(dv)) * 1.2)
abline(h = 0)
legend("topright", c(sprintf("%d-%s", k_hat, ifelse(fh$p > 1, "DG", "IG")), "G"),
       fill = c("grey30", "grey80"), bty = "n", cex = 0.85)
dev.off()
cat("\nExpected frequencies (k_hat-MG):", round(ek, 2), "\nExpected frequencies (G):", round(eG, 2), "\n")
