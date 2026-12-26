###############################################################################
## Profile likelihood intervals for p and parametric bootstrap p-value
## (Sections 3 and 5 of "Modeling Count Data by k-Modified Distributions").
##
##  1. Bonferroni-adjusted likelihood ratio test at each candidate k and profile
##     likelihood intervals for p, with cut-off chi2(1; 1 - alpha) and
##     chi2(1; 1 - alpha/delta): column "Bonferroni CI" of the tables of the
##     applications (UTI, USD/BRL, DMFT and number of children)
##  2. Example 2: parametric bootstrap of the maximum of Lambda(k) and of the
##     Bonferroni-adjusted p-value under the fitted geometric distribution
##
## Base R only. Run from the repository root:
##   Rscript examples/profile_intervals_bootstrap.R           (B = 100000)
##   Rscript examples/profile_intervals_bootstrap.R 10000     (another B)
## Output: output/profile_intervals.csv, output/bootstrap_example2.csv
###############################################################################

arg <- if (interactive()) character(0) else commandArgs(trailingOnly = TRUE)
B <- if (length(arg) > 0) as.integer(arg[1]) else 100000L
alpha <- 0.05
dir.create("output", showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. Profile likelihood intervals for p
## ---------------------------------------------------------------------------
## Method: see R/profile_interval.R
source("R/profile_interval.R")

run <- function(name, j, nj, dens, start) {
  delta <- length(j); c0 <- qchisq(1 - alpha, 1); cB <- qchisq(1 - alpha / delta, 1)
  nll <- function(par) -sum(nj * log(dens(j, exp(par))))
  l0 <- if (length(start) == 1) -optimize(nll, log(start) + c(-6, 4), tol = 1e-12)$objective else
    -optim(log(start), nll, method = "BFGS", control = list(reltol = 1e-15))$value
  do.call(rbind, lapply(j, function(k) {
    a <- profile_ci(j, nj, k, dens, start, c0); b <- profile_ci(j, nj, k, dens, start, cB)
    L <- 2 * (a$lp - l0)
    data.frame(example = name, k = k, delta = delta, lp = a$lp, Lambda = L, critical = cB,
               p_adjusted = min(1, delta * pchisq(L, 1, lower.tail = FALSE)), p = a$p,
               lower95 = a$lower, upper95 = a$upper, lowerB = b$lower, upperB = b$upper)
  }))
}

dpo <- function(y, th) dpois(y, th[1])
dge <- function(y, th) dgeom(y, prob = 1 / (1 + th[1]))
dnb <- function(y, th) dnbinom(y, size = th[2], mu = th[1])

uti <- read.csv("data/UTI_HIV_frequencies.csv")
dm  <- read.csv("data/DMFT_Iran_1991_frequencies.csv")
fe  <- read.csv("data/fertility_Germany_1985_frequencies.csv")

## Example 2, from the daily closing values (see example2_kMG_USDBRL.R)
d <- read.csv("data/USD_BRL_investing_2019-01-02_2020-03-31.csv")
d$date <- as.Date(d$date); d <- d[order(d$date), ]; d <- d[d$date <= as.Date("2020-03-27"), ]
R <- diff(d$close); s <- R[R != 0] > 0
y <- diff(c(0, which(s))) - 1                       # negative returns before each positive one
nj2 <- tabulate(y + 1); j2 <- which(nj2 > 0) - 1; nj2 <- nj2[nj2 > 0]

res <- rbind(run("1 (k-MP, UTI)", uti$y, uti$f, dpo, 0.3),
             run("2 (k-MG, USD/BRL)", j2, nj2, dge, 0.9),
             run("3 (k-MNB, DMFT)", dm$y, dm$f, dnb, c(1.6, 0.3)),
             run("4 (k-MP, children)", fe$y, fe$f, dpo, 2.4))
pr <- res; num <- sapply(pr, is.numeric)
pr[num] <- lapply(pr[num], function(x) signif(round(x, 4), 7)); print(pr, row.names = FALSE)
write.csv(res, file.path("output", "profile_intervals.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 2. Example 2: parametric bootstrap
## ---------------------------------------------------------------------------
## Lambda(k) for many samples at once. Each row of M holds the frequencies of
## 0, 1, 2, ... in one sample; only the values observed in the sample are
## candidates, as in the analysis of the data. For a fixed k, l(theta) of the
## k-MG distribution is unimodal in log(mu) (golden-section search).
lambda_geom <- function(M) {
  n <- rowSums(M); J <- ncol(M); Tot <- drop(M %*% (0:(J - 1)))
  q <- Tot / (n + Tot); l0 <- xlogy(Tot, q) + n * log(1 - q)
  L <- matrix(-Inf, nrow(M), J); r <- (sqrt(5) - 1) / 2
  for (k in 0:(J - 1)) {
    i <- which(M[, k + 1] > 0 & M[, k + 1] < n); if (!length(i)) next
    nk <- M[i, k + 1]; N <- n[i] - nk; S <- Tot[i] - k * nk; w <- N / n[i]
    g <- function(x) {                              # x = log(mu)
      lq <- plogis(x, log.p = TRUE); l1 <- plogis(-x, log.p = TRUE)
      S * lq + N * l1 - N * log1p(-exp(l1 + k * lq))
    }
    a <- rep(-12, length(i)); b <- rep(6, length(i))
    for (it in 1:60) {
      u <- b - r * (b - a); v <- a + r * (b - a); left <- g(u) > g(v)
      b[left] <- v[left]; a[!left] <- u[!left]
    }
    L[i, k + 1] <- 2 * (nk * log(1 - w) + N * log(w) + g((a + b) / 2) - l0[i])
  }
  L
}
freq <- function(Y, J) matrix(sapply(0:(J - 1), function(k) rowSums(Y == k)), nrow = nrow(Y))

n <- length(y); mu0 <- mean(y); delta0 <- length(j2)
L_obs <- max(lambda_geom(freq(matrix(y, 1), max(y) + 1)))
p_obs <- delta0 * pchisq(L_obs, 1, lower.tail = FALSE)

set.seed(20261226)
Lmax <- padj <- L05 <- numeric(0); left <- B
while (left > 0) {
  b <- min(left, 10000L); left <- left - b
  Y <- matrix(rgeom(b * n, prob = 1 / (1 + mu0)), b, n)
  M <- freq(Y, max(Y) + 1L); L <- lambda_geom(M); m <- apply(L, 1, max)
  Lmax <- c(Lmax, m); padj <- c(padj, pmin(1, rowSums(M > 0) * pchisq(m, 1, lower.tail = FALSE)))
  L05 <- c(L05, apply(L[, 1:6], 1, max))            # candidates fixed at 0, ..., 5
}
bp <- function(count) (1 + count) / (B + 1); eps <- 1e-9
boot <- data.frame(
  quantity = c("Lambda(k_hat)", "Bonferroni-adjusted p-value", "bootstrap p-value, max Lambda(k)",
               "bootstrap p-value, adjusted p-value", "bootstrap p-value, candidates fixed at 0-5",
               "rejection rate of the adjusted test at 5%"),
  value = c(L_obs, p_obs, bp(sum(Lmax >= L_obs - eps)), bp(sum(padj <= p_obs + eps)),
            bp(sum(L05 >= L_obs - eps)), mean(padj < alpha)))
boot$mc_se <- c(NA, NA, sqrt(boot$value[3:6] * (1 - boot$value[3:6]) / B)); boot$B <- c(NA, NA, rep(B, 4))
cat("\nExample 2, parametric bootstrap (mu =", round(mu0, 4), ", n =", n, "):\n")
print(cbind(boot[1], round(boot[2:4], 5)), row.names = FALSE)
write.csv(boot, file.path("output", "bootstrap_example2.csv"), row.names = FALSE)
