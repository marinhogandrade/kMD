###############################################################################
## Example 2 (Section 5.2): sensitivity to the treatment of the days with zero
## return (closing value equal to that of the previous day).
##   A. excluded, and the neighboring days joined (analysis of the paper)
##   B. counted as negative returns
##   C. counted as positive returns
##   D. the runs that contain a zero-return day are discarded
##   E. each zero return counted as negative or positive, in all combinations
## For A-D: selected k, estimate of p, Bonferroni-adjusted likelihood ratio test
## and parametric bootstrap p-values (B samples). For E: range of the results.
## Base R only. Run from the repository root:
##   Rscript examples/example2_zero_returns.R           (B = 100000)
## Output: output/example2_zero_returns.csv, output/example2_zero_returns_all.csv
###############################################################################
arg <- if (interactive()) character(0) else commandArgs(trailingOnly = TRUE)
B <- if (length(arg) > 0) as.integer(arg[1]) else 100000L
dir.create("output", showWarnings = FALSE)
xlogy <- function(x, y) ifelse(x > 0, x * log(y), 0)

d <- read.csv("data/USD_BRL_investing_2019-01-02_2020-03-31.csv")
d$date <- as.Date(d$date); d <- d[order(d$date), ]; d <- d[d$date <= as.Date("2020-03-27"), ]
s <- sign(diff(d$close)); z <- which(s == 0)
cat("Returns:", length(s), " zero:", length(z), " dates:", format(d$date[-1][z]), "\n")

## negative returns before each positive one; the series must end with a positive return
runs <- function(up) { stopifnot(tail(up, 1)); diff(c(0, which(up))) - 1 }

## k-MG fits for many samples at once (rows of M: frequencies of 0, 1, 2, ...)
fit_all <- function(M) {
  n <- rowSums(M); J <- ncol(M); Tot <- drop(M %*% (0:(J - 1))); q <- Tot / (n + Tot)
  l0 <- xlogy(Tot, q) + n * log(1 - q)
  L <- matrix(-Inf, nrow(M), J); P <- matrix(NA_real_, nrow(M), J); r <- (sqrt(5) - 1) / 2
  for (k in 0:(J - 1)) {
    i <- which(M[, k + 1] > 0 & M[, k + 1] < n); if (!length(i)) next
    nk <- M[i, k + 1]; N <- n[i] - nk; S <- Tot[i] - k * nk; w <- N / n[i]
    g <- function(x) { lq <- plogis(x, log.p = TRUE); l1 <- plogis(-x, log.p = TRUE)
      S * lq + N * l1 - N * log1p(-exp(l1 + k * lq)) }
    a <- rep(-12, length(i)); b <- rep(6, length(i))
    for (it in 1:60) { u <- b - r * (b - a); v <- a + r * (b - a); left <- g(u) > g(v)
      b[left] <- v[left]; a[!left] <- u[!left] }
    x <- (a + b) / 2
    L[i, k + 1] <- 2 * (nk * log(1 - w) + N * log(w) + g(x) - l0[i])
    P[i, k + 1] <- w / (1 - exp(plogis(-x, log.p = TRUE) + k * plogis(x, log.p = TRUE)))
  }
  list(L = L, P = P)
}
freq <- function(Y) matrix(sapply(0:max(Y), function(k) rowSums(Y == k)), nrow = nrow(Y))

one <- function(y, boot = TRUE) {
  M <- freq(matrix(y, 1)); f <- fit_all(M); j <- which.max(f$L); delta <- sum(M > 0); n <- length(y)
  out <- data.frame(n = n, mean = mean(y), n0 = sum(y == 0), delta = delta, k_hat = j - 1, p_hat = f$P[j], Lambda = f$L[j],
    p_adjusted = min(1, delta * pchisq(f$L[j], 1, lower.tail = FALSE)), boot_max = NA, boot_adjusted = NA)
  if (boot) {
    set.seed(20261226); b1 <- b2 <- 0; left <- B
    while (left > 0) {
      b <- min(left, 10000L); left <- left - b
      X <- freq(matrix(rgeom(b * n, 1 / (1 + mean(y))), b, n)); m <- apply(fit_all(X)$L, 1, max)
      b1 <- b1 + sum(m >= out$Lambda - 1e-9)
      b2 <- b2 + sum(pmin(1, rowSums(X > 0) * pchisq(m, 1, lower.tail = FALSE)) <= out$p_adjusted + 1e-9)
    }
    out$boot_max <- (1 + b1) / (B + 1); out$boot_adjusted <- (1 + b2) / (B + 1)
  }
  out
}
with_zero <- function(v) { u <- s; u[z] <- v; u > 0 }
yD <- { up <- which(s > 0); len <- diff(c(0, up)) - 1
  has <- mapply(function(a, b) any(z > a & z < b), c(0, head(up, -1)), up); len[!has] }

res <- rbind(cbind(treatment = "A. excluded (paper)", one(runs(s[s != 0] > 0))),
             cbind(treatment = "B. negative", one(runs(with_zero(-1)))),
             cbind(treatment = "C. positive", one(runs(with_zero(1)))),
             cbind(treatment = "D. runs with zero discarded", one(yD)))
options(width = 200); print(res, digits = 4, row.names = FALSE)
write.csv(res, file.path("output", "example2_zero_returns.csv"), row.names = FALSE)

G <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(z))))
all <- do.call(rbind, lapply(seq_len(nrow(G)), function(i) cbind(negative = sum(G[i, ] < 0), one(runs(with_zero(G[i, ])), boot = FALSE))))
write.csv(all[, 1:9], file.path("output", "example2_zero_returns_all.csv"), row.names = FALSE)
cat("\nE.", nrow(all), "combinations: k_hat =", unique(all$k_hat), "; p_hat", round(range(all$p_hat), 2), "; Lambda", round(range(all$Lambda), 2),
    "; adjusted p-value", round(range(all$p_adjusted), 3), "; below 0.05 in", sum(all$p_adjusted < 0.05), "\n")
