###############################################################################
## Additional simulation: geometric baseline distribution (k-MG), the negative
## binomial distribution with phi = 1. It is not one of the studies of Section 4
## and its results are not in the tables of the paper.
##  A. Estimation, scenarios of Study 1: k-inflated (p = 0.7; k = 0, 2, 5;
##     mu = 0.5, 2, 5) and k-deflated (p = 1.2; k = 0, 1; mu = 0.5, 1, 1.5),
##     n = 200, 500, L = 1000, with k known and with k estimated.
##  B. Data without modification: mu = 0.5, 1, 2, 3, 5; n = 100, 200, 500;
##     L = 5000. Rejection of H0: p = 1 at k-hat (LR-B, Wald-B, Wald 95%).
##  C. Power, scenarios of Study 3: mu = 1, 3; k0 = 0, mu, mu + 2;
##     r = pi_kMD(k0)/pi_X(k0) = 0.25, 0.5, 0.75, 1.25, 1.5, 2; n = 100, 200,
##     500; L = 1000 (mu = 1, k0 = 0, r = 2 is not admissible).
## k is selected by the profile log-likelihood among the distinct observed
## values. No sample is replaced.
## Base R only. Run from the repository root: Rscript simulations/additional_geometric.R
###############################################################################
q <- Sys.getenv("KMD_L"); LL <- function(L) if (nzchar(q)) as.integer(q) else L   # quick test: KMD_L=20
alpha <- 0.05
dir.create("output", showWarnings = FALSE)
xlogy <- function(x, y) ifelse(x > 0, x * log(y), 0)

## Fits of the k-MG distribution for many samples at once. M: one sample per
## row, frequencies of 0, 1, 2, ... in the columns. For a fixed k, omega has a
## closed form and l(theta) is unimodal in x = log(mu) (golden-section search);
## the observed information for x is a second difference at the maximum.
fit_kmg_all <- function(M) {
  n <- rowSums(M); J <- ncol(M); Tot <- drop(M %*% (0:(J - 1))); m0 <- Tot / n
  l0 <- xlogy(Tot, m0 / (1 + m0)) - n * log1p(m0)
  Lam <- matrix(-Inf, nrow(M), J); mu <- p <- se_mu <- se_p <- ub <- matrix(NA_real_, nrow(M), J)
  gr <- (sqrt(5) - 1) / 2
  for (k in 0:(J - 1)) {
    i <- which(M[, k + 1] > 0 & M[, k + 1] < n); if (!length(i)) next
    nk <- M[i, k + 1]; N <- n[i] - nk; S <- Tot[i] - k * nk; w <- N / n[i]
    g <- function(x) {
      lq <- plogis(x, log.p = TRUE); l1 <- plogis(-x, log.p = TRUE)
      S * lq + N * l1 - N * log1p(-exp(l1 + k * lq))
    }
    a <- rep(-12, length(i)); b <- rep(6, length(i))
    for (it in 1:55) {
      u <- b - gr * (b - a); v <- a + gr * (b - a); left <- g(u) > g(v)
      b[left] <- v[left]; a[!left] <- u[!left]
    }
    x <- (a + b) / 2; gx <- g(x); h <- 1e-3
    vx <- -h^2 / (g(x + h) - 2 * gx + g(x - h))             # variance of log(mu)
    m <- exp(x); pk <- exp(k * plogis(x, log.p = TRUE) + plogis(-x, log.p = TRUE))
    dpk <- pk * (k - (k + 1) * m / (1 + m))                 # d pi_k / d log(mu)
    Lam[i, k + 1] <- 2 * (nk * log(1 - w) + N * log(w) + gx - l0[i])
    mu[i, k + 1] <- m; se_mu[i, k + 1] <- m * sqrt(vx)
    p[i, k + 1] <- w / (1 - pk); ub[i, k + 1] <- 1 / (1 - pk)
    se_p[i, k + 1] <- sqrt(w * (1 - w) / n[i] / (1 - pk)^2 + (w * dpk / (1 - pk)^2)^2 * vx)
  }
  list(Lam = Lam, mu = mu, p = p, se_mu = se_mu, se_p = se_p, ub = ub, delta = rowSums(M > 0))
}

## L samples of size n from the k0-MG distribution, omega = P(Y != k0)
r_kmg <- function(L, n, mu, k0, omega) {
  Y <- rgeom(L * n, 1 / (1 + mu)); bad <- which(Y == k0)
  while (length(bad)) { Y[bad] <- rgeom(length(bad), 1 / (1 + mu)); bad <- bad[Y[bad] == k0] }
  Y[runif(L * n) > omega] <- k0
  Y <- matrix(Y, L, n); J <- max(Y) + 1L
  matrix(tabulate(row(Y) + L * Y, L * J), L, J)
}
pick <- function(A, j) A[cbind(seq_len(nrow(A)), j)]

## rejection of H0: p = 1 at k-hat
tests <- function(f) {
  j <- max.col(f$Lam, "first"); lam <- pick(f$Lam, j)
  p <- pick(f$p, j); se <- pick(f$se_p, j); ub <- pick(f$ub, j)
  wald <- function(z) (p - z * se > 1) | (pmin(ub, p + z * se) < 1)
  data.frame(khat = j - 1, LRB = lam > qchisq(1 - alpha / f$delta, 1),
             WaldB = wald(qnorm(1 - alpha / (2 * f$delta))), Wald95 = wald(qnorm(1 - alpha / 2)))
}

## ---------------------------------------------------------------- Part A
set.seed(20261226); A <- NULL; L <- LL(1000)
scA <- rbind(expand.grid(mu = c(0.5, 2, 5), k = c(0, 2, 5), p = 0.7),
             expand.grid(mu = c(0.5, 1, 1.5), k = c(0, 1), p = 1.2))
z <- qnorm(1 - alpha / 2)
for (n in c(200, 500)) for (s in seq_len(nrow(scA))) {
  mu <- scA$mu[s]; k <- scA$k[s]; p <- scA$p[s]
  f <- fit_kmg_all(r_kmg(L, n, mu, k, p * (1 - dgeom(k, 1 / (1 + mu)))))
  jh <- max.col(f$Lam, "first"); jt <- rep(k + 1, L); ok <- is.finite(f$Lam[, k + 1])
  bnd <- sum(ok & f$mu[, k + 1] < 1e-4)                      # mu-hat at the boundary
  for (kk in c("known", "estimated")) {
    j <- if (kk == "known") jt else jh; u <- if (kk == "known") ok else rep(TRUE, L)
    e <- function(est, se, true) { x <- pick(est, j)[u]; s <- pick(se, j)[u]
      c(bias = mean(x - true), mae = mean(abs(x - true)), cp = 100 * mean(abs(x - true) <= z * s)) }
    a <- e(f$mu, f$se_mu, mu); b <- e(f$p, f$se_p, p)
    A <- rbind(A, data.frame(p = p, n = n, k = k, mu = mu, k_used = kk, cp_mu = a[["cp"]], bias_mu = a[["bias"]],
      mae_mu = a[["mae"]], cp_p = b[["cp"]], bias_p = b[["bias"]], mae_p = b[["mae"]],
      pct_correct_k = 100 * mean(jh == jt), k_unobserved = sum(!ok), boundary = bnd,
      ratio = (1 - p * (1 - dgeom(k, 1 / (1 + mu)))) / dgeom(k, 1 / (1 + mu)), L = L))
  }
}
write.csv(A, file.path("output", "additional_kMG_estimation.csv"), row.names = FALSE)

## ---------------------------------------------------------------- Part B
set.seed(20261227); Bt <- NULL; L <- LL(5000)
for (mu in c(0.5, 1, 2, 3, 5)) for (n in c(100, 200, 500)) {
  f <- fit_kmg_all(r_kmg(L, n, mu, 0, 1 - 1 / (1 + mu))); t <- tests(f)
  Bt <- rbind(Bt, data.frame(mu = mu, n = n, mean_delta = mean(f$delta), pct_rej_lrB = 100 * mean(t$LRB),
    pct_rej_waldB = 100 * mean(t$WaldB), pct_rej_wald95 = 100 * mean(t$Wald95), L = L))
}
write.csv(Bt, file.path("output", "additional_kMG_no_modification.csv"), row.names = FALSE)

## ---------------------------------------------------------------- Part C
set.seed(20261228); C <- NULL; L <- LL(1000)
for (mu in c(1, 3)) for (k0 in c(0, mu, mu + 2)) for (n in c(100, 200, 500)) for (r in c(0.25, 0.5, 0.75, 1.25, 1.5, 2)) {
  pk <- dgeom(k0, 1 / (1 + mu)); if (r * pk >= 1) next
  f <- fit_kmg_all(r_kmg(L, n, mu, k0, 1 - r * pk)); t <- tests(f)
  C <- rbind(C, data.frame(mu = mu, k0 = k0, pk0 = pk, n = n, r = r, mean_delta = mean(f$delta),
    pct_correct_k = 100 * mean(t$khat == k0), pct_rej_lrB = 100 * mean(t$LRB),
    pct_detect_locate = 100 * mean(t$LRB & t$khat == k0),
    pct_rej_lr_kknown = 100 * mean((f$Lam[, k0 + 1] > qchisq(1 - alpha, 1))[is.finite(f$Lam[, k0 + 1])]),
    pct_k0_unobserved = 100 * mean(!is.finite(f$Lam[, k0 + 1])), L = L))
}
write.csv(C, file.path("output", "additional_kMG_power.csv"), row.names = FALSE)
options(width = 200)
print(A, digits = 3); print(Bt, digits = 3); print(C, digits = 3)
