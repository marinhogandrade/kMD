## =====================================================================
## Study 3 (Section 4.3, Figure 4, Table E1): power of the test for the k-MP distribution
## ---------------------------------------------------------------------
## Data are generated from the k-MP distribution with a modification of
## varying intensity at k0, and the procedure of Section 3 is applied:
##   * k is selected by the profile log-likelihood among the distinct
##     observed values (delta candidates);
##   * H0: p = 1 is tested with the Bonferroni-adjusted Wald interval (10)
##     and with the Bonferroni-adjusted likelihood ratio test (11);
##   * the unadjusted 95% Wald interval at k-hat and the likelihood ratio
##     test with k known (level alpha) are reported as benchmarks;
##   * alternatives: AIC and BIC choice between the baseline and the selected
##     k-MD model, and the van den Broek (1995) score test for zero modification.
## Intensity is given by r = pi_kMD(k0) / pi_X(k0), the factor by which the
## probability of k0 is multiplied (r < 1: deflation; r > 1: inflation;
## r = 1: no modification, i.e. size). Then p = (1 - r*pi_X(k0)) / (1 - pi_X(k0)).
## Base R only. Run from the repository root:  Rscript simulations/study3_power_kMP.R
## =====================================================================

alpha <- 0.05
L     <- 1000                     # replicates per scenario
if (nzchar(Sys.getenv("KMD_L"))) L <- as.integer(Sys.getenv("KMD_L"))  # quick test: KMD_L=20
mus   <- c(1, 3)                  # Poisson mean of the baseline
ns    <- c(100, 200, 500)         # sample sizes
rs    <- c(0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00)  # intensity of the modification
kpos  <- function(mu) c(zero = 0, centre = mu, tail = mu + 2)  # position of k0
set.seed(20261219)

## ---------- k-MP fit at a fixed k (observations in table form) ----------
## y: distinct values; nj: their counts; k: point of modification
fit_kMP <- function(y, nj, k) {
  n   <- sum(nj)
  nk  <- sum(nj[y == k])
  ys  <- y[y != k]; ns_ <- nj[y != k]; nst <- sum(ns_)
  if (nst == 0) return(NULL)
  ## log-likelihood of theta (eq. 8), as a function of log(mu)
  ll_theta <- function(lmu) {
    mu <- exp(lmu)
    -nst * log1p(-dpois(k, mu)) + sum(ns_ * dpois(ys, mu, log = TRUE))
  }
  opt <- optimize(ll_theta, c(log(1e-6), log(10 * max(y) + 10)), maximum = TRUE,
                  tol = 1e-10)
  mu <- exp(opt$maximum)
  if (mu < 1e-4) return(NULL)               # fit at the boundary: failed
  pk  <- dpois(k, mu)
  dpk <- pk * (k / mu - 1)                   # d pi(k) / d mu
  d2pk <- pk * ((k / mu - 1)^2 - k / mu^2)   # d2 pi(k) / d mu2
  ## observed information for mu (analytical)
  J <- sum(ns_ * ys) / mu^2 - nst * (d2pk * (1 - pk) + dpk^2) / (1 - pk)^2
  if (!is.finite(J) || J <= 0) return(NULL)
  om  <- nst / n                             # omega-hat
  p   <- om / (1 - pk)
  dp  <- om * dpk / (1 - pk)^2
  se_p <- sqrt((1 / (1 - pk))^2 * om * (1 - om) / n + dp^2 / J)
  lp  <- (if (nk > 0) nk * log(1 - om) else 0) + nst * log(om) + opt$objective
  list(lp = lp, mu = mu, p = p, se_p = se_p, ub = 1 / (1 - pk))
}

## ---------- generation from the k-MP distribution ----------
r_kMP <- function(n, mu, k0, p) {
  om <- p * (1 - dpois(k0, mu))              # P(Y != k0)
  nk <- rbinom(1, n, 1 - om)
  rest <- integer(0)
  while (length(rest) < n - nk) {            # k-SD by rejection
    x <- rpois(2 * (n - nk) + 10, mu)
    rest <- c(rest, x[x != k0])
  }
  c(rep(k0, nk), rest[seq_len(n - nk)])
}

## ---------- one replicate ----------
one_rep <- function(n, mu, k0, p) {
  yy <- r_kMP(n, mu, k0, p)
  tb <- table(yy); y <- as.integer(names(tb)); nj <- as.vector(tb)
  delta <- length(y)
  if (delta < 2) return(NULL)
  fits <- lapply(y, function(k) fit_kMP(y, nj, k))
  if (any(vapply(fits, is.null, TRUE))) return(NULL)
  lp   <- vapply(fits, `[[`, 0, "lp")
  j    <- which.max(lp); f <- fits[[j]]; khat <- y[j]
  l0   <- sum(nj * dpois(y, sum(y * nj) / n, log = TRUE))
  ## Wald, unadjusted and Bonferroni (10), truncated at the parameter space
  z1 <- qnorm(1 - alpha / 2); zB <- qnorm(1 - alpha / (2 * delta))
  rej_w  <- (1 < max(0, f$p - z1 * f$se_p)) || (1 > min(f$ub, f$p + z1 * f$se_p))
  rej_wB <- (1 < max(0, f$p - zB * f$se_p)) || (1 > min(f$ub, f$p + zB * f$se_p))
  ## likelihood ratio, Bonferroni (11)
  Lam    <- max(0, 2 * (f$lp - l0))
  rej_lB <- Lam > qchisq(1 - alpha / delta, 1)
  ## benchmark: likelihood ratio test with k = k0 known, level alpha
  f0 <- fit_kMP(y, nj, k0)
  rej_l0 <- if (is.null(f0)) NA else max(0, 2 * (f0$lp - l0)) > qchisq(1 - alpha, 1)
  ## alternatives: AIC and BIC choice between the baseline and the selected
  ## k-MD model (one extra parameter): the k-MD model is chosen when
  ## Lambda > 2 (AIC) or Lambda > log(n) (BIC)
  sel_aic <- Lam > 2
  sel_bic <- Lam > log(n)
  ## van den Broek (1995) score test for a modification at zero (k = 0 fixed)
  ybar <- sum(y * nj) / n; p0 <- exp(-ybar); n0 <- sum(nj[y == 0])
  S_vdb <- (n0 / p0 - n)^2 / (n * (1 - p0) / p0 - n * ybar)
  rej_vdb <- S_vdb > qchisq(1 - alpha, 1)
  c(delta = delta, correct_k = khat == k0,
    rej_wald = rej_w, rej_waldB = rej_wB, rej_lrB = rej_lB,
    detect_locate_lrB = rej_lB && khat == k0, rej_lr_kknown = rej_l0,
    sel_aic = sel_aic, sel_bic = sel_bic, rej_vdb = rej_vdb)
}

## ---------- loop over scenarios ----------
res <- list()
t0 <- Sys.time()
for (mu in mus) for (k0 in kpos(mu)) for (r in rs) for (n in ns) {
  pk <- dpois(k0, mu)
  p  <- (1 - r * pk) / (1 - pk)
  out <- matrix(NA_real_, L, 10); l <- 0; tries <- 0
  while (l < L) {
    tries <- tries + 1
    o <- one_rep(n, mu, k0, p)
    if (is.null(o)) next
    l <- l + 1; out[l, ] <- o
  }
  colnames(out) <- names(o)
  res[[length(res) + 1]] <- data.frame(
    mu = mu, k0 = k0, pos = names(kpos(mu))[kpos(mu) == k0], r = r,
    p = round(p, 3), n = n,
    mean_delta = mean(out[, "delta"]),
    pct_correct_k = 100 * mean(out[, "correct_k"]),
    pct_rej_wald95 = 100 * mean(out[, "rej_wald"]),
    pct_rej_waldB = 100 * mean(out[, "rej_waldB"]),
    pct_rej_lrB = 100 * mean(out[, "rej_lrB"]),
    pct_detect_locate_lrB = 100 * mean(out[, "detect_locate_lrB"]),
    pct_rej_lr_kknown = 100 * mean(out[, "rej_lr_kknown"], na.rm = TRUE),
    pct_sel_aic = 100 * mean(out[, "sel_aic"]),
    pct_sel_bic = 100 * mean(out[, "sel_bic"]),
    pct_rej_vdb = 100 * mean(out[, "rej_vdb"]),
    pct_replaced = 100 * (tries - L) / tries)
  cat(sprintf("mu=%g k0=%g r=%.2f n=%d done (%.1f min)\n", mu, k0, r, n,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
res <- do.call(rbind, res)
dir.create("output", showWarnings = FALSE)
write.csv(res, file.path("output", "study3_power_kMP.csv"), row.names = FALSE)
print(res, digits = 3)
