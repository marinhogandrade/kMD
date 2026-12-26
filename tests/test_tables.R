###############################################################################
## Reproducibility test for the applications of
## "Modeling Count Data by k-Modified Distributions" (Applied Sciences).
##
## Refits every candidate k for the four applications and checks the
## profile log-likelihoods, ML estimates (mu, phi, p), Bonferroni-adjusted
## profile likelihood intervals for p, and AIC against the values printed in Tables 9, 11, 13 and 15.
## Base R only (tested with R 4.5). Run from the repository root:   Rscript tests/test_tables.R
## The script stops with an error if any value differs from the table by more
## than the rounding tolerance (half a unit in the last printed digit).
###############################################################################

## ---------------------------------------------------------------------------
## Generic k-MD fit (hurdle parameterization, Theorem 3.1)
## ---------------------------------------------------------------------------
fit_kmd <- function(j, nj, k, dens, start, lower_bound = NULL) {
  n <- sum(nj); nk <- sum(nj[j == k]); om <- (n - nk) / n
  nll <- function(par) {
    th <- exp(par)
    pk <- dens(k, th); if (pk >= 1) return(1e10)
    -( -(n - nk) * log1p(-pk) + sum(nj[j != k] * log(dens(j[j != k], th))) )
  }
  if (length(start) == 1) {
    o <- optimize(function(l) nll(l), c(log(start) - 8, log(start) + 5), tol = 1e-12)
    par <- o$minimum; val <- o$objective
  } else {
    o <- optim(log(start), nll, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
    o <- optim(o$par, nll, method = "Nelder-Mead", control = list(reltol = 1e-15, maxit = 5000))
    par <- o$par; val <- o$value
  }
  th <- exp(par)
  ## observed information on the natural scale of theta
  nll_nat <- function(t) nll(log(t))
  H <- optimHess(th, nll_nat)
  V <- solve(H)
  pk <- dens(k, th); p <- om / (1 - pk)
  ## delta method for p = omega / (1 - pi_k(theta))
  eps <- 1e-6 * th
  grad_pk <- sapply(seq_along(th), function(i) { e <- replace(numeric(length(th)), i, eps[i])
    (dens(k, th + e) - dens(k, th - e)) / (2 * eps[i]) })
  dp_dth <- om * grad_pk / (1 - pk)^2
  var_p <- (om * (1 - om) / n) / (1 - pk)^2 + drop(t(dp_dth) %*% V %*% dp_dth)
  lp <- (if (nk > 0) nk * log(1 - om) else 0) + (n - nk) * log(om) - val
  list(k = k, lp = lp, theta = th, se = sqrt(diag(V)), p = p, se_p = sqrt(var_p), pmax = 1 / (1 - pk))
}
source("R/profile_interval.R")

fit_base <- function(j, nj, dens, start) {
  nll <- function(par) -sum(nj * log(dens(j, exp(par))))
  if (length(start) == 1) { o <- optimize(nll, c(log(start) - 8, log(start) + 5), tol = 1e-12); ll <- -o$objective
  } else { o <- optim(log(start), nll, method = "BFGS", control = list(reltol = 1e-14)); ll <- -o$value }
  ll
}

check <- function(label, got, want, digits) {
  tol <- 0.5 * 10^(-digits) + 1e-9
  bad <- abs(got - want) > tol
  if (any(bad)) stop(sprintf("%s: got %s, table %s", label,
                             paste(round(got[bad], digits), collapse = ", "), paste(want[bad], collapse = ", ")))
  invisible(TRUE)
}

run_example <- function(name, j, nj, dens, start, nparam, tab) {
  n <- sum(nj); delta <- length(j)
  l0 <- fit_base(j, nj, dens, start)
  check(paste(name, "baseline log-likelihood"), l0, tab$l0, 2)
  for (r in seq_len(nrow(tab$rows))) {
    k <- tab$rows$k[r]; f <- fit_kmd(j, nj, k, dens, start)
    lab <- sprintf("%s, k = %d", name, k)
    check(paste(lab, "lp"), f$lp, tab$rows$lp[r], 2)
    check(paste(lab, "mu"), f$theta[1], tab$rows$mu[r], 2)
    if (nparam == 2) check(paste(lab, "phi"), f$theta[2], tab$rows$phi[r], 2)
    check(paste(lab, "p"), f$p, tab$rows$p[r], 2)
    ci <- profile_ci(j, nj, k, dens, start, qchisq(1 - 0.05 / delta, 1))
    check(paste(lab, "profile interval, lower"), ci$lower, tab$rows$pB_lo[r], 2)
    check(paste(lab, "profile interval, upper"), ci$upper, tab$rows$pB_up[r], 2)
    check(paste(lab, "AIC"), -2 * f$lp + 2 * (nparam + 1), tab$rows$AIC[r], 2)
    check(paste(lab, "BIC"), -2 * f$lp + (nparam + 1) * log(n), tab$rows$BIC[r], 2)
  }
  cat(sprintf("%-32s OK (%d candidates)\n", name, nrow(tab$rows)))
}

## ---------------------------------------------------------------------------
## Example 1: urinary tract infections, k-MP (Table 9)
## ---------------------------------------------------------------------------
run_example("Example 1 (k-MP, Table 9)", 0:3, c(81, 9, 7, 1),
  dens = function(y, th) dpois(y, th[1]), start = 0.3, nparam = 1,
  tab = list(l0 = -67.14, rows = data.frame(
    k = 0:3, lp = c(-61.02, -60.09, -62.54, -66.36), mu = c(0.92, 0.41, 0.15, 0.24),
    p = c(0.29, 1.25, 0.94, 0.99), pB_lo = c(0.14, 1.09, 0.85, 0.94), pB_up = c(0.66, 1.39, 0.99, 1.00),
    AIC = c(126.04, 124.18, 129.08, 136.72), BIC = c(131.21, 129.35, 134.25, 141.89))))

## ---------------------------------------------------------------------------
## Example 2: USD/BRL runs, k-MG (Table 11), rebuilt from the raw series
## ---------------------------------------------------------------------------
d <- read.csv("data/USD_BRL_investing_2019-01-02_2020-03-31.csv")
d$date <- as.Date(d$date); d <- d[order(d$date), ]; d <- d[d$date <= as.Date("2020-03-27"), ]
R <- diff(d$close) / head(d$close, -1) * 100
s <- R[R != 0] > 0
y <- integer(0); cnt <- 0L
for (u in s) if (u) { y <- c(y, cnt); cnt <- 0L } else cnt <- cnt + 1L
stopifnot(cnt == 0L)                                  # no censored final run
nj2 <- tabulate(y + 1); j2 <- seq_along(nj2) - 1
stopifnot(identical(as.integer(nj2), c(79L, 53L, 27L, 5L, 1L, 4L)))   # Table 10
run_example("Example 2 (k-MG, Table 11)", j2, nj2,
  dens = function(y, th) dgeom(y, prob = 1 / (1 + th[1])), start = 0.9, nparam = 1,
  tab = list(l0 = -217.50, rows = data.frame(
    k = 0:5, lp = c(-213.99, -215.68, -215.80, -216.21, -215.50, -216.49),
    mu = c(0.62, 0.85, 0.80, 0.93, 0.93, 0.81), p = c(1.39, 0.91, 0.94, 1.03, 1.02, 0.99),
    pB_lo = c(1.00, 0.78, 0.85, 0.98, 0.99, 0.94), pB_up = c(1.98, 1.03, 1.02, 1.06, 1.04, 1.01),
    AIC = c(431.98, 435.36, 435.60, 436.42, 435.01, 436.98),
    BIC = c(438.24, 441.62, 441.86, 442.68, 441.27, 443.24))))

## ---------------------------------------------------------------------------
## Example 3: DMFT index, k-MNB (Table 13)
## ---------------------------------------------------------------------------
dm <- read.csv("data/DMFT_Iran_1991_frequencies.csv")
run_example("Example 3 (k-MNB, Table 13)", dm$y, dm$f,
  dens = function(y, th) dnbinom(y, size = th[2], mu = th[1]), start = c(1.6, 0.3), nparam = 2,
  tab = list(l0 = -1646.62, rows = data.frame(
    k = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 17, 19),
    lp = c(-1581.77, -1599.25, -1646.28, -1646.00, -1625.48, -1644.32, -1644.14, -1644.88, -1642.49, -1646.41, -1646.51, -1644.90, -1645.61, -1645.11, -1646.50, -1645.99, -1646.44, -1646.61),
    mu = c(3.93, 1.53, 1.60, 1.59, 1.49, 1.56, 1.55, 1.56, 1.53, 1.58, 1.61, 1.63, 1.63, 1.63, 1.59, 1.62, 1.61, 1.60),
    phi = c(3.31, 0.37, 0.26, 0.25, 0.22, 0.25, 0.25, 0.25, 0.25, 0.26, 0.26, 0.26, 0.25, 0.25, 0.26, 0.25, 0.25, 0.26),
    p = c(0.41, 1.13, 1.01, 0.99, 0.96, 0.99, 0.99, 0.99, 0.99, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00),
    pB_lo = c(0.36, 1.09, 0.98, 0.97, 0.93, 0.97, 0.97, 0.98, 0.97, 0.99, 0.99, 1.00, 1.00, 1.00, 0.99, 1.00, 0.99, 0.99),
    pB_up = c(0.46, 1.17, 1.03, 1.01, 0.98, 1.00, 1.00, 1.00, 1.00, 1.01, 1.01, 1.01, 1.01, 1.00, 1.00, 1.00, 1.00, 1.00),
    AIC = c(3169.54, 3204.49, 3298.57, 3298.01, 3256.96, 3294.65, 3294.28, 3295.77, 3290.98, 3298.82, 3299.03, 3295.81, 3297.22, 3296.22, 3299.00, 3297.99, 3298.88, 3299.22),
    BIC = c(3184.40, 3219.35, 3313.42, 3312.86, 3271.81, 3309.50, 3309.14, 3310.62, 3305.84, 3313.67, 3313.88, 3310.66, 3312.07, 3311.07, 3313.85, 3312.84, 3313.73, 3314.07))))

## ---------------------------------------------------------------------------
## Example 4: number of children, k-MP (Table 15)
## ---------------------------------------------------------------------------
fe <- read.csv("data/fertility_Germany_1985_frequencies.csv")
run_example("Example 4 (k-MP, Table 15)", fe$y, fe$f,
  dens = function(y, th) dpois(y, th[1]), start = 2.4, nparam = 1,
  tab = list(l0 = -2186.78, rows = data.frame(
    k = 0:11, lp = c(-2176.48, -2183.17, -2137.99, -2184.30, -2180.71, -2178.14, -2186.76, -2186.78, -2183.72, -2184.93, -2181.18, -2184.52),
    mu = c(2.28, 2.32, 2.47, 2.40, 2.44, 2.46, 2.38, 2.38, 2.36, 2.37, 2.37, 2.38), p = c(1.05, 1.05, 0.82, 1.03, 1.04, 1.03, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00),
    pB_lo = c(1.02, 1.00, 0.77, 0.99, 1.01, 1.01, 0.98, 0.99, 0.99, 0.99, 0.99, 0.99),
    pB_up = c(1.07, 1.09, 0.88, 1.07, 1.07, 1.05, 1.01, 1.01, 1.00, 1.00, 1.00, 1.00),
    AIC = c(4356.96, 4370.33, 4279.97, 4372.60, 4365.41, 4360.29, 4377.53, 4377.55, 4371.43, 4373.86, 4366.37, 4373.04),
    BIC = c(4367.21, 4380.58, 4290.22, 4382.85, 4375.66, 4370.54, 4387.78, 4387.80, 4381.68, 4384.11, 4376.62, 4383.29))))

cat("All checked values agree with Tables 9, 11, 13 and 15.\n")
