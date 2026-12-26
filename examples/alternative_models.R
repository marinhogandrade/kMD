###############################################################################
## Alternative models and uncertainty in the choice of k (Sections 3.1 and 5).
##
##  1. Relative likelihoods R(k), Akaike weights w_k and likelihood sets
##     {k: R(k) >= 1/8} for the three applications (Section 3.1; Examples 1-3).
##  2. Example 1 (Section 5.1): Vuong tests of the 1-MP, 0-MP and negative
##     binomial fits to the urinary tract infection counts.
##  3. Example 3 (Section 5.3): negative binomial distribution modified at zero
##     and at a second point k2 (two-point flation model), with the Bonferroni
##     adjustment for the choice of k2, and the design effect that would remove
##     the significance of the modifications (Rao and Scott, 1984).
## The Markov-chain reading and the runs test of Example 2 are in
## examples/example2_kMG_USDBRL.R.
## Base R only. Run from the root of the repository:
##   Rscript examples/alternative_models.R
###############################################################################
src <- readLines(file.path("tests", "test_tables.R"))
eval(parse(text = src[seq_len(grep("^check <- ", src) - 1)]))                     # fit_kmd() and fit_base()
dir.create("output", showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Data of the three applications
## ---------------------------------------------------------------------------
uti <- read.csv(file.path("data", "UTI_HIV_frequencies.csv"))
d <- read.csv(file.path("data", "USD_BRL_investing_2019-01-02_2020-03-31.csv"))
d$date <- as.Date(d$date); d <- d[order(d$date), ]; d <- d[d$date <= as.Date("2020-03-27"), ]
s <- sign(diff(d$close)); s <- s[s != 0]          # days with zero return excluded
runs <- integer(0); cnt <- 0L
for (v in s) if (v < 0) cnt <- cnt + 1L else { runs <- c(runs, cnt); cnt <- 0L }
tb <- table(runs)
dm <- read.csv(file.path("data", "DMFT_Iran_1991_frequencies.csv"))

dens_p  <- function(y, th) dpois(y, th[1])
dens_g  <- function(y, th) dgeom(y, prob = 1 / (1 + th[1]))
dens_nb <- function(y, th) dnbinom(y, size = th[2], mu = th[1])
ex <- list(
  list(name = "Example 1 (UTI, k-MP)",  j = uti[[1]], nj = uti[[2]], dens = dens_p, start = 0.3),
  list(name = "Example 2 (USD/BRL, k-MG)", j = as.integer(names(tb)), nj = as.vector(tb),
       dens = dens_g, start = 0.9),
  list(name = "Example 3 (DMFT, k-MNB)", j = dm$y, nj = dm$f, dens = dens_nb, start = c(1.6, 0.3)))

## ---------------------------------------------------------------------------
## 1. Relative likelihood, Akaike weights and likelihood sets for k
## ---------------------------------------------------------------------------
rl <- do.call(rbind, lapply(ex, function(e) {
  lp <- sapply(e$j, function(k) fit_kmd(e$j, e$nj, k, e$dens, e$start)$lp)
  R  <- exp(lp - max(lp))
  data.frame(example = e$name, k = e$j, lp = round(lp, 3), R = signif(R, 4),
             w = round(R / sum(R), 4), in_set_1_8 = R >= 1 / 8)
}))
cat("\n== Relative likelihood R(k), weights w_k and the set {k: R(k) >= 1/8} ==\n")
print(rl[rl$R >= 0.01, ], row.names = FALSE)
write.csv(rl, file.path("output", "relative_likelihood_k.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 2. Example 1: Vuong tests (1-MP, 0-MP and negative binomial)
## ---------------------------------------------------------------------------
j <- uti[[1]]; nj <- uti[[2]]; n <- sum(nj)
probs_kmd <- function(f, k, dens) {               # fitted k-MD probabilities at j
  pr <- f$p * dens(j, f$theta); pr[j == k] <- pr[j == k] + 1 - f$p; pr
}
f0 <- fit_kmd(j, nj, 0, dens_p, 0.3); f1 <- fit_kmd(j, nj, 1, dens_p, 0.3)
p0 <- probs_kmd(f0, 0, dens_p); p1 <- probs_kmd(f1, 1, dens_p)
nb  <- optim(log(c(0.3, 1)), function(par) -sum(nj * log(dens_nb(j, exp(par)))),
             method = "BFGS", control = list(reltol = 1e-14))
pnb <- dens_nb(j, exp(nb$par))
vuong <- function(a, b) {                          # z statistic of Vuong (1989)
  di <- rep(log(a / b), nj); z <- sqrt(n) * mean(di) / sd(di)
  c(z = z, p_value = 2 * pnorm(-abs(z)))
}
cat("\n== Example 1: urinary tract infections ==\n")
cat(sprintf("log-likelihoods: 0-MP %.2f, 1-MP %.2f, NB %.2f (phi = %.2f, AIC %.2f)\n",
            sum(nj * log(p0)), sum(nj * log(p1)), -nb$value, exp(nb$par[2]), 2 * nb$value + 4))
print(round(rbind("1-MP vs 0-MP" = vuong(p1, p0), "0-MP vs NB" = vuong(p0, pnb),
                  "1-MP vs NB" = vuong(p1, pnb)), 3))
cat("expected frequencies, 0-MP:", round(n * p0, 1), "| 1-MP:", round(n * p1, 1), "\n")

## First step for overlapping models (Vuong, 1989, Sections 4 and 6). The three
## models contain the Poisson distribution. If the data came from it, the fits
## would converge to the same distribution, the variance omega^2 of the log-ratios
## would be zero and z would not be asymptotically normal. H0: omega^2 = 0 is
## tested by n * omega^2_hat, with its distribution under the fitted Poisson
## distribution obtained by parametric bootstrap and, for the 0-MP and 1-MP pair,
## also from Vuong's weighted sum of chi-squared variables.
fit_probs <- function(j, nj) {                     # fitted probabilities at j, 3 models
  n <- sum(nj)
  kmp <- function(k) {
    nk <- sum(nj[j == k]); o <- j != k
    g <- function(l) -(sum(nj[o] * dpois(j[o], exp(l), log = TRUE)) - (n - nk) * log1p(-dpois(k, exp(l))))
    mu <- exp(optimize(g, c(-15, 3), tol = 1e-10)$minimum)
    pr <- (n - nk) / n * dpois(j, mu) / (1 - dpois(k, mu)); pr[j == k] <- nk / n; pr
  }
  m <- sum(j * nj) / n                             # ML estimate of mu in the NB distribution
  h <- function(l) -sum(nj * dnbinom(j, size = exp(l), mu = m, log = TRUE))
  phi <- exp(optimize(h, c(-6, 14), tol = 1e-8)$minimum)
  list(m0 = kmp(0), m1 = kmp(1), nb = dnbinom(j, size = phi, mu = m))
}
n_omega2 <- function(j, nj) {
  f <- fit_probs(j, nj); n <- sum(nj)
  v <- function(a, b) { l <- log(a / b); sum(nj * l^2) - sum(nj * l)^2 / n }
  c("1-MP vs 0-MP" = v(f$m1, f$m0), "0-MP vs NB" = v(f$m0, f$nb), "1-MP vs NB" = v(f$m1, f$nb))
}
obs <- n_omega2(j, nj); mu0 <- sum(j * nj) / n
B <- if (nzchar(Sys.getenv("KMD_B"))) as.integer(Sys.getenv("KMD_B")) else 20000
set.seed(2026)
bt <- replicate(B, { t <- table(rpois(n, mu0)); n_omega2(as.integer(names(t)), as.vector(t)) })
## Vuong's weighted chi-squared distribution, pair 0-MP and 1-MP, parameters (mu, omega)
lf <- function(par, k) ifelse(j == k, log(1 - par[2]),
                              log(par[2]) + dpois(j, par[1], log = TRUE) - log1p(-dpois(k, par[1])))
par_k <- function(f, k) c(f$theta, 1 - nj[j == k] / n)
score <- function(par, k) sapply(1:2, function(i) { e <- replace(c(0, 0), i, 1e-5)
  (lf(par + e, k) - lf(par - e, k)) / 2e-5 })
hess <- function(par, k) optimHess(par, function(q) sum(nj * lf(q, k)) / n)
a0 <- par_k(f0, 0); a1 <- par_k(f1, 1)
S <- cbind(score(a1, 1), score(a0, 0)); BB <- crossprod(S * sqrt(nj / n))
D <- rbind(cbind(-solve(hess(a1, 1)), matrix(0, 2, 2)), cbind(matrix(0, 2, 2), solve(hess(a0, 0))))
lam2 <- Re(eigen(BB %*% D)$values)^2
wchi <- colSums(lam2 * matrix(rchisq(4 * 1e6, 1), 4))
cat("\nFirst step (H0: omega^2 = 0):\n")
print(data.frame(pair = names(obs), n_omega2 = round(obs, 2),
                 p_bootstrap = signif((1 + rowSums(bt >= obs)) / (B + 1), 3),
                 p_weighted_chisq = c(signif(mean(wchi >= obs[1]), 3), NA, NA)), row.names = FALSE)
l_p <- sum(nj * dpois(j, mu0, log = TRUE))
cat(sprintf("Likelihood ratio statistics against the Poisson distribution: 0-MP %.2f, 1-MP %.2f, NB %.2f\n",
            2 * (f0$lp - l_p), 2 * (f1$lp - l_p), 2 * (-nb$value - l_p)))

## ---------------------------------------------------------------------------
## 3. Example 3: modification at zero and at a second point k2
## ---------------------------------------------------------------------------
y <- dm$y; f <- dm$f; n <- sum(f)
fitK <- function(K) {                              # flation model at the set K
  inK <- y %in% K; nK <- sum(f[inK])
  nll <- function(par) { mu <- exp(par[1]); phi <- exp(par[2])
    -(sum(f[!inK] * dnbinom(y[!inK], size = phi, mu = mu, log = TRUE)) -
        (n - nK) * log1p(-sum(dnbinom(K, size = phi, mu = mu)))) }
  best <- NULL
  for (st in list(c(log(4), log(3)), c(log(1.5), log(0.3)), c(log(2), log(1)))) {
    o <- optim(st, nll, method = "Nelder-Mead", control = list(reltol = 1e-14, maxit = 2e4))
    o <- optim(o$par, nll, method = "BFGS", control = list(reltol = 1e-14))
    if (is.null(best) || o$value < best$value) best <- o
  }
  lw <- sum(sapply(K, function(k) { nk <- f[y == k]; if (nk > 0) nk * log(nk / n) else 0 })) +
    (n - nK) * log((n - nK) / n)
  list(K = K, mu = exp(best$par[1]), phi = exp(best$par[2]), ll = lw - best$value)
}
l_nb <- -optim(c(log(1.6), log(0.26)), function(p) -sum(f * dnbinom(y, size = exp(p[2]), mu = exp(p[1]), log = TRUE)),
               method = "BFGS", control = list(reltol = 1e-14))$value
m0 <- fitK(0)
sec <- do.call(rbind, lapply(setdiff(y, 0), function(k) {
  m <- fitK(c(0, k)); LR <- 2 * (m$ll - m0$ll)
  data.frame(k2 = k, ll = m$ll, LR = LR, p_value = pchisq(LR, 1, lower.tail = FALSE))
}))
sec <- sec[order(-sec$LR), ]; d2 <- nrow(sec)
cat("\n== Example 3: DMFT index, model modified at 0 and k2 ==\n")
print(head(transform(sec, ll = round(ll, 2), LR = round(LR, 2), p_value = signif(p_value, 3)), 5),
      row.names = FALSE)
m04 <- fitK(c(0, 4)); LR4 <- 2 * (m04$ll - m0$ll)
cat(sprintf("{0,4}-MNB: LR = %.2f, unadjusted p = %.4f, Bonferroni (%d candidates) p = %.3f, critical value %.2f\n",
            LR4, pchisq(LR4, 1, lower.tail = FALSE), d2,
            min(1, d2 * pchisq(LR4, 1, lower.tail = FALSE)), qchisq(1 - 0.05 / d2, 1)))
cat(sprintf("AIC: NB %.2f, 0-MNB %.2f, {0,4}-MNB %.2f\n", -2 * l_nb + 4, -2 * m0$ll + 6, -2 * m04$ll + 8))
cat(sprintf("BIC: NB %.2f, 0-MNB %.2f, {0,4}-MNB %.2f\n", -2 * l_nb + 2 * log(n),
            -2 * m0$ll + 3 * log(n), -2 * m04$ll + 4 * log(n)))
L0 <- 2 * (m0$ll - l_nb); delta <- length(y)
cat(sprintf("Design effect that would remove the significance: zero inflation %.1f (Lambda(0) = %.2f, critical value %.2f); modification at four %.2f\n",
            L0 / qchisq(1 - 0.05 / delta, 1), L0, qchisq(1 - 0.05 / delta, 1), LR4 / qchisq(1 - 0.05 / d2, 1)))
