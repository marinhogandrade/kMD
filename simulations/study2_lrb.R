###############################################################################
## Study 2 (Section 4.2) with the Bonferroni-adjusted likelihood ratio test.
## Data generated WITHOUT modification from the Poisson and negative binomial
## (phi = 2) distributions, mu = 0.5, 2, 5, n = 200, 500, L = 500 valid replicates.
## k selected by the profile log-likelihood (equivalently KL) among the distinct
## observed values; H0: p = 1 tested at the selected k by
##   (i) the 95% Wald interval, (ii) the Bonferroni-adjusted Wald interval (10),
##   (iii) the Bonferroni-adjusted likelihood ratio test (11).
## Replacement rule as in Study 2: failed fit, undefined SE of p-hat, or
## (NB) phi-hat outside [0.05, 100] at the selected k.
## Run from the repository root:  Rscript simulations/study2_lrb.R
###############################################################################
src <- readLines(file.path("tests", "test_tables.R"))
eval(parse(text = src[seq_len(grep("^check <- ", src) - 1)]))                    # fit_kmd(), fit_base()

lp_only <- function(j, nj, k, dens, start) {     # profile log-likelihood at k
  n <- sum(nj); nk <- sum(nj[j == k]); om <- (n - nk) / n
  nll <- function(par) { th <- exp(par); pk <- dens(k, th); if (!is.finite(pk) || pk >= 1) return(1e10)
    v <- -(-(n - nk) * log1p(-pk) + sum(nj[j != k] * log(dens(j[j != k], th)))); if (is.finite(v)) v else 1e10 }
  if (length(start) == 1) { o <- optimize(nll, c(log(start) - 8, log(start) + 5), tol = 1e-10); val <- o$objective; th <- exp(o$minimum)
  } else { o <- optim(log(start), nll, method = "BFGS", control = list(reltol = 1e-12, maxit = 500)); val <- o$value; th <- exp(o$par) }
  list(lp = (if (nk > 0) nk * log(1 - om) else 0) + (n - nk) * log(om) - val, theta = th)
}

one_rep <- function(y, model) {
  tb <- table(y); j <- as.integer(names(tb)); nj <- as.vector(tb); delta <- length(j)
  if (model == "P") { dens <- function(x, th) dpois(x, th[1]); st <- function(k) max(mean(y[y != k]), 0.05)
  } else { dens <- function(x, th) dnbinom(x, size = th[2], mu = th[1])
    st <- function(k) { z <- y[y != k]; m <- max(mean(z), 0.05); v <- var(z); c(m, min(max(m^2 / max(v - m, 1e-3), 0.1), 50)) } }
  lps <- sapply(j, function(k) lp_only(j, nj, k, dens, st(k))$lp)
  if (any(!is.finite(lps))) return(NULL)
  kh <- j[which.max(lps)]
  f <- tryCatch(fit_kmd(j, nj, kh, dens, st(kh)), error = function(e) NULL)
  if (is.null(f) || !is.finite(f$se_p) || f$se_p <= 0) return(NULL)
  if (model == "NB" && (f$theta[2] < 0.05 || f$theta[2] > 100)) return(NULL)
  l0 <- if (model == "P") sum(nj * dpois(j, mean(y), log = TRUE)) else fit_base(j, nj, dens, st(-1))
  Lam <- 2 * (max(lps) - l0)
  z <- qnorm(0.975); zB <- qnorm(1 - 0.05 / (2 * delta))
  c(wald = abs(f$p - 1) <= z * f$se_p,
    waldB = (max(0, f$p - zB * f$se_p) <= 1) && (1 <= min(f$pmax, f$p + zB * f$se_p)),
    lrB = Lam <= qchisq(1 - 0.05 / delta, 1), delta = delta,
    k_hat = kh, p_hat = f$p, se_p = f$se_p, Lambda = Lam)
}

L_DEFAULT <- if (nzchar(Sys.getenv("KMD_L"))) as.integer(Sys.getenv("KMD_L")) else 500  # quick test: KMD_L=20
run <- function(model, mu, n, L = L_DEFAULT, phi = 2, seed) {
  set.seed(seed); out <- matrix(NA, 0, 8); gen <- 0
  while (nrow(out) < L) { gen <- gen + 1
    y <- if (model == "P") rpois(n, mu) else rnbinom(n, size = phi, mu = mu)
    r <- tryCatch(one_rep(y, model), error = function(e) NULL)
    if (!is.null(r)) out <- rbind(out, r) }
  replicates <<- rbind(replicates, data.frame(model = model, n = n, mu = mu, replicate = seq_len(L),
    k_hat = out[, 5], p_hat = signif(out[, 6], 8), se_p = signif(out[, 7], 8), delta = out[, 4],
    Lambda = signif(out[, 8], 8), row.names = NULL))
  data.frame(model = model, n = n, mu = mu, wald95 = 100 * mean(out[, 1]), waldB = 100 * mean(out[, 2]),
             lrB = 100 * mean(out[, 3]), mean_delta = mean(out[, 4]), generated = gen)
}

replicates <- NULL                               # the L valid replicates of each scenario
grid <- expand.grid(mu = c(0.5, 2, 5), n = c(200, 500), model = c("P", "NB"), stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i)
  run(grid$model[i], grid$mu[i], grid$n[i], seed = 20260 + i)))
dir.create("output", showWarnings = FALSE)
write.csv(res, file.path("output", "study2_lrb.csv"), row.names = FALSE)
write.csv(replicates, file.path("output", "study2_lrb_replicates.csv"), row.names = FALSE)
print(res, digits = 4)
