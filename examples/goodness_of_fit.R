###############################################################################
## Goodness-of-fit test of the selected and baseline distributions (Section 5).
##
## Pearson statistic with the upper tail grouped. Since some expected frequencies
## are small, the parameters are estimated from the ungrouped counts and k is
## selected from the data, the p-value is obtained by parametric bootstrap: in
## each of B samples generated from the fitted distribution, k is selected again
## (fits marked "selected"), the parameters are estimated again and the statistic
## is recomputed with the same classes. The chi-squared p-value is given only for
## comparison (degrees of freedom: classes - 1 - parameters, k not counted).
##
## Base R only. Run from the root of the repository:
##   Rscript examples/goodness_of_fit.R        (KMD_B=200 for a quick test)
## Output: output/goodness_of_fit.csv
###############################################################################
B <- if (nzchar(Sys.getenv("KMD_B"))) as.integer(Sys.getenv("KMD_B")) else 10000
dir.create("output", showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------------
uti <- read.csv(file.path("data", "UTI_HIV_frequencies.csv"))
d <- read.csv(file.path("data", "USD_BRL_investing_2019-01-02_2020-03-31.csv"))
d$date <- as.Date(d$date); d <- d[order(d$date), ]; d <- d[d$date <= as.Date("2020-03-27"), ]
s <- sign(diff(d$close)); s <- s[s != 0]          # days with zero return excluded
runs <- integer(0); cnt <- 0L
for (v in s) if (v < 0) cnt <- cnt + 1L else { runs <- c(runs, cnt); cnt <- 0L }
tb <- table(runs)
dm <- read.csv(file.path("data", "DMFT_Iran_1991_frequencies.csv"))
fe <- read.csv(file.path("data", "fertility_Germany_1985_frequencies.csv"))
data_sets <- list(list(j = uti$y, nj = uti$f), list(j = as.integer(names(tb)), nj = as.vector(tb)),
                  list(j = dm$y, nj = dm$f), list(j = fe$y, nj = fe$f))

## ---------------------------------------------------------------------------
## Fits: k = NA (baseline), a fixed k, or k = "selected" (profile likelihood)
## ---------------------------------------------------------------------------
dens <- list(P  = function(y, th) dpois(y, th[1]),
             G  = function(y, th) dgeom(y, 1 / (1 + th[1])),
             NB = function(y, th) dnbinom(y, size = th[2], mu = th[1]))
gen  <- list(P  = function(n, th) rpois(n, th[1]),
             G  = function(n, th) rgeom(n, 1 / (1 + th[1])),
             NB = function(n, th) rnbinom(n, size = th[2], mu = th[1]))

fit_k <- function(j, nj, k, base) {
  n <- sum(nj); f <- dens[[base]]
  o <- if (is.na(k)) rep(TRUE, length(j)) else j != k
  nk <- n - sum(nj[o]); y <- j[o]; w <- nj[o]; ns <- n - nk
  nll <- function(l) {
    th <- exp(l); v <- -sum(w * log(f(y, th)))
    if (!is.na(k)) v <- v + ns * log1p(-f(k, th))
    if (is.finite(v)) v else 1e10
  }
  m <- max(sum(y * w) / ns, 0.05)
  if (base != "NB") {
    op <- optimize(nll, c(-10, 4), tol = 1e-8); par <- op$minimum; val <- op$objective
  } else {
    vr <- max(sum(w * (y - m)^2) / ns, 1e-6)
    op <- NULL                                     # moment and overdispersed starts
    for (ph in c(min(max(m^2 / max(vr - m, 1e-3), 0.1), 50), 0.3)) {
      z <- optim(c(log(m), log(ph)), nll, method = "L-BFGS-B", lower = c(-8, -5), upper = c(4, 10))
      if (is.null(op) || z$value < op$value) op <- z
    }
    par <- op$par; val <- op$value
  }
  om <- ns / n
  lp <- -val + if (nk > 0) nk * log(1 - om) + ns * log(om) else 0
  list(k = k, theta = exp(par), omega = om, lp = lp, base = base)
}
fit <- function(j, nj, k, base) {
  if (!identical(k, "selected")) return(fit_k(j, nj, k, base))
  fs <- lapply(j, function(kk) fit_k(j, nj, kk, base))
  fs[[which.max(vapply(fs, `[[`, 0, "lp"))]]
}
prob <- function(y, m) {
  p <- dens[[m$base]](y, m$theta)
  if (is.na(m$k)) return(p)
  ifelse(y == m$k, 1 - m$omega, m$omega * p / (1 - dens[[m$base]](m$k, m$theta)))
}
pearson <- function(j, nj, m, last) {              # classes 0, ..., last - 1, >= last
  p <- prob(0:(last - 1), m); e <- sum(nj) * c(p, 1 - sum(p))
  o <- vapply(0:(last - 1), function(v) sum(nj[j == v]), 0); o <- c(o, sum(nj[j >= last]))
  list(x2 = sum((o - e)^2 / e), o = o, e = e)
}
sim <- function(n, m) {
  if (is.na(m$k)) return(gen[[m$base]](n, m$theta))
  y <- rep(m$k, n); a <- which(runif(n) < m$omega)
  while (length(a)) { y[a] <- gen[[m$base]](length(a), m$theta); a <- a[y[a] == m$k] }
  y
}

## ---------------------------------------------------------------------------
## Models; last: first value of the grouped class
## ---------------------------------------------------------------------------
## As many classes as possible with all the expected frequencies of at least 4 under
## the selected distribution, except in Example 1, whose four values are kept.
models <- list(
  list(ex = 1, base = "P",  k = NA,         last = 3),
  list(ex = 1, base = "P",  k = "selected", last = 3),
  list(ex = 1, base = "P",  k = 0,          last = 3),
  list(ex = 2, base = "G",  k = NA,         last = 4),
  list(ex = 2, base = "G",  k = "selected", last = 4),
  list(ex = 3, base = "NB", k = NA,         last = 12),
  list(ex = 3, base = "NB", k = "selected", last = 12),
  list(ex = 4, base = "P",  k = NA,         last = 8),
  list(ex = 4, base = "P",  k = "selected", last = 8),
  list(ex = 4, base = "NB", k = "selected", last = 8))

set.seed(2026)
res <- do.call(rbind, lapply(models, function(q) {
  x <- data_sets[[q$ex]]; n <- sum(x$nj)
  m <- fit(x$j, x$nj, q$k, q$base); s0 <- pearson(x$j, x$nj, m, q$last)
  khat <- integer(B)
  st <- vapply(seq_len(B), function(b) {
    t <- table(sim(n, m)); j <- as.integer(names(t)); nj <- as.vector(t)
    mb <- fit(j, nj, q$k, q$base); khat[b] <<- if (is.na(mb$k)) -1L else mb$k
    pearson(j, nj, mb, q$last)$x2
  }, 0)
  df <- q$last - length(m$theta) - !is.na(m$k)
  r <- data.frame(example = q$ex, baseline = q$base, k = m$k, k_selected = identical(q$k, "selected"),
    last_class = q$last, loglik = round(m$lp, 2), X2 = round(s0$x2, 2), df = df,
    p_chisq = if (df > 0) signif(pchisq(s0$x2, df, lower.tail = FALSE), 3) else NA,
    p_bootstrap = signif((1 + sum(st >= s0$x2)) / (B + 1), 3), min_expected = round(min(s0$e), 2),
    same_k = round(100 * mean(khat == ifelse(is.na(m$k), -1, m$k)), 1))
  print(r, row.names = FALSE); cat("  observed:", s0$o, "\n  expected:", round(s0$e, 1), "\n"); r
}))
write.csv(res, file.path("output", "goodness_of_fit.csv"), row.names = FALSE)
cat("B =", B, "\n")
