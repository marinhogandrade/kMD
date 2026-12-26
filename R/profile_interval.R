###############################################################################
## Profile likelihood interval for the parameter p of a k-MD distribution
## (Section 3), for any baseline p.m.f. Base R only.
##
## profile_ci(j, nj, k, dens, start, cc)
##   j, nj : distinct values and their frequencies;   k : point of modification
##   dens  : function(y, theta), baseline p.m.f.;     start : starting values (> 0)
##   cc    : cut-off, qchisq(1 - alpha/delta, 1) for the Bonferroni adjustment
## Returns lp (maximized log-likelihood), p, lower and upper.
###############################################################################

## The log-likelihood is l(omega) + l(theta) and p = omega / {1 - pi_k(theta)}.
## The profile likelihood interval {p : 2[l_p(p_hat) - l_p(p)] <= cc} has as limits
## the minimum and the maximum of p over {2[l_max - l(omega, theta)] <= cc}. For a
## given theta, the part of cc not used by l(theta) is left for omega, whose
## limits are the two roots of a binomial likelihood ratio equation; the result
## is then optimized over theta.
xlogy <- function(x, y) ifelse(x > 0, x * log(y), 0)

omega_limit <- function(half, n, nk, side) {       # half: available drop in l(omega)
  w <- (n - nk) / n
  drop_l <- function(o) xlogy(nk, (1 - w) / (1 - o)) + xlogy(n - nk, w / o) - half
  if (half <= 0) return(w)
  if (side > 0) uniroot(drop_l, c(w, 1 - 1e-15), tol = 1e-14)$root
  else          uniroot(drop_l, c(1e-15, w), tol = 1e-14)$root
}

profile_ci <- function(j, nj, k, dens, start, cc) {
  n <- sum(nj); nk <- sum(nj[j == k]); w <- (n - nk) / n
  l_theta <- function(par) {
    th <- exp(par); -(n - nk) * log1p(-dens(k, th)) + sum(nj[j != k] * log(dens(j[j != k], th)))
  }
  one <- length(start) == 1
  if (one) {
    o <- optimize(l_theta, log(start) + c(-6, 4), maximum = TRUE, tol = 1e-12)
    par <- o$maximum; lmax <- o$objective
  } else {
    o <- optim(log(start), function(x) -l_theta(x), method = "BFGS", control = list(reltol = 1e-15, maxit = 1000))
    o <- optim(o$par, function(x) -l_theta(x), control = list(reltol = 1e-16, maxit = 5000))
    par <- o$par; lmax <- -o$value
  }
  p_hat <- w / (1 - dens(k, exp(par)))
  lim <- function(side) {
    h <- function(x) {
      half <- cc / 2 - (lmax - l_theta(x))
      if (!is.finite(half) || half < 0) return(if (one) -1e6 * (1 - min(0, half)) else -1e6)
      side * omega_limit(half, n, nk, side) / (1 - dens(k, exp(x)))
    }
    if (one) {
      g <- function(x) cc / 2 - (lmax - l_theta(x))
      a <- uniroot(g, c(par - 8, par), tol = 1e-12)$root
      b <- uniroot(g, c(par, par + 5), tol = 1e-12)$root
      gr <- seq(a, b, length.out = 401); i <- which.max(sapply(gr, h))
      side * optimize(h, gr[c(max(1, i - 1), min(401, i + 1))], maximum = TRUE, tol = 1e-12)$objective
    } else {
      x <- par; val <- -Inf
      for (s in c(0.02, 0.1, 0.3, 0.1, 0.02)) {     # restarts of Nelder-Mead
        o <- optim(x, function(u) -h(u), control = list(reltol = 1e-15, maxit = 5000, parscale = rep(s, 2)))
        if (-o$value > val) { val <- -o$value; x <- o$par }
      }
      side * val
    }
  }
  l_om <- xlogy(nk, 1 - w) + xlogy(n - nk, w)
  list(lp = l_om + lmax, p = p_hat, lower = lim(-1), upper = lim(1))
}
