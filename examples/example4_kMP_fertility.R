###############################################################################
## Example 4 (Section 5.4), k-MP distribution:
## number of children of 1243 women, German Socio-Economic Panel, 1985
## (Winkelmann, 1995; data set 'fertility' of the R package Countr).
##
##  1. Data, frequency table and descriptive statistics           -> Table 14
##  2. k-MP fit for each candidate k (the 12 observed values), Wald and
##     Bonferroni-adjusted intervals for p, Ed, KL, SKL, AIC, BIC -> Table 15
##  3. Test of H0: p = 1 (Bonferroni-adjusted LRT), relative likelihoods R(k)
##  4. Observed and expected frequencies, goodness of fit
##  5. Sensitivity to the baseline (NB, Conway-Maxwell-Poisson, gamma count)
##     and to the sample (age and nationality)                    -> Table 16
##  6. Second point of modification, given the modification at k_hat
##  7. Figures 12(a)-(b) and 13(a)-(b), in EPS
##
## Base R only (no packages). Usage, from the folder that contains the data:
##   Rscript example4_kMP_fertility.R                      (reads fertility.csv)
##   Rscript example4_kMP_fertility.R data/fertility.csv   (another path)
## or, in R/RStudio: setwd("folder"); source("example4_kMP_fertility.R")
## The tables (.csv) and the figures (.eps) are written to the folder output/.
##
## To create fertility.csv from the package:
##   data("fertility", package = "Countr")
##   write.csv(fertility, "fertility.csv", row.names = FALSE)
###############################################################################

args <- if (interactive()) character(0) else commandArgs(trailingOnly = TRUE)
file_data <- if (length(args) > 0) args[1] else
  if (file.exists("fertility.csv")) "fertility.csv" else file.path("data", "fertility.csv")
dir.create("output", showWarnings = FALSE)
alpha <- 0.05

## ---------------------------------------------------------------------------
## Functions
## ---------------------------------------------------------------------------

## ML fit of the k-MP distribution for a fixed k (hurdle form, Theorem 3.1):
## omega has a closed form and mu is estimated from the observations != k.
## y: distinct values; f: frequencies.
fit_kMP <- function(y, f, k) {
  n <- sum(f); nk <- sum(f[y == k]); omega <- (n - nk) / n
  nll <- function(mu) (n - nk) * log1p(-dpois(k, mu)) - sum(f[y != k] * dpois(y[y != k], mu, log = TRUE))
  mu <- exp(optimize(function(l) nll(exp(l)), c(-6, 5), tol = 1e-12)$minimum)
  pk <- dpois(k, mu)
  ## observed information for mu (analytical derivatives of pi_k)
  d1 <- pk * (k / mu - 1)
  d2 <- pk * ((k / mu - 1)^2 - k / mu^2)
  J  <- sum(f[y != k] * y[y != k]) / mu^2 - (n - nk) * (d2 * (1 - pk) + d1^2) / (1 - pk)^2
  var_mu <- 1 / J
  ## p = omega / (1 - pi_k), standard error by the delta method
  p <- omega / (1 - pk)
  var_p <- omega * (1 - omega) / n / (1 - pk)^2 + (omega * d1 / (1 - pk)^2)^2 * var_mu
  lp <- (if (nk > 0) nk * log(1 - omega) else 0) + (n - nk) * log(omega) - nll(mu)
  list(k = k, lp = lp, mu = mu, se_mu = sqrt(var_mu), p = p, se_p = sqrt(var_p), p_max = 1 / (1 - pk))
}

## p.m.f. of the k-MP distribution
dkMP <- function(y, mu, p, k) { q <- p * dpois(y, mu); q[y == k] <- q[y == k] + 1 - p; q }

## Measures of fit over the observed values (Section 3.1)
measures <- function(P, q) {
  KL <- sum(P * log(P / q)); c(Ed = sqrt(sum((P - q)^2)), KL = KL, SKL = KL + sum(q * log(q / P)))
}

## Log-p.m.f. on 0, ..., 200 of each baseline (parameters on the log scale)
J <- 0:200
baselines <- list(
  "Poisson" = list(
    lpmf = function(t) dpois(J, exp(t[1]), log = TRUE),
    start = list(0.8), lower = -5, upper = 3),
  "Negative binomial" = list(
    lpmf = function(t) dnbinom(J, size = exp(t[2]), mu = exp(t[1]), log = TRUE),
    start = list(c(0.8, 3), c(0.8, 8), c(0.8, 1)), lower = c(-5, -5), upper = c(3, log(1e6))),
  "Conway-Maxwell-Poisson" = list(
    lpmf = function(t) { l <- J * t[1] - exp(t[2]) * lgamma(J + 1); m <- max(l); l - m - log(sum(exp(l - m))) },
    start = list(c(0.8, 0), c(1.2, 0.2)), lower = c(-5, -4), upper = c(10, 3)),
  "Gamma count" = list(
    lpmf = function(t) { a <- exp(t[1]); G <- c(1, pgamma(exp(t[2]), a * (1:201)))
      log(pmax(G[-length(G)] - G[-1], 1e-300)) },
    start = list(c(0, 0.8), c(0.2, 1)), lower = c(-4, -5), upper = c(4, 6)))

## ML fit of a baseline modified at the set of points K (K = integer(0): no
## modification). The probabilities of K are the observed proportions and the
## baseline is fitted to the remaining counts (Bohning and Ogden, 2021).
fit_mod <- function(b, y, f, K = integer(0)) {
  n <- sum(f); inK <- y %in% K
  nll <- function(t) {
    l <- b$lpmf(t)
    v <- sum(f[!inK]) * log1p(-sum(exp(l[K + 1]))) - sum(f[!inK] * l[y[!inK] + 1])
    if (is.finite(v)) v else 1e10
  }
  if (length(b$lower) == 1) {
    o <- optimize(nll, c(b$lower, b$upper), tol = 1e-10); par <- o$minimum; val <- o$objective
  } else {
    box <- function(t) pmin(pmax(t, b$lower), b$upper)
    os <- lapply(b$start, function(s) {
      o <- optim(s, nll, method = "L-BFGS-B", lower = b$lower, upper = b$upper)
      o <- optim(o$par, function(t) nll(box(t)), control = list(reltol = 1e-14, maxit = 5000))
      o$par <- box(o$par); o })
    o <- os[[which.min(sapply(os, `[[`, "value"))]]; par <- o$par; val <- o$value
  }
  nk <- f[inK]; r <- n - sum(nk)
  ll <- -val + if (length(K)) sum(nk * log(nk / n)) + r * log(r / n) else 0
  p  <- (r / n) / (1 - sum(exp(b$lpmf(par)[K + 1])))
  list(ll = ll, par = par, p = p, q = length(par) + length(K), K = K)
}

## Selection of k and Bonferroni-adjusted likelihood ratio test of H0: p = 1
select_k <- function(b, y, f) {
  n <- sum(f); delta <- length(y)
  b0 <- fit_mod(b, y, f); bk <- lapply(y, function(k) fit_mod(b, y, f, k))
  lp <- sapply(bk, `[[`, "ll"); i <- which.max(lp); LR <- max(0, 2 * (lp[i] - b0$ll))
  AIC <- function(a) -2 * a$ll + 2 * a$q; BIC <- function(a) -2 * a$ll + a$q * log(n)
  list(base = b0, sel = bk[[i]], row = data.frame(
    n = n, delta = delta, l0 = b0$ll, AIC0 = AIC(b0), k_hat = y[i], lp = lp[i], p = bk[[i]]$p,
    Lambda = LR, crit = qchisq(1 - alpha / delta, 1), p_adj = min(1, delta * pchisq(LR, 1, lower.tail = FALSE)),
    AIC = AIC(bk[[i]]), BIC = BIC(bk[[i]]), second_k = y[-i][which.max(lp[-i])], diff_lp = lp[i] - max(lp[-i])))
}

## Pearson statistic, with the values y >= ymax grouped
pearson <- function(b, fit, y, f, ymax = 8) {
  n <- sum(f); fr <- numeric(length(J)); fr[y + 1] <- f
  q <- fit$p * exp(b$lpmf(fit$par)); if (length(fit$K)) q[fit$K + 1] <- fr[fit$K + 1] / n
  o <- c(fr[1:ymax], sum(fr[-(1:ymax)])); e <- n * c(q[1:ymax], 1 - sum(q[1:ymax]))
  X2 <- sum((o - e)^2 / e); df <- length(o) - 1 - fit$q
  c(X2 = X2, df = df, p_value = pchisq(X2, df, lower.tail = FALSE), obs_tail = o[ymax + 1], exp_tail = e[ymax + 1])
}

freq_table <- function(x) { t <- table(x); list(y = as.integer(names(t)), f = as.integer(t)) }

## ---------------------------------------------------------------------------
## 1. Data
## ---------------------------------------------------------------------------
d <- read.csv(file_data, stringsAsFactors = TRUE)
x <- d$children; n <- length(x)
ft <- freq_table(x); y <- ft$y; f <- ft$f; delta <- length(y)
cat("== 1. Data ==\n"); print(rbind(y = y, f = f))
cat(sprintf("n = %d, mean = %.2f, SD = %.2f, variance = %.2f\n", n, mean(x), sd(x), var(x)))
## The variable year_birth cannot be a year of birth (40 to 83 in a survey of
## 1985); it is taken here as the age of the woman in 1985.
age <- d$year_birth
cat(sprintf("'year_birth' (age): %d to %d; <= 44: %d women; > 44: %d women. Not German: %d women\n",
            min(age), max(age), sum(age <= 44), sum(age > 44), sum(d$german == "no")))

## ---------------------------------------------------------------------------
## 2. k-MP fits
## ---------------------------------------------------------------------------
z <- qnorm(1 - alpha / 2); zB <- qnorm(1 - alpha / (2 * delta))
mu0 <- mean(x); l0 <- sum(f * dpois(y, mu0, log = TRUE)); P <- f / n
fits <- lapply(y, function(k) fit_kMP(y, f, k))
tab <- do.call(rbind, lapply(fits, function(a) data.frame(
  k = a$k, lp = a$lp,
  mu = a$mu, mu_lo = a$mu - z * a$se_mu, mu_up = a$mu + z * a$se_mu,
  p = a$p, p_lo = max(0, a$p - z * a$se_p), p_up = min(a$p_max, a$p + z * a$se_p),
  pB_lo = max(0, a$p - zB * a$se_p), pB_up = min(a$p_max, a$p + zB * a$se_p),
  trunc = a$p + z * a$se_p > a$p_max, truncB = a$p + zB * a$se_p > a$p_max, p_max = a$p_max,
  t(measures(P, dkMP(y, a$mu, a$p, a$k))),
  AIC = -2 * a$lp + 4, BIC = -2 * a$lp + 2 * log(n))))
cat("\n== 2. k-MP fits ==\n")
cat(sprintf("Poisson: mu = %.2f (%.2f; %.2f), logLik = %.2f, AIC = %.2f, BIC = %.2f\n", mu0,
            mu0 - z * sqrt(mu0 / n), mu0 + z * sqrt(mu0 / n), l0, -2 * l0 + 2, -2 * l0 + log(n)))
print(round(measures(P, dpois(y, mu0)), 3))
options(width = 200)
print(data.frame(k = tab$k, round(tab[, 2:10], 2), tab[, 11:12], round(tab[, c("Ed", "KL", "SKL")], 3),
                 round(tab[, c("AIC", "BIC")], 2)), row.names = FALSE)

## ---------------------------------------------------------------------------
## 3. Selection of k and test of H0: p = 1
## ---------------------------------------------------------------------------
tab$Lambda <- pmax(0, 2 * (tab$lp - l0))
tab$p_adj  <- pmin(1, delta * pchisq(tab$Lambda, 1, lower.tail = FALSE))
tab$R <- exp(tab$lp - max(tab$lp)); tab$w <- tab$R / sum(tab$R)
i <- which.max(tab$lp); kh <- tab$k[i]; best <- fits[[i]]
cat("\n== 3. Selection of k and test ==\n")
cat(sprintf("k_hat = %d; Lambda = %.2f; critical value = %.2f; adjusted p-value = %.1e; z Bonferroni = %.2f\n",
            kh, tab$Lambda[i], qchisq(1 - alpha / delta, 1), tab$p_adj[i], zB))
cat(sprintf("p = %.2f, 95%% CI (%.2f; %.2f), Bonferroni CI (%.2f; %.2f)\n",
            tab$p[i], tab$p_lo[i], tab$p_up[i], tab$pB_lo[i], tab$pB_up[i]))
cat("candidates with R(k) >= 1/8:", tab$k[tab$R >= 1 / 8], "; second best k =", tab$k[-i][which.max(tab$lp[-i])],
    sprintf("(difference in l_p: %.2f)\n", max(tab$lp) - max(tab$lp[-i])))
## unobserved candidates above the sample maximum: the selected k does not change
lu <- sapply(max(y) + 1:3, function(k) fit_kMP(y, f, k)$lp)
cat("l_p at the unobserved values", max(y) + 1:3, ":", round(lu, 2), "\n")
write.csv(tab, file.path("output", "example4_kMP_fertility.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 4. Observed and expected frequencies
## ---------------------------------------------------------------------------
eP <- n * dpois(y, mu0); eK <- n * dkMP(y, best$mu, best$p, kh)
cat("\n== 4. Observed and expected frequencies ==\n")
print(round(data.frame(y = y, observed = f, Poisson = eP, kMP = eK, dev_Poisson = f - eP, dev_kMP = f - eK), 1), row.names = FALSE)
cat(sprintf("additional mass at %d: 1 - p = %.3f (%.0f women)\n", kh, 1 - best$p, n * (1 - best$p)))

## ---------------------------------------------------------------------------
## 5. Sensitivity to the baseline and to the sample
## ---------------------------------------------------------------------------
cat("\n== 5. Sensitivity ==\n")
samples <- list("All women" = rep(TRUE, n), "Age > 44" = age > 44, "Age <= 44" = age <= 44,
                "German" = d$german == "yes", "Not German" = d$german == "no")
sens <- NULL
for (s in names(samples)) for (b in names(baselines)) {
  g <- freq_table(x[samples[[s]]]); r <- select_k(baselines[[b]], g$y, g$f)
  sens <- rbind(sens, data.frame(sample = s, baseline = b, r$row))
  if (s == "All women") {
    cat(sprintf("%s: exp(par) baseline = %s; selected = %s\n", b, paste(signif(exp(r$base$par), 4), collapse = ", "),
                paste(signif(exp(r$sel$par), 4), collapse = ", ")))
    cat("   Pearson, baseline: "); print(signif(pearson(baselines[[b]], r$base, g$y, g$f), 4))
    cat("   Pearson, selected: "); print(signif(pearson(baselines[[b]], r$sel, g$y, g$f), 4))
  }
}
num <- sapply(sens, is.numeric) & names(sens) != "p_adj"
show <- sens; show[num] <- lapply(show[num], round, 2); show$p_adj <- signif(show$p_adj, 2)
print(show, row.names = FALSE)
write.csv(sens, file.path("output", "example4_sensitivity.csv"), row.names = FALSE)
## Modification at k_hat in each sample, Poisson baseline (k fixed, unadjusted 95% CI)
for (s in names(samples)) {
  g <- freq_table(x[samples[[s]]]); a <- fit_kMP(g$y, g$f, kh); ns <- sum(g$f)
  m <- sum(g$y * g$f) / ns; LR <- 2 * (a$lp - sum(g$f * dpois(g$y, m, log = TRUE)))
  cat(sprintf("%-11s n = %4d, mean = %.2f: %d women with %d children, %.1f expected (Poisson); p = %.2f (%.2f; %.2f), Lambda(%d) = %.2f\n",
              s, ns, m, g$f[g$y == kh], kh, ns * dpois(kh, m), a$p, a$p - z * a$se_p, a$p + z * a$se_p, kh, LR))
}

## ---------------------------------------------------------------------------
## 6. Second point of modification, given the modification at k_hat
## ---------------------------------------------------------------------------
cat("\n== 6. Second point of modification ==\n")
for (b in names(baselines)) {
  k2 <- setdiff(y, kh); l1 <- fit_mod(baselines[[b]], y, f, kh)$ll
  L2 <- sapply(k2, function(k) 2 * (fit_mod(baselines[[b]], y, f, c(kh, k))$ll - l1)); j <- which.max(L2)
  cat(sprintf("%s: k2 = %d, Lambda = %.2f, adjusted p-value = %.3f\n", b, k2[j], L2[j],
              min(1, length(k2) * pchisq(L2[j], 1, lower.tail = FALSE))))
}

## ---------------------------------------------------------------------------
## 7. Figures
## ---------------------------------------------------------------------------
lab_kIP <- bquote(italic(f)[e](.(kh) * "-IP"))

## 12(a): profile log-likelihood
fig_profile <- function() {
  par(mar = c(4, 4.8, 1, 1), las = 1)
  yl <- range(c(tab$lp, l0)); yl <- yl + c(-0.06, 0.12) * diff(yl)
  plot(tab$k, tab$lp, pch = 21, bg = "white", cex = 1.2, ylim = yl, xaxt = "n", xlab = expression(italic(k)), ylab = "")
  mtext(expression(italic(l)[p](italic(k))), side = 2, line = 3.6, las = 0)
  axis(1, at = seq(0, max(y), 2)); abline(h = l0, lty = 2, col = "grey40")
  points(kh, max(tab$lp), pch = 19, cex = 1.4)
  text(kh, max(tab$lp), bquote(hat(italic(k)) == .(kh)), pos = 4, cex = 0.9)
  legend("topright", "Poisson", lty = 2, col = "grey40", bty = "n", cex = 0.85)
}
## 12(b): observed and expected frequencies
fig_bar <- function() {
  par(mar = c(4, 4, 1, 1), las = 1)
  cols <- c("grey30", "grey60", "grey88")
  bp <- barplot(rbind(f, eK, eP), beside = TRUE, col = cols, ylim = c(0, 1.05 * max(f)),
                xlab = expression(italic(y)), ylab = "Frequency")
  mtext(y, side = 1, at = colMeans(bp), line = 0.5, cex = 0.85)
  legend("topright", as.expression(list(quote(italic(f)[i]), lab_kIP, quote(italic(f)[e](P)))), fill = cols, bty = "n")
}
## 13(a): Poissonness and k-MPoissonness plots, log(pi_{j-1}/pi_j) versus log(j)
fig_ratio <- function() {
  s <- 0:max(y); fr <- numeric(length(s)); fr[y + 1] <- f; m <- length(s); j <- s[-1]
  lr <- function(q) log(q[-m] / q[-1])
  emp <- ifelse(fr[-m] > 0 & fr[-1] > 0, lr(fr), NA)
  a0 <- fits[[which(y == 0)]]
  rP <- lr(dpois(s, mu0)); r0 <- lr(dkMP(s, a0$mu, a0$p, 0)); rK <- lr(dkMP(s, best$mu, best$p, kh))
  par(mar = c(4.2, 4.6, 0.8, 0.8), las = 1)
  plot(log(j), emp, type = "n", ylim = range(c(emp, rP, r0, rK), na.rm = TRUE) + c(-0.1, 0.1),
       xlab = expression(log(italic(j))), ylab = expression(log(hat(pi)[italic(j) - 1] / hat(pi)[italic(j)])))
  abline(h = 0, col = "grey85")
  lines(log(j), rP, lty = 2, col = "grey45", type = "b", pch = 2, cex = 0.9)
  lines(log(j), r0, lty = 3, col = "#1f5fa8", type = "b", pch = 0, cex = 0.9)
  lines(log(j), rK, lty = 1, lwd = 1.6, type = "b", pch = 16, cex = 0.9)
  points(log(j), emp, pch = 8, col = "red", lwd = 1.4)
  legend("topleft", as.expression(list(quote(log(f[italic(j) - 1] / f[italic(j)])), "P", "0-MP", paste0(kh, "-MP"))),
         pch = c(8, 2, 0, 16), lty = c(NA, 2, 3, 1), col = c("red", "grey45", "#1f5fa8", "black"), bty = "n", cex = 0.95)
}
## 13(b): deviations between observed and expected frequencies
fig_dev <- function() {
  par(mar = c(4, 4.2, 1, 1), las = 1)
  D <- rbind(f - eK, f - eP); cols <- c("grey45", "grey85")
  bp <- barplot(D, beside = TRUE, col = cols, ylim = range(D) * c(1.25, 1.05), xlab = expression(italic(y)), ylab = "Deviations")
  abline(h = 0); mtext(y, side = 1, at = colMeans(bp), line = 0.5, cex = 0.85)
  legend("topright", c(paste0(kh, "-IP"), "P"), fill = cols, bty = "n")
}
figs <- list(Fig_Profile_Fertility = fig_profile, Fig_Bar_Fertility = fig_bar,
             Fig_kMPoisson_plot_Fertility = fig_ratio, Fig_Res_Fertility = fig_dev)
for (nm in names(figs)) {
  setEPS(); postscript(file.path("output", paste0(nm, ".eps")), width = 4.4, height = 3.8, family = "Times")
  figs[[nm]](); invisible(dev.off())
}
cat("\nTables and figures written to", normalizePath("output"), "\n")
