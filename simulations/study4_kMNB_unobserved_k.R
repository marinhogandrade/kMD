###############################################################################
## Study 4 (Section 4.4, Appendix F, Tables F1 and F2) and an extra run of Study 2.
##  A. Power of the Bonferroni-adjusted LR test for the k-MNB distribution,
##     phi = 0.5 and 2 (estimated), mu = 1, 3, k0 in {0, mu, mu + 2},
##     r = pi_kMD(k0) / pi_X(k0) in {0.25, 0.5, 0.75, 1, 1.25, 1.5, 2},
##     n = 200, 500, L = 500.  NO replicate is replaced: the proportion of
##     replicates whose fit at k-hat is unstable (phi-hat outside [0.05, 100])
##     is reported.
##  B. Unobserved candidate values of k (k-MP, mu = 1, 3; k0 = mu, mu + 2;
##     r = 0 (k-SD), 0.25, 1; n = 100, 200, 500; L = 1000).  Candidates:
##     (i) distinct observed values; (ii) all integers 0, ..., max(y) + 1.
##  C. Study 2 (k-MNB, mu = 0.5) with the LR test computed over ALL generated
##     samples, without replacement.
## Run from the repository root:  Rscript simulations/study4_kMNB_unobserved_k.R
###############################################################################
library(parallel)
src <- readLines(file.path("tests", "test_tables.R"))
eval(parse(text = src[seq_len(grep("^check <- ", src) - 1)]))                     # fit_kmd(), fit_base()
s2 <- readLines(file.path("simulations", "study2_lrb.R"))
eval(parse(text = s2[grep("^lp_only", s2):(grep("^one_rep", s2) - 1)]))   # lp_only()
NC <- max(1, detectCores() - 0)

dens_nb <- function(x, th) dnbinom(x, size = th[2], mu = th[1])
st_nb <- function(y, k) { z <- y[y != k]; if (length(z) < 2) z <- y; m <- max(mean(z), 0.05); v <- var(z)
  c(m, min(max(m^2 / max(v - m, 1e-3), 0.1), 50)) }
dens_p <- function(x, th) dpois(x, th[1])

## draw n values from the k0-MD distribution with intensity r (hurdle form)
r_kmd <- function(n, k0, r, rbase, pk0) {
  y <- rbase(n); bad <- y == k0
  while (any(bad)) { y[bad] <- rbase(sum(bad)); bad <- y == k0 }
  y[runif(n) < r * pk0] <- k0
  y
}

## one replicate: profile over candidate set, LR-B, identification
analyse <- function(y, k0, model, cand = c("observed", "extended")) {
  tb <- table(y); jj <- as.integer(names(tb)); nn <- as.vector(tb)
  if (model == "P") { dens <- dens_p; st <- function(k) max(mean(y[y != k]), 0.05)
    l0 <- sum(nn * dpois(jj, mean(y), log = TRUE))
  } else { dens <- dens_nb; st <- function(k) st_nb(y, k); l0 <- fit_base(jj, nn, dens, st(-1)) }
  out <- list()
  for (cs in cand) {
    K <- if (cs == "observed") jj else 0:(max(y) + 1)
    fits <- lapply(K, function(k) lp_only(jj, nn, k, dens, st(k)))
    lps <- sapply(fits, `[[`, "lp")
    i <- which.max(lps); kh <- K[i]; delta <- length(K)
    Lam <- 2 * (lps[i] - l0); rejB <- Lam > qchisq(1 - 0.05 / delta, 1)
    unstable <- if (model == "NB") { ph <- fits[[i]]$theta[2]; ph < 0.05 || ph > 100 } else FALSE
    lk <- if (k0 %in% K) lps[K == k0] else lp_only(jj, nn, k0, dens, st(k0))$lp
    out[[cs]] <- c(correct = kh == k0, rejB = rejB, detloc = rejB && kh == k0,
                   rej_known = 2 * (lk - l0) > qchisq(0.95, 1), unstable = unstable,
                   delta = delta, k0_obs = k0 %in% jj)
  }
  out
}

## ---------------------------------------------------------------- Part A
gridA <- expand.grid(r = c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 2), pos = c("zero", "centre", "tail"),
                     mu = c(1, 3), phi = c(0.5, 2), n = c(200, 500), stringsAsFactors = FALSE)
gridA$k0 <- with(gridA, ifelse(pos == "zero", 0, ifelse(pos == "centre", mu, mu + 2)))
gridA$pk0 <- with(gridA, dnbinom(k0, size = phi, mu = mu))
gridA <- gridA[gridA$r * gridA$pk0 <= 1, ]
L_Q <- if (nzchar(Sys.getenv("KMD_L"))) as.integer(Sys.getenv("KMD_L")) else NA  # quick test: KMD_L=20
runA <- function(i, L = if (is.na(L_Q)) 500 else L_Q) {
  g <- gridA[i, ]; set.seed(31000 + i)
  rb <- function(m) rnbinom(m, size = g$phi, mu = g$mu)
  res <- t(sapply(seq_len(L), function(l) {
    y <- r_kmd(g$n, g$k0, g$r, rb, g$pk0)
    a <- tryCatch(analyse(y, g$k0, "NB", "observed")$observed, error = function(e) rep(NA, 7))
    a }))
  fail <- mean(is.na(res[, 1]))
  cbind(g, pct_correct_k = 100 * mean(res[, 1], na.rm = TRUE), pct_rej_lrB = 100 * mean(res[, 2], na.rm = TRUE),
        pct_detect_locate = 100 * mean(res[, 3], na.rm = TRUE), pct_rej_lr_kknown = 100 * mean(res[, 4], na.rm = TRUE),
        pct_unstable = 100 * mean(res[, 5], na.rm = TRUE), pct_failed = 100 * fail, mean_delta = mean(res[, 6], na.rm = TRUE))
}
tA <- system.time(A <- do.call(rbind, mclapply(seq_len(nrow(gridA)), runA, mc.cores = NC)))
## ---------------------------------------------------------------- Part B
gridB <- expand.grid(r = c(0, 0.25, 1), pos = c("centre", "tail"), mu = c(1, 3), n = c(100, 200, 500),
                     stringsAsFactors = FALSE)
gridB$k0 <- with(gridB, ifelse(pos == "centre", mu, mu + 2)); gridB$pk0 <- with(gridB, dpois(k0, mu))
runB <- function(i, L = if (is.na(L_Q)) 1000 else L_Q) {
  g <- gridB[i, ]; set.seed(32000 + i); rb <- function(m) rpois(m, g$mu)
  res <- lapply(seq_len(L), function(l) analyse(r_kmd(g$n, g$k0, g$r, rb, g$pk0), g$k0, "P"))
  f <- function(cs, v) 100 * mean(sapply(res, function(a) a[[cs]][v]))
  cbind(g, pct_k0_unobserved = 100 - f("observed", "k0_obs"),
        obs_correct = f("observed", "correct"), obs_rejB = f("observed", "rejB"), obs_detloc = f("observed", "detloc"),
        ext_correct = f("extended", "correct"), ext_rejB = f("extended", "rejB"), ext_detloc = f("extended", "detloc"),
        obs_delta = mean(sapply(res, function(a) a$observed["delta"])),
        ext_delta = mean(sapply(res, function(a) a$extended["delta"])))
}
tB <- system.time(B <- do.call(rbind, mclapply(seq_len(nrow(gridB)), runB, mc.cores = NC)))
## ---------------------------------------------------------------- Part C
runC <- function(n, L = if (is.na(L_Q)) 500 else L_Q, seed) {
  set.seed(seed); y_ok <- 0; gen <- 0; lr_all <- c(); valid <- c()
  while (y_ok < L) { gen <- gen + 1; y <- rnbinom(n, size = 2, mu = 0.5)
    tb <- table(y); jj <- as.integer(names(tb)); nn <- as.vector(tb)
    st <- function(k) st_nb(y, k)
    fits <- lapply(jj, function(k) lp_only(jj, nn, k, dens_nb, st(k))); lps <- sapply(fits, `[[`, "lp")
    i <- which.max(lps); l0 <- fit_base(jj, nn, dens_nb, st(-1))
    acc <- 2 * (lps[i] - l0) <= qchisq(1 - 0.05 / length(jj), 1)
    f <- tryCatch(fit_kmd(jj, nn, jj[i], dens_nb, st(jj[i])), error = function(e) NULL)
    ok <- !is.null(f) && is.finite(f$se_p) && f$se_p > 0 && f$theta[2] >= 0.05 && f$theta[2] <= 100
    lr_all <- c(lr_all, acc); valid <- c(valid, ok); y_ok <- y_ok + ok }
  data.frame(n = n, generated = gen, pct_replaced = 100 * mean(!valid),
             lrB_valid = 100 * mean(lr_all[valid]), lrB_all = 100 * mean(lr_all), lrB_replaced = 100 * mean(lr_all[!valid]))
}
C <- rbind(runC(200, seed = 33001), runC(500, seed = 33002))

dir.create("output", showWarnings = FALSE)
write.csv(A, file.path("output", "study4_power_kMNB.csv"), row.names = FALSE)
write.csv(B, file.path("output", "study4_unobserved_k.csv"), row.names = FALSE)
write.csv(C, file.path("output", "study2_kMNB_all_samples.csv"), row.names = FALSE)
print(tA); print(tB)
