###############################################################################
## Figure 11(a) (Section 5.3): negative binomialness and k-MNBinomialness plots
## for the DMFT data, with the NB, 0-MNB and 1-MNB fits. The empirical ratios
## are drawn only where both f_{j-1} > 0 and f_j > 0 (values 16 and 18 are
## not observed). Run from the root of the repository:
##   Rscript examples/fig11a_kMNBinomialness_DMFT.R
###############################################################################
src <- readLines(file.path("tests", "test_tables.R")); eval(parse(text = src[seq_len(grep("^check <- ", src) - 1)]))
dm <- read.csv(file.path("data", "DMFT_Iran_1991_frequencies.csv")); jj <- dm$y; nn <- dm$f
dnb <- function(x, th) dnbinom(x, size = th[2], mu = th[1])
o <- optim(log(c(1.6, 0.3)), function(p) -sum(nn * log(dnb(jj, exp(p)))), method = "BFGS", control = list(reltol = 1e-14))
th_nb <- exp(o$par)
f0 <- fit_kmd(jj, nn, 0, dnb, c(1.6, 0.3)); f1 <- fit_kmd(jj, nn, 1, dnb, c(1.6, 0.3))
cat("NB", round(th_nb, 3), " 0-MNB", round(f0$theta, 3), round(f0$p, 3), " 1-MNB", round(f1$theta, 3), round(f1$p, 3), "\n")
y <- 0:19
pk <- function(th, p, k) { pr <- p * dnb(y, th); pr[y == k] <- 1 - p + p * dnb(k, th); pr }
P <- list(NB = dnb(y, th_nb), `0-MNB` = pk(f0$theta, f0$p, 0), `1-MNB` = pk(f1$theta, f1$p, 1))
lr <- lapply(P, function(pr) log(pr[-length(pr)] / pr[-1]))     # log(pi_{j-1}/pi_j), j = 1..19
fr <- numeric(20); fr[jj + 1] <- nn
emp <- ifelse(fr[-20] > 0 & fr[-1] > 0, log(fr[-20] / fr[-1]), NA)
j1 <- 1:19
print(round(cbind(j = j1, emp = emp, NB = lr$NB, M0 = lr$`0-MNB`, M1 = lr$`1-MNB`), 2))
# Shows: DMFT k-MNBinomialness plot: points/lines, log(j) across, log ratio of successive probabilities up; empirical, NB, 0-MNB, 1-MNB. 0-MNB follows the empirical ratios most closely.
# Methods:
# 1. DMFT frequencies of 1045 children (Iran, 1991) read from the repository CSV.
# 2. NB, 0-MNB and 1-MNB fitted by maximum likelihood (profile fits of the paper, tests/test_tables.R).
# 3. Fitted log(pi_{j-1}/pi_j) drawn for j = 1, ..., 19 as lines with markers.
# 4. Empirical log(f_{j-1}/f_j) drawn only where both frequencies are positive (undefined otherwise).
drawF <- function() {
  par(mar = c(4.2, 4.6, 0.8, 0.8), las = 1, cex.axis = 1.1, cex.lab = 1.25)
  yl <- range(c(unlist(lr), emp), na.rm = TRUE) + c(-0.1, 0.25)
  plot(log(j1), emp, type = "n", ylim = yl, xlab = expression(log(italic(j))),
       ylab = expression(log(hat(pi)[italic(j)-1] / hat(pi)[italic(j)])))
  abline(h = 0, col = "grey85")
  lines(log(j1), lr$NB, lty = 2, col = "grey45", lwd = 1.6); points(log(j1), lr$NB, pch = 2, col = "grey45", cex = 0.9)
  lines(log(j1), lr$`1-MNB`, lty = 3, col = "#1f5fa8", lwd = 1.6); points(log(j1), lr$`1-MNB`, pch = 0, col = "#1f5fa8", cex = 0.9)
  lines(log(j1), lr$`0-MNB`, lty = 1, col = "black", lwd = 1.8); points(log(j1), lr$`0-MNB`, pch = 16, cex = 0.9)
  points(log(j1), emp, pch = 4, col = "#c0392b", cex = 1.3, lwd = 2)
  legend("topright", legend = c(expression(log(f[italic(j)-1] / f[italic(j)])), "NB", "0-MNB", "1-MNB"),
         pch = c(4, 2, 16, 0), lty = c(NA, 2, 1, 3), col = c("#c0392b", "grey45", "black", "#1f5fa8"),
         lwd = c(2, 1.6, 1.8, 1.6), bty = "n", cex = 1.1)
}
dir.create("output", showWarnings = FALSE)
setEPS(); postscript(file.path("output", "Fig_kMNBinom_plot_IndexDMFT.eps"), width = 5, height = 4.2, family = "Times"); drawF(); dev.off()
png(file.path("output", "Fig_kMNBinom_plot_IndexDMFT.png"), width = 5, height = 4.2, units = "in", res = 150); drawF(); graphics.off()
