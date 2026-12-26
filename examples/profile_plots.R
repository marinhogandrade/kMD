###############################################################################
## Profile log-likelihood plots (Figures 5a, 8a and 10a of the revised paper).
## The candidate values of k are discrete, so they are drawn as points, not
## joined by segments. Run from the repository root:
##   Rscript examples/profile_plots.R
###############################################################################
src <- readLines(file.path("tests", "test_tables.R"))
eval(parse(text = src[seq_len(grep("^check <- ", src) - 1)]))          # fit_kmd() and fit_base()
dir.create("output", showWarnings = FALSE)

d <- read.csv(file.path("data", "USD_BRL_investing_2019-01-02_2020-03-31.csv"))
d <- d[order(as.Date(d$date)), ]; d <- d[as.Date(d$date) <= as.Date("2020-03-27"), ]
s <- sign(diff(d$close)); s <- s[s != 0]
runs <- c(); cnt <- 0
for (v in s) if (v < 0) cnt <- cnt + 1 else { runs <- c(runs, cnt); cnt <- 0 }
tb <- table(runs)
dm <- read.csv(file.path("data", "DMFT_Iran_1991_frequencies.csv"))

ex <- list(
  list(file = "Fig_Profile_RegUTI", j = 0:3, nj = c(81, 9, 7, 1), base = "Poisson",
       dens = function(y, th) dpois(y, th[1]), start = 0.3),
  list(file = "Fig_Profile_VarDolar", j = as.integer(names(tb)), nj = as.vector(tb), base = "Geometric",
       dens = function(y, th) dgeom(y, prob = 1 / (1 + th[1])), start = 0.9),
  list(file = "Fig_Profile_DMFT", j = dm$y, nj = dm$f, base = "Negative binomial",
       dens = function(y, th) dnbinom(y, size = th[2], mu = th[1]), start = c(1.6, 0.3)))

draw <- function(e) {
  lp <- sapply(e$j, function(k) fit_kmd(e$j, e$nj, k, e$dens, e$start)$lp)
  l0 <- fit_base(e$j, e$nj, e$dens, e$start)
  kh <- e$j[which.max(lp)]
  par(mar = c(4, 4.6, 1, 1), las = 1)
  yl <- range(c(lp, l0)); yl <- yl + c(-0.06, 0.10) * diff(yl)
  plot(e$j, lp, type = "p", pch = 21, bg = "white", cex = 1.2, ylim = yl,
       xlim = range(e$j) + c(-0.4, 0.4), xaxt = "n",
       xlab = expression(italic(k)), ylab = expression(italic(l)[p](italic(k))))
  axis(1, at = if (length(e$j) > 8) pretty(e$j) else e$j)
  abline(h = l0, lty = 2, col = "grey40")
  legend("topright", legend = e$base, lty = 2, col = "grey40", bty = "n", cex = 0.85)
  points(kh, max(lp), pch = 19, cex = 1.4)
  text(kh, max(lp), bquote(hat(italic(k)) == .(kh)), pos = 4, cex = 0.9)
  print(round(cbind(k = e$j, lp = lp), 2)); cat(e$file, "baseline", round(l0, 2), "\n")
}
for (e in ex) {
  setEPS(); postscript(file.path("output", paste0(e$file, ".eps")), width = 4.2, height = 3.6, family = "Times")
  draw(e); dev.off()
  png(file.path("output", paste0(e$file, ".png")), width = 4.2, height = 3.6, units = "in", res = 150)
  draw(e); dev.off()
}
