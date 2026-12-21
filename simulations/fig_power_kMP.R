# Figure: power of the Bonferroni-adjusted likelihood ratio test for the
# k-MP distribution (Study 3, Section 4.3, Figure 4).
# Input: output/study3_power_kMP.csv, written by simulations/study3_power_kMP.R
# Usage (from the repository root): Rscript simulations/fig_power_kMP.R [input csv] [output file]
args     <- commandArgs(trailingOnly = TRUE)
in_csv   <- if (exists("in_csv"))   in_csv   else if (length(args) >= 1) args[1] else file.path("output", "study3_power_kMP.csv")
out_file <- if (exists("out_file")) out_file else if (length(args) >= 2) args[2] else file.path("output", "fig_power_kMP.eps")

d <- read.csv(in_csv)
rs  <- sort(unique(d$r)); ns <- sort(unique(d$n))
col <- c("#9BB7D4", "#4F81BD", "#0B2E59")      # n = 100, 200, 500
pch <- c(21, 22, 24)

panel <- function(mu, pos, letter, left, bottom) {
  s  <- d[d$mu == mu & d$pos == pos, ]
  k0 <- s$k0[1]; pk <- dpois(k0, mu)
  plot(NA, xlim = log(range(rs)) + c(-0.08, 0.08), ylim = c(0, 100), log = "",
       axes = FALSE, xlab = "", ylab = "")
  abline(h = 5, col = "grey60", lty = 3, lwd = 0.8)
  abline(v = 0, col = "grey85", lwd = 0.8)
  for (i in seq_along(ns)) {
    z <- s[s$n == ns[i], ]; z <- z[order(z$r), ]
    lines(log(z$r), z$pct_rej_lr_kknown, col = col[i], lty = 2, lwd = 0.9)
    lines(log(z$r), z$pct_rej_lrB, col = col[i], lwd = 1.3)
    points(log(z$r), z$pct_rej_lrB, pch = pch[i], bg = col[i], col = "black", cex = 0.8, lwd = 0.6)
  }
  axis(1, at = log(rs), labels = format(rs), cex.axis = 0.875,
       lwd = 0.7, tcl = -0.25, mgp = c(1.6, 0.35, 0))
  axis(2, at = seq(0, 100, 25), labels = left, las = 1, cex.axis = 0.875,
       lwd = 0.7, tcl = -0.25, mgp = c(1.6, 0.45, 0))
  title(main = bquote(paste("(", .(letter), ") ", mu == .(mu), ", ", italic(k)[0] == .(k0),
                       ", ", pi[X](italic(k)[0]) == .(sprintf("%.2f", pk)))),
        adj = 0, font.main = 1, cex.main = 1, line = 0.4)
  if (left)   mtext(expression("Rejection of " * H[0] * " (%)"), side = 2, line = 2.0, cex = 1)
  if (bottom) mtext(expression(italic(r) == pi[k-MD](italic(k)[0]) / pi[X](italic(k)[0])),
                    side = 1, line = 1.7, cex = 1)
}

draw <- function() {
  par(mfrow = c(2, 3), mar = c(2.9, 3.2, 1.6, 1.0), oma = c(0, 0, 1.6, 0), ps = 8, cex = 1)
  lab <- letters[1:6]; j <- 0
  for (mu in c(1, 3)) for (pos in c("zero", "centre", "tail")) {
    j <- j + 1; panel(mu, pos, lab[j], left = pos == "zero", bottom = mu == 3)
  }
  par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
  plot(NA, xlim = 0:1, ylim = 0:1, axes = FALSE, xlab = "", ylab = "")
  legend("top", horiz = TRUE, bty = "n", x.intersp = 0.6, seg.len = 1.6, text.width = NA,
         legend = c(expression(italic(n) == 100), expression(italic(n) == 200),
                    expression(italic(n) == 500 * "      "), expression("Bonferroni-adjusted, " * italic(k) * " selected   "), expression(italic(k) * " known, level 0.05")),
         col = c(col, "black", "black"), pt.bg = c(col, NA, NA), pch = c(pch, NA, NA),
         lty = c(1, 1, 1, 1, 2), lwd = c(1.3, 1.3, 1.3, 1.3, 0.9), pt.cex = 0.8)
}

if (grepl("\\.png$", out_file)) png(out_file, width = 6.3, height = 4.0, units = "in", res = 200, pointsize = 8) else if (grepl("\\.pdf$", out_file)) cairo_pdf(out_file, width = 6.3, height = 4.0, pointsize = 8) else
  cairo_ps(out_file, width = 6.3, height = 4.0, pointsize = 8, onefile = FALSE)
draw()
invisible(dev.off())

