# Figure: confounding between the modification at zero and the dispersion
# parameter phi of the k-MNB distribution (Section 4.1, Tables 3-6, Figure 3).
# Input (written by simulations/study1_kMNB.R --true-k and --phi-known):
#   sim_kmnb_diagnostico_k.csv                    phi estimated (Tables 3 and 4)
#   sim_kmnb_diagnostico_k_hat_phi_conhecido.csv  phi known     (Tables 5 and 6)
# Usage (from the repository root): Rscript simulations/fig_confounding_phi.R [input folder] [output file]

args    <- commandArgs(trailingOnly = TRUE)
in_dir  <- if (exists("in_dir"))  in_dir  else if (length(args) >= 1) args[1] else "output"
out_file <- if (exists("out_file")) out_file else if (length(args) >= 2) args[2] else file.path("output", "fig_confounding_phi.eps")

est <- read.csv2(file.path(in_dir, "sim_kmnb_diagnostico_k.csv"), encoding = "UTF-8")
kno <- read.csv2(file.path(in_dir, "sim_kmnb_diagnostico_k_hat_phi_conhecido.csv"), encoding = "UTF-8")

# percentage of samples in which the KL measure selects the true k
d <- merge(est[, c("n", "k", "tipo", "mu", "fr_KL")],
           kno[, c("n", "k", "tipo", "mu", "fr_KL")],
           by = c("n", "k", "tipo", "mu"), suffixes = c("_est", "_known"))
d <- d[d$k == 0, ]
d$inflated <- grepl("^infla", d$tipo)

panel <- function(z, main, letter) {
  z <- z[order(z$n, z$mu), ]
  y <- c(7, 6, 5, 3, 2, 1)                      # n = 200 above, n = 500 below
  plot(NA, xlim = c(0, 100), ylim = c(0.5, 8.1), axes = FALSE, xlab = "", ylab = "")
  abline(v = seq(0, 100, 25), col = "grey90", lwd = 0.6)
  segments(z$fr_KL_est, y, z$fr_KL_known, y, col = "grey55", lwd = 1.4)
  points(z$fr_KL_est,   y, pch = 21, bg = "white",   col = "black",   cex = 1.15, xpd = NA)
  points(z$fr_KL_known, y, pch = 19,                 col = "#0B5FA5", cex = 1.15, xpd = NA)
  axis(1, at = seq(0, 100, 25), cex.axis = 0.9, lwd = 0.7, tcl = -0.25, mgp = c(1.6, 0.35, 0))
  for (i in seq_along(y))
    mtext(bquote(mu == .(sprintf("%.1f", z$mu[i]))), side = 2, at = y[i], las = 1, line = 0.5, cex = 0.9)
  text(0, 7.85, expression(italic(n) == 200), adj = c(0, 0.5), cex = 0.9)
  text(0, 3.85, expression(italic(n) == 500), adj = c(0, 0.5), cex = 0.9)
  title(main = paste0("(", letter, ") ", main), adj = 0, font.main = 1, cex.main = 1, line = 0.5)
  mtext(expression("Correct identification of " * italic(k) == 0 * " (%)"), side = 1, line = 1.6, cex = 1)
}

draw <- function() {
  par(mfrow = c(1, 2), mar = c(2.8, 3.6, 1.6, 0.8), oma = c(0, 0, 1.4, 0), ps = 8, cex = 1)
  panel(d[d$inflated, ],  "0-inflated, p = 0.7", "a")
  panel(d[!d$inflated, ], "0-deflated, p = 1.2", "b")
  par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
  plot(NA, xlim = 0:1, ylim = 0:1, axes = FALSE, xlab = "", ylab = "")
  legend("top", horiz = TRUE, bty = "n", inset = 0.0, x.intersp = 0.8,
         legend = expression(phi * " estimated", phi * " known"),
         pch = c(21, 19), pt.bg = "white", col = c("black", "#0B5FA5"), pt.cex = 1.15, cex = 1)
}

cairo_ps(out_file, width = 5.3, height = 2.9, pointsize = 8, onefile = FALSE)  # EPS with embedded fonts
draw()
invisible(dev.off())
