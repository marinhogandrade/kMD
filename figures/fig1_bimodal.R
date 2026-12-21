###############################################################################
## Figure 1 (Section 1): frequency distribution of an artificial bimodal count
## data set, with the modes Mo1 and Mo2 and a value k between them whose
## frequency is lower than expected. Run from the repository root:
##   Rscript figures/fig1_bimodal.R
###############################################################################
dir.create("output", showWarnings = FALSE)

freq <- c(1,3,10,14,20,17,12,11,6,4,3,5,10,13,15,20,13,10,4,2,1)  # illustrative frequencies
x    <- seq_along(freq) - 1
mo1 <- 4; mo2 <- 15; k <- 10                                      # positions

pdf(file.path("output", "Fig_bimodal_barras.pdf"), width = 6, height = 3.8)
par(mar = c(3.8, 3.6, 0.5, 0.5), mgp = c(2, 0.5, 0), cex.lab = 1.1)
b <- barplot(freq, space = 0.15, col = "grey80", border = "grey30",
             axes = FALSE, ylim = c(0, max(freq) * 1.12))
title(xlab = expression("Observation " * (j)), line = 2.4)
title(ylab = expression("Frequency " * (f[j])), line = 1.6)
axis(1, at = b[c(mo1, k, mo2) + 1],
     labels = expression(Mo[1], k, Mo[2]), tick = FALSE, line = 0.2, cex.axis = 1.1)
abline(v = b[c(mo1, k, mo2) + 1], lty = 2, col = "grey20")
box(bty = "l")
invisible(dev.off())
