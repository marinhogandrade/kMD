###############################################################################
## Study 1: all the measures of Tables 1-6 recomputed from the deposited
## replicates (output/*.rds), without running the simulations again.
##
## Each .rds file holds, for each of the 30 scenarios, the 500 valid replicates:
## estimates and standard errors of the parameters and the value of k selected
## by Ed, KL and SKL.
##
## Output: output/study1_tables.csv, one row per table, scenario, value of k used
## in the estimation (true or estimated) and parameter, with
##   CP   coverage (%) of the 95% Wald interval
##   Bias mean of (estimate - true value), with sign
##   MAE  mean absolute error
##   R    MSE / Var
##   fr_* percentage of replicates in which each measure selects the true k
##   replaced  percentage of generated samples replaced (k-MNB only)
##
## Run from the root of the repository:
##   Rscript simulations/study1_tables_from_replicates.R
###############################################################################

runs <- data.frame(
  file = c("sim_kmp_resultados_k_true.rds", "sim_kmp_resultados_k_hat.rds",
           "sim_kmnb_resultados_k.rds", "sim_kmnb_resultados_k_hat.rds",
           "sim_kmnb_resultados_k_hat_phi_conhecido.rds"),
  distribution = c("k-MP", "k-MP", "k-MNB", "k-MNB", "k-MNB, phi known"),
  k_used    = c("true", "estimated", "true", "estimated", "estimated"),
  deflation = c(1, 1, 3, 3, 5),           # number of the table in the paper
  inflation = c(2, 2, 4, 4, 6))

one_scenario <- function(run, scen, res) {
  y    <- res$replicas
  phi  <- if (is.null(scen$phi)) NA else scen$phi
  pars <- if (run$distribution == "k-MNB") c("mu", "phi", "p") else c("mu", "p")
  fr   <- 100 * colMeans(y[, c("k_Ed", "k_KL", "k_SKL")] == scen$k)
  gen  <- res$resumo$tentativas[1]
  do.call(rbind, lapply(pars, function(a) {
    true <- c(mu = scen$mu, phi = phi, p = scen$p)[[a]]
    est  <- y[, a]; se <- y[, paste0("ep_", a)]
    data.frame(table = if (scen$p > 1) run$deflation else run$inflation,
               distribution = run$distribution, k_used = run$k_used,
               n = scen$n, k = scen$k, mu = scen$mu, p = scen$p,
               parameter = a, true_value = true,
               CP   = 100 * mean(abs(est - true) <= qnorm(0.975) * se),
               Bias = mean(est - true),
               MAE  = mean(abs(est - true)),
               R    = mean((est - true)^2) / mean((est - mean(est))^2),
               fr_Ed = fr[[1]], fr_KL = fr[[2]], fr_SKL = fr[[3]],
               replaced = if (is.null(gen)) NA else 100 * (gen - nrow(y)) / gen)
  }))
}

out <- do.call(rbind, lapply(seq_len(nrow(runs)), function(j) {
  x <- readRDS(file.path("output", runs$file[j]))
  do.call(rbind, lapply(seq_len(nrow(x$cenarios)), function(i)
    one_scenario(runs[j, ], x$cenarios[i, ], x$resultados[[i]])))
}))
out <- out[order(out$table), ]
num <- c("CP", "Bias", "MAE", "R", "fr_Ed", "fr_KL", "fr_SKL", "replaced")
out[num] <- lapply(out[num], round, 4)
write.csv(out, file.path("output", "study1_tables.csv"), row.names = FALSE)
cat("Written output/study1_tables.csv:", nrow(out), "rows\n")
