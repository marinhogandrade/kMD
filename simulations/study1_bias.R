###############################################################################
## Viés (com sinal) dos estimadores do Estudo 1 (Tabelas 1-6), calculado a
## partir das réplicas já salvas nos .rds, sem rodar a simulação de novo.
##
##   Bias = (1/L) * soma_l (theta_hat_l - theta)      (mesmas réplicas de B e R)
##
## Run from the root of the repository, after study1_kMP_true_k.R and
## study1_kMP_estimated_k.R:  Rscript simulations/study1_bias.R
###############################################################################

vies_de_rds <- function(arq) {
  obj <- readRDS(arq)
  do.call(rbind, lapply(seq_along(obj$resultados), function(i) {
    r   <- obj$resultados[[i]]
    res <- r$replicas
    s   <- r$resumo
    s$Bias <- vapply(seq_len(nrow(s)), function(j) {
      par <- as.character(s$parametro[j])
      mean(res[, par], na.rm = TRUE) - s$verdadeiro[j]
    }, numeric(1))
    ## conferência: R = 1 + Bias^2 / Var (Var com divisor L, como em resume())
    s$R_check <- vapply(seq_len(nrow(s)), function(j) {
      est <- res[, as.character(s$parametro[j])]; est <- est[is.finite(est)]
      v <- mean((est - mean(est))^2)
      (v + s$Bias[j]^2) / v
    }, numeric(1))
    s
  }))
}

## k verdadeiro e k estimado
b_true <- vies_de_rds(file.path("output", "sim_kmp_resultados_k_true.rds"))
b_hat  <- vies_de_rds(file.path("output", "sim_kmp_resultados_k_hat.rds"))

## R recalculado deve coincidir com o R das tabelas (diferença ~ 0)
stopifnot(max(abs(b_true$R - b_true$R_check)) < 1e-8,
          max(abs(b_hat$R  - b_hat$R_check))  < 1e-8)

cols <- c("n", "k", "tipo", "parametro", "verdadeiro", "Bias", "B", "R", "CP")
out  <- merge(b_true[, cols], b_hat[, cols],
              by = c("n", "k", "tipo", "parametro", "verdadeiro"),
              suffixes = c("_true", "_hat"), sort = FALSE)
out[grep("^(Bias|B|R|CP)", names(out))] <-
  lapply(out[grep("^(Bias|B|R|CP)", names(out))], round, 3)
print(out)
write.csv2(out, file.path("output", "sim_kmp_vies.csv"), row.names = FALSE)
