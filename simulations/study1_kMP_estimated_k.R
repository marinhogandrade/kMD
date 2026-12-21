###############################################################################
## Estudo de simulação 1 (Seção 4.1) de Conceição et al., "Modeling count data
## by k-modified distributions" — distribuição Poisson k-modificada (k-MP).
##
## Desenho (Seção 4.1):
##   L = 500 réplicas, n = 200 e 500
##   (a) k-inflação: k = 0, 2, 5;  mu = 0.5, 2.0, 5.0;  p = 0.7
##   (b) k-deflação: k = 0, 1;     mu = 0.5, 1.0, 1.5;  p = 1.2
##
## Nesta versão os ICs de 95% são de Wald, com erros-padrão obtidos da matriz
## de informação observada (sem bootstrap):
##   IC(theta) = theta_hat -/+ z_{0.975} * EP(theta_hat)
##   EP(mu) de J_{lambda lambda}; EP(p) pelo método delta em (omega, lambda).
##
## Medidas (Seção 4.1):
##   CP  : probabilidade de cobertura (%) do IC de 95%
##   B   : viés absoluto médio = média de |theta_hat - theta|
##   R   : MSE / Var das estimativas
##   fr(Ed), fr(KL), fr(SKL): % de réplicas em que a medida de evidência
##        (Seção 3.1) escolhe o k verdadeiro, ajustando a k-MP para todos os
##        valores distintos observados na amostra.
##   fr(lp) (extra): % em que a log-verossimilhança perfilada (eq. 9) escolhe k
##        (isto é, % de réplicas com k_hat correto).
##
## Observação: as estimativas de mu e p (e seus ICs) são obtidas em k_hat, o k
## que maximiza a log-verossimilhança perfilada (eq. 9). Quando k_hat difere do
## k verdadeiro, mu_hat e p_hat (que se referem a k_hat) continuam sendo
## comparados aos valores verdadeiros; esse erro entra em CP, B e R.
## fr(lp) é a % de réplicas com k_hat = k verdadeiro.
## No programa kmd_poisson.R o parâmetro mu é chamado de lambda.
###############################################################################

## Run from the root of the repository, e.g.  Rscript simulations/study1_kMP_estimated_k.R
## Outputs are written to output/.
dir.create("output", showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 0. Carrega SOMENTE as funções de kmd_poisson.R
## ---------------------------------------------------------------------------
## Um source() direto executaria rm(), setwd(), x11() e os exemplos do fim do
## arquivo. Aqui avaliamos apenas as expressões do tipo  nome <- function(...).

carregar_funcoes <- function(arquivo, encoding = "UTF-8", envir = globalenv()) {
  ex <- parse(arquivo, encoding = encoding)
  eh_funcao <- vapply(ex, function(e)
    is.call(e) &&
      (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
      is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function")),
    logical(1))
  for (e in ex[eh_funcao]) eval(e, envir)
  invisible(vapply(ex[eh_funcao], function(e) as.character(e[[2]]), ""))
}
## Se os acentos do arquivo derem problema, troque para encoding = "latin1".
print(carregar_funcoes(file.path("R", "kmd_poisson.R")))

## ---------------------------------------------------------------------------
## 1. Ajuste de uma amostra
## ---------------------------------------------------------------------------
## Ajusta a k-MP para todos os k em D (valores distintos observados) com
## fit_kmpois(); k_hat = argmax da perfilada (eq. 9). As estimativas de mu e p
## e seus EPs (informação observada + método delta) são os de fit_kmpois(),
## calculados em k_hat. Retorna também o k escolhido por Ed, KL e SKL.
## O argumento k_true não é usado no ajuste; fica só por compatibilidade.

ajusta_amostra <- function(y, k_true, usar_k_verdadeiro = FALSE) {
  y    <- as.integer(y)
  n    <- length(y)
  freq <- table(y)

  ## Identificação de k: ajusta todos os k em D (valores distintos observados)
  fit   <- suppressWarnings(fit_kmpois(y, plot = FALSE))
  sel_k <- with(fit$perfil, c(Ed  = k[which.min(Ed)],
                              KL  = k[which.min(KL)],
                              SKL = k[which.min(SKL)]))

  ## k usado para estimar mu e p
  k_uso <- if (usar_k_verdadeiro) k_true else fit$k_hat

  fk <- fit_kmpois_fixed_k(y, k_uso, freq)
  if (is.null(fk)) stop("ajuste degenerado para o k usado")
  nk    <- fk$nk
  var_l <- if (is.finite(fk$hess) && fk$hess < 0) -1 / fk$hess else NA
  var_w <- if (nk > 0 && nk < n)
             1 / (nk / (1 - fk$omega)^2 + (n - nk) / fk$omega^2) else NA
  ## Método delta para p = omega / (1 - pi_X(k; lambda)) — como em fit_kmpois()
  pk     <- dpois(k_uso, fk$lambda)
  dpk    <- pk * (k_uso / fk$lambda - 1)
  grad_p <- c(1 / (1 - pk), fk$omega * dpk / (1 - pk)^2)
  var_p  <- grad_p[1]^2 * var_w + grad_p[2]^2 * var_l

  c(mu = fk$lambda, p = fk$p,
    ep_mu = sqrt(var_l), ep_p = sqrt(var_p),
    k_Ed = sel_k[["Ed"]], k_KL = sel_k[["KL"]],
    k_SKL = sel_k[["SKL"]], k_lp = fit$k_hat)
}



## ---------------------------------------------------------------------------
## 2. Um cenário: L réplicas
## ---------------------------------------------------------------------------
## Réplicas cujo ajuste falha são descartadas e substituídas por uma nova
## amostra (até max_tent tentativas no total); o número de falhas é registrado.

roda_cenario <- function(n, k, mu, p, L , nivel = 0.95,
                         semente = NULL, max_tent = 2 * L, progresso = TRUE) {
  if (!is.null(semente)) set.seed(semente)
  z   <- qnorm(1 - (1 - nivel) / 2)
  nomes <- c("mu", "p", "ep_mu", "ep_p", "k_Ed", "k_KL", "k_SKL", "k_lp")
  res <- matrix(NA_real_, L, length(nomes), dimnames = list(NULL, nomes))

  l <- 0; tent <- 0; falhas <- 0
  if (progresso) pb <- txtProgressBar(0, L, style = 3)
  while (l < L && tent < max_tent) {
    tent <- tent + 1
    y <- rkmpois(n, lambda = mu, k = k, p = p)
    r <- tryCatch(ajusta_amostra(y, k), error = function(e) NULL)
    if (is.null(r)) { falhas <- falhas + 1; next }
    l <- l + 1
    res[l, ] <- r
    if (progresso) setTxtProgressBar(pb, l)
  }
  if (progresso) close(pb)
  if (l < L) {
    warning(sprintf("Cenário n=%d, k=%d, mu=%.1f: só %d réplicas válidas.", n, k, mu, l))
    res <- res[seq_len(l), , drop = FALSE]
  }

  ## Medidas por parâmetro
  resume <- function(est, ep, verdadeiro) {
    li <- est - z * ep; ls <- est + z * ep
    cobre <- li <= verdadeiro & verdadeiro <= ls
    vies2 <- (mean(est) - verdadeiro)^2
    varr  <- mean((est - mean(est))^2)          # variância com divisor L
    c(CP   = 100 * mean(cobre, na.rm = TRUE),
      B    = mean(abs(est - verdadeiro)),
      R    = (varr + vies2) / varr,               # MSE / Var
      n_ep_NA = sum(is.na(ep)))
  }
  fr <- 100 * colMeans(res[, c("k_Ed", "k_KL", "k_SKL", "k_lp"), drop = FALSE] == k)

  tab <- data.frame(
    n = n, k = k, tipo = if (p < 1) "inflação" else "deflação",
    parametro  = c("mu", "p"),
    verdadeiro = c(mu, p),
    rbind(resume(res[, "mu"], res[, "ep_mu"], mu),
          resume(res[, "p"],  res[, "ep_p"],  p)),
    fr_Ed  = c(fr[["k_Ed"]],  NA),
    fr_KL  = c(fr[["k_KL"]],  NA),
    fr_SKL = c(fr[["k_SKL"]], NA),
    fr_lp  = c(fr[["k_lp"]],  NA),
    L_validas = l, falhas = falhas,
    row.names = NULL
  )
  list(resumo = tab, replicas = res)
}

## ---------------------------------------------------------------------------
## 3. Grade de cenários (Seção 4.1)
## ---------------------------------------------------------------------------
cen_inf <- expand.grid(mu = c(0.5, 2.0, 5.0), k = c(0, 2, 5), n = c(200, 500))
cen_inf$p <- 0.7
cen_def <- expand.grid(mu = c(0.5, 1.0, 1.5), k = c(0, 1), n = c(200, 500))
cen_def$p <- 1.2
cenarios <- rbind(cen_inf, cen_def)
cenarios <- cenarios[, c("n", "k", "mu", "p")]

## Checagem do espaço paramétrico (eq. 3): 0 <= p <= 1 / (1 - pi_X(k; mu))
cenarios$p_max <- 1 / (1 - dpois(cenarios$k, cenarios$mu))
stopifnot(all(cenarios$p <= cenarios$p_max))
cenarios

## ---------------------------------------------------------------------------
## 4. Execução
## ---------------------------------------------------------------------------

L       <- 500          # use, p.ex., L <- 20 para um teste rápido
if (nzchar(Sys.getenv("KMD_L"))) L <- as.integer(Sys.getenv("KMD_L"))  # quick test: KMD_L=20
semente <- 2026
arq_rds <- file.path("output", "sim_kmp_resultados_k_hat.rds")

resultados <- vector("list", nrow(cenarios))
t0 <- Sys.time()
for (i in seq_len(nrow(cenarios))) {
  cs <- cenarios[i, ]
  cat(sprintf("\n[%2d/%d] n = %d, k = %d, mu = %.1f, p = %.1f\n",
              i, nrow(cenarios), cs$n, cs$k, cs$mu, cs$p))
  resultados[[i]] <- roda_cenario(n = cs$n, k = cs$k, mu = cs$mu, p = cs$p,
                                  L = L, semente = semente + i)
  saveRDS(list(cenarios = cenarios, resultados = resultados), arq_rds)  # salva parcial
}
print(Sys.time() - t0)

## ---------------------------------------------------------------------------
## 5. Tabelas no formato das Tabelas 1 (deflação) e 2 (inflação) do artigo
## ---------------------------------------------------------------------------

resumo <- do.call(rbind, lapply(resultados, `[[`, "resumo"))

formata <- function(tab) {
  out <- tab[order(tab$n, tab$k, rep(seq_len(nrow(tab) / 2), each = 2)),
             c("n", "k", "parametro", "verdadeiro", "CP", "B", "R",
               "fr_Ed", "fr_KL", "fr_SKL", "fr_lp")]
  num <- c("CP", "B", "R", "fr_Ed", "fr_KL", "fr_SKL", "fr_lp")
  out[num] <- lapply(out[num], round, 2)
  rownames(out) <- NULL
  out
}

tab1_deflacao <- formata(subset(resumo, tipo == "deflação"))
tab2_inflacao <- formata(subset(resumo, tipo == "inflação"))

cat("\nTabela 1 — k-deflated Poisson (ICs pela informação observada)\n")
print(tab1_deflacao, na.print = "-")
cat("\nTabela 2 — k-inflated Poisson (ICs pela informação observada)\n")
print(tab2_inflacao, na.print = "-")

## Diagnóstico: réplicas sem EP (informação não invertível) e ajustes que falharam

print(resumo[, c("n", "k", "parametro", "verdadeiro", "n_ep_NA", "L_validas", "falhas")])

## Arquivos (write.csv2: separador ";" e vírgula decimal, para o Excel em pt-BR)
write.csv2(tab1_deflacao, file.path("output", "sim_kmp_tabela1_deflacao_k_hat.csv"), row.names = FALSE, na = "-")
write.csv2(tab2_inflacao, file.path("output", "sim_kmp_tabela2_inflacao_k_hat.csv"), row.names = FALSE, na = "-")
saveRDS(list(cenarios = cenarios, resultados = resultados, resumo = resumo), arq_rds)


