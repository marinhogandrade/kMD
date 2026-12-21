###############################################################################
## Estudo de simulação 2 (Seção 4.2) de Conceição et al., "Modeling count data
## by k-modified distributions": identificar uma distribuição PS (sem
## modificação) pela sua versão k-modificada.
##
## Para cada amostra gerada de uma Poisson(mu) ou NB(mu, phi) SEM modificação:
##   1. ajusta a k-MPS para todo k em D (valores distintos observados);
##      delta = nº de k candidatos ajustados com sucesso;
##   2. para cada medida de evidência zeta em {Ed, KL, SKL}, seleciona o k com
##      menor zeta;
##   3. no k selecionado, testa H0: p = 1 com o IC de Wald para p
##      (EP pela informação observada + método delta), em duas versões:
##        - IC 95%                  : p_hat -/+ z_{0.975}            * EP
##        - IC de Bonferroni        : p_hat -/+ z_{1 - alfa/(2 delta)} * EP
##      (a correção leva em conta que k foi escolhido entre delta candidatos);
##   4. conta as amostras em que H0 não é rejeitada (1 pertence ao IC).
##
## REPOSIÇÃO COMPLETA: uma réplica só é válida se (i) algum k pôde ser
## ajustado, (ii) para cada medida há um k selecionado com p_hat e EP(p_hat)
## finitos e (iii) na NB, phi_hat em todos os k selecionados está em
## [PHI_LIM_INF, PHI_LIM]. Caso contrário, é substituída por nova amostra.
## Assim, as porcentagens são calculadas sobre exatamente L réplicas
## (múltiplos de 100/L; 0,2 para L = 500).
##
## Saídas:
##   - estudo2_resultados.csv   : % favorável a H0 por cenário, intervalo e medida
##   - estudo2_diagnostico.csv  : tentativas, falhas, fronteira de phi, EPs NA,
##                                delta médio e % de k selecionados por medida
##   - tabela_estudo2.tex       : tabela LaTeX (rótulo tab:study2), no formato da
##                                Seção 4.2 reescrita
##   - estudo2_resultados.rds   : tudo, inclusive as réplicas
###############################################################################

## Run from the root of the repository, e.g.  Rscript simulations/study2_wald.R
## Outputs are written to output/.
dir.create("output", showWarnings = FALSE)

## ===========================================================================
## CONFIGURAÇÃO
## ===========================================================================
L         <- 500               # réplicas por cenário (p.ex., 20 para teste rápido)
if (nzchar(Sys.getenv("KMD_L"))) L <- as.integer(Sys.getenv("KMD_L"))  # quick test: KMD_L=20
semente   <- 2026
N_GRID    <- c(200, 500)
MU_GRID   <- c(0.5, 2.0, 5.0)
PHI       <- 2.0               # phi verdadeiro da NB
DISTS     <- c("poisson", "nb")
ALFA      <- 0.05

## Fronteiras de phi_hat (só NB; mesmas regras do Estudo 1):
## a réplica é substituída se phi_hat, em algum k selecionado, sair de
## [PHI_LIM_INF, PHI_LIM]
DESCARTAR_FRONTEIRA <- TRUE
PHI_LIM     <- 100
PHI_LIM_INF <- 0.05
PHI_MAX     <- 1e6
MAX_TENT_FATOR <- 20           # máximo de amostras geradas por cenário = MAX_TENT_FATOR * L

MEDIDAS <- c("Ed", "KL", "SKL")

## ---------------------------------------------------------------------------
## 0. Carrega SOMENTE as funções de kmd_poisson.R e kmd_negbin.R
## ---------------------------------------------------------------------------
## Um source() direto executaria rm(), setwd(), x11() e os exemplos do fim dos
## arquivos. Aqui avaliamos apenas as expressões do tipo  nome <- function(...).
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
## Se os acentos dos arquivos derem problema, troque para encoding = "latin1".
print(carregar_funcoes(file.path("R", "kmd_poisson.R")))
print(carregar_funcoes(file.path("R", "kmd_negbin.R")))

## Garante que a versão corrigida de kmd_negbin.R foi carregada
if (!any(grepl("rcond", deparse(fit_kmnb_fixed_k))))
  stop("kmd_negbin.R desatualizado: substitua pela versão corrigida.")

## ---------------------------------------------------------------------------
## 1. Erro-padrão de p_hat num ajuste com k fixo (informação observada + delta)
## ---------------------------------------------------------------------------
## f: saída de fit_kmpois_fixed_k() ou de fit_kmnb_fixed_k(); n: tamanho amostral
ep_p <- function(f, n, dist) {
  nk    <- f$nk
  var_w <- if (nk > 0 && nk < n)
             1 / (nk / (1 - f$omega)^2 + (n - nk) / f$omega^2) else NA
  if (dist == "poisson") {
    ## p = omega / (1 - pi(k; lambda)): delta em (omega, lambda)
    var_l <- if (is.finite(f$hess) && f$hess < 0) -1 / f$hess else NA
    pk    <- dpois(f$k, f$lambda)
    dpk   <- pk * (f$k / f$lambda - 1)
    v     <- (1 / (1 - pk))^2 * var_w + (f$omega * dpk / (1 - pk)^2)^2 * var_l
  } else {
    ## p = omega / (1 - pi(k; mu, phi)): delta em (omega, mu, phi)
    J <- -f$hess
    V <- matrix(NA_real_, 2, 2)
    if (all(is.finite(J)) &&
        all(eigen(J, symmetric = TRUE, only.values = TRUE)$values > 0) &&
        rcond(J) > 1e-12)
      V <- tryCatch(solve(J), error = function(e) matrix(NA_real_, 2, 2))
    pk  <- dnb_b12(f$k, f$mu, f$phi)
    dpk <- pk * dlogpi(f$k, f$mu, f$phi)[1, ]               # (d/dmu, d/dphi)
    g   <- f$omega * dpk / (1 - pk)^2
    v   <- (1 / (1 - pk))^2 * var_w + drop(t(g) %*% V %*% g)
  }
  if (is.finite(v) && v >= 0) sqrt(v) else NA_real_
}

## ---------------------------------------------------------------------------
## 2. Ajuste de uma amostra: todos os k candidatos e o k escolhido por medida
## ---------------------------------------------------------------------------
ajusta_estudo2 <- function(y, dist, phi_max = 1e6,
                           phi_lim = 100, phi_lim_inf = 0.05) {
  y    <- as.integer(y)
  n    <- length(y)
  freq <- table(y)

  ## Todos os k em D; um candidato com problema numérico apenas sai da lista
  fits <- lapply(sort(unique(y)), function(k) tryCatch(
    if (dist == "poisson") fit_kmpois_fixed_k(y, k, freq) else
      suppressWarnings(fit_kmnb_fixed_k(y, k, freq, phi_max)),
    error = function(e) NULL))
  fits  <- fits[!vapply(fits, is.null, logical(1))]
  delta <- length(fits)
  if (delta == 0) stop("nenhum valor de k pôde ser ajustado")

  nomes <- c("delta", paste0(rep(c("k_", "p_", "ep_"), each = 3), MEDIDAS),
             "fronteira", "ep_ok")
  out <- setNames(rep(NA_real_, length(nomes)), nomes)
  out[["delta"]]     <- delta
  out[["fronteira"]] <- 0

  for (zeta in MEDIDAS) {
    v <- sapply(fits, `[[`, zeta)
    v[!is.finite(v)] <- NA
    i <- which.min(v)
    if (!length(i)) next                         # medida indefinida para todo k
    f <- fits[[i]]
    out[[paste0("k_",  zeta)]] <- f$k
    out[[paste0("p_",  zeta)]] <- f$p
    out[[paste0("ep_", zeta)]] <- ep_p(f, n, dist)
    if (dist == "nb" && (f$phi >= phi_lim || f$phi <= phi_lim_inf))
      out[["fronteira"]] <- 1
  }
  ## 1 se, para todas as medidas, há k selecionado com p_hat e EP finitos
  out[["ep_ok"]] <- as.numeric(all(is.finite(out[paste0("p_",  MEDIDAS)])) &&
                               all(is.finite(out[paste0("ep_", MEDIDAS)])))
  out
}

## ---------------------------------------------------------------------------
## 3. Um cenário: L réplicas válidas
## ---------------------------------------------------------------------------
roda_cenario2 <- function(dist, n, mu, phi, L, alfa = 0.05, semente = NULL,
                          descartar_fronteira = TRUE, phi_max = 1e6,
                          phi_lim = 100, phi_lim_inf = 0.05,
                          max_tent = 20 * L, progresso = TRUE) {
  if (!is.null(semente)) set.seed(semente)
  res <- NULL
  l <- 0; tent <- 0; falhas <- 0; n_front <- 0; sem_ep <- 0
  motivos <- character(0)
  if (progresso) pb <- txtProgressBar(0, L, style = 3)
  while (l < L && tent < max_tent) {
    tent <- tent + 1
    y <- if (dist == "poisson") rpois(n, mu) else rnbinom(n, size = phi, mu = mu)
    r <- tryCatch(ajusta_estudo2(y, dist, phi_max, phi_lim, phi_lim_inf),
                  error = function(e)
                    paste0(conditionMessage(e), " [em: ",
                           deparse(conditionCall(e))[1], "]"))
    if (is.character(r)) { falhas <- falhas + 1; motivos <- c(motivos, r); next }
    if (r[["fronteira"]] == 1) {
      n_front <- n_front + 1
      if (descartar_fronteira) next
    }
    if (r[["ep_ok"]] != 1) { sem_ep <- sem_ep + 1; next }   # k ou EP indefinido
    l <- l + 1
    res <- rbind(res, r)
    if (progresso) setTxtProgressBar(pb, l)
  }
  if (progresso) close(pb)
  if (falhas > 0) {
    cat(sprintf("  %d falha(s). Motivos:\n", falhas))
    print(sort(table(gsub("[0-9]+(\\.[0-9]+)?(e[-+]?[0-9]+)?", "#", motivos)),
               decreasing = TRUE))
  }
  if (n_front > 0)
    cat(sprintf("  %d réplica(s) com phi_hat fora de [%g, %g].\n",
                n_front, phi_lim_inf, phi_lim))
  if (sem_ep > 0)
    cat(sprintf("  %d réplica(s) sem k selecionado ou sem EP finito (substituídas).\n",
                sem_ep))
  if (l < L)
    stop(sprintf(paste0("Cenário %s, n=%d, mu=%.1f: só %d réplicas válidas em %d ",
                        "tentativas. Aumente MAX_TENT_FATOR."), dist, n, mu, l, tent))
  rownames(res) <- NULL

  ## % favorável a H0 (1 pertence ao IC), sobre as L réplicas válidas
  z95 <- qnorm(1 - alfa / 2)
  zB  <- qnorm(1 - alfa / (2 * res[, "delta"]))     # Bonferroni, por réplica
  fav <- function(z) sapply(MEDIDAS, function(zeta) {
    p <- res[, paste0("p_", zeta)]; ep <- res[, paste0("ep_", zeta)]
    stopifnot(nrow(res) == L, all(is.finite(p)), all(is.finite(ep)))
    100 * mean(abs(p - 1) <= z * ep)
  })
  tab <- data.frame(dist = dist, n = n, mu = mu,
                    intervalo = c("95%", "Bonferroni"),
                    rbind(fav(z95), fav(zB)), row.names = NULL)

  diag <- data.frame(
    dist = dist, n = n, mu = mu, L_validas = l, tentativas = tent,
    falhas = falhas, fronteira = n_front, sem_ep = sem_ep,
    pct_substituidas = 100 * (tent - l) / tent,
    delta_medio = mean(res[, "delta"]),
    ep_NA_Ed  = sum(!is.finite(res[, "ep_Ed"])),
    ep_NA_KL  = sum(!is.finite(res[, "ep_KL"])),
    ep_NA_SKL = sum(!is.finite(res[, "ep_SKL"])))
  list(tabela = tab, diagnostico = diag, replicas = res,
       motivos = table(motivos))
}

## ---------------------------------------------------------------------------
## 4. Execução
## ---------------------------------------------------------------------------
cenarios <- expand.grid(mu = MU_GRID, n = N_GRID, dist = DISTS,
                        stringsAsFactors = FALSE)[, c("dist", "n", "mu")]
cenarios

config <- list(L = L, semente = semente, PHI = PHI, ALFA = ALFA,
               MAX_TENT_FATOR = MAX_TENT_FATOR,
               DESCARTAR_FRONTEIRA = DESCARTAR_FRONTEIRA, PHI_LIM = PHI_LIM,
               PHI_LIM_INF = PHI_LIM_INF, PHI_MAX = PHI_MAX)
resultados <- vector("list", nrow(cenarios))
t0 <- Sys.time()
for (i in seq_len(nrow(cenarios))) {
  cs <- cenarios[i, ]
  cat(sprintf("\n[%2d/%d] %s, n = %d, mu = %.1f\n",
              i, nrow(cenarios), cs$dist, cs$n, cs$mu))
  resultados[[i]] <- roda_cenario2(dist = cs$dist, n = cs$n, mu = cs$mu,
                                   phi = PHI, L = L, alfa = ALFA,
                                   semente = semente + i,
                                   descartar_fronteira = DESCARTAR_FRONTEIRA,
                                   phi_max = PHI_MAX, phi_lim = PHI_LIM,
                                   phi_lim_inf = PHI_LIM_INF,
                                   max_tent = MAX_TENT_FATOR * L)
  saveRDS(list(config = config, cenarios = cenarios, resultados = resultados),
          file.path("output", "estudo2_resultados.rds"))                              # salva parcial
}
print(Sys.time() - t0)

## ---------------------------------------------------------------------------
## 5. Resultados e diagnóstico
## ---------------------------------------------------------------------------
tab  <- do.call(rbind, lapply(resultados, `[[`, "tabela"))
diag <- do.call(rbind, lapply(resultados, `[[`, "diagnostico"))
tab[MEDIDAS] <- lapply(tab[MEDIDAS], round, 2)
diag$delta_medio <- round(diag$delta_medio, 2)
diag$pct_substituidas <- round(diag$pct_substituidas, 2)
stopifnot(all(diag$L_validas == L))                 # reposição completa

cat("\n% favorável a H0: p = 1\n");  print(tab)
cat("\nDiagnóstico\n");              print(diag)

write.csv2(tab,  file.path("output", "estudo2_resultados.csv"),  row.names = FALSE, na = "-")
write.csv2(diag, file.path("output", "estudo2_diagnostico.csv"), row.names = FALSE, na = "-")
saveRDS(list(config = config, cenarios = cenarios, resultados = resultados,
             tabela = tab, diagnostico = diag), file.path("output", "estudo2_resultados.rds"))

## ---------------------------------------------------------------------------
## 6. Tabela LaTeX (rótulo tab:study2), no formato da Seção 4.2
## ---------------------------------------------------------------------------
gera_tabela_latex <- function(tab, arquivo = file.path("output", "tabela_estudo2.tex"),
                              n_grid = N_GRID, mu_grid = MU_GRID, phi = PHI) {
  fmt <- function(x) if (length(x) == 0 || is.na(x)) "--" else sprintf("%.2f", x)
  valores <- function(d, int, nn, m) {
    lin <- tab[tab$dist == d & tab$intervalo == int & tab$n == nn & tab$mu == m, ]
    if (nrow(lin) == 0) return(rep("--", 3))
    vapply(MEDIDAS, function(z) fmt(lin[[z]]), "")
  }
  rotulo <- c("95%" = "95\\%", "Bonferroni" = "Bonferroni")
  nlin_painel <- length(n_grid) * length(mu_grid)

  corpo <- character(0)
  for (ip in seq_along(rotulo)) {
    int <- names(rotulo)[ip]
    for (jn in seq_along(n_grid)) {
      nn <- n_grid[jn]
      for (jm in seq_along(mu_grid)) {
        m  <- mu_grid[jm]
        c1 <- if (jn == 1 && jm == 1)
                sprintf("\\multirow{%d}{*}{%s}", nlin_painel, rotulo[[int]]) else ""
        c2 <- if (jm == 1)
                sprintf("\\multirow{%d}{*}{%d}", length(mu_grid), nn) else ""
        corpo <- c(corpo, paste0(
          paste(c(c1, c2, sprintf("%.1f", m),
                  valores("poisson", int, nn, m), valores("nb", int, nn, m)),
                collapse = " & "), " \\\\"))
      }
      if (jn < length(n_grid)) corpo <- c(corpo, "\\cline{2-9}")
    }
    if (ip < length(rotulo)) corpo <- c(corpo, "\\hline")
  }

  linhas <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    paste0("\\caption{Percentage of data sets favorable to $\\mathcal{H}_0: p=1$ ",
           "for each evidence measure, with data generated from the Poisson and ",
           sprintf("negative binomial distributions ($\\phi=%.1f$), ", phi),
           "using the 95\\% Wald interval and the Bonferroni-adjusted interval ",
           "at the selected $k$.}"),
    "\\label{tab:study2}",
    "\\small",
    "\\setlength{\\tabcolsep}{4.5pt}",
    "\\renewcommand{\\arraystretch}{1.15}",
    "\\begin{tabular}{ccccccccc}",
    "\\hline",
    " & & & \\multicolumn{3}{c}{$k$-MP} & \\multicolumn{3}{c}{$k$-MNB} \\\\",
    "\\cline{4-6}\\cline{7-9}",
    "Interval & $n$ & $\\mu$ & $E_d$ & $KL$ & $SKL$ & $E_d$ & $KL$ & $SKL$ \\\\",
    "\\hline",
    corpo,
    "\\hline",
    "\\end{tabular}",
    "\\par\\smallskip",
    "\\begin{minipage}{\\linewidth}\\footnotesize",
    paste0("Note: $L=", L, "$ valid replicates per scenario. 95\\%: Wald interval ",
           "$\\hat{p}\\mp z_{0.975}\\,\\widehat{\\text{SE}}(\\hat{p})$ at the $k$ ",
           "selected by each measure; Bonferroni: interval~\\eqref{eq:ic_bonf}, ",
           "with level $1-0.05/\\delta$, where $\\delta$ is the number of candidate ",
           "values of $k$. Standard errors from the observed information matrix ",
           "and the delta method. Replicates whose fit failed, with an undefined ",
           "standard error of $\\hat{p}$ at a selected $k$, or, for the $k$-MNB ",
           "distribution, with $\\hat{\\phi} \\notin [0.05, 100]$ at a selected $k$, ",
           "were replaced by new samples, so that all percentages are computed ",
           "over the same ", L, " replicates."),
    "\\end{minipage}",
    "\\end{table}")
  writeLines(linhas, arquivo, useBytes = TRUE)
  invisible(linhas)
}

gera_tabela_latex(tab)
cat("\nTabela LaTeX gravada em tabela_estudo2.tex\n")
