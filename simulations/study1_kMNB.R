###############################################################################
## Estudo de simulação 1 (Seção 4.1) de Conceição et al., "Modeling count data
## by k-modified distributions" — distribuição Binomial Negativa k-modificada
## (k-MNB), parametrização da Tabela B12: dnbinom(y, size = phi, mu = mu).
##
## Desenho (Seção 4.1 e Tabelas 1 e 2):
##   L = 500 réplicas, n = 200 e 500, phi = 2.0 em todos os cenários
##   (a) k-inflação: k = 0, 2, 5;  mu = 0.5, 2.0, 5.0;  p = 0.7
##   (b) k-deflação: k = 0, 1;     mu = 0.5, 1.0, 1.5;  p = 1.2
##
## ICs de 95% de Wald, com erros-padrão da matriz de informação observada
## (sem bootstrap):
##   IC(theta) = theta_hat -/+ z_{0.975} * EP(theta_hat)
##   EP(mu), EP(phi): inversa de J_{theta theta} (2 x 2), theta = (mu, phi)
##   EP(p): método delta em (omega, mu, phi)  [J é bloco-diagonal em omega e theta]
##
## phi conhecido (chave PHI_CONHECIDO no bloco CONFIGURAÇÃO):
##   FALSE: phi estimado junto com mu (situação prática);
##   TRUE : phi fixado no valor verdadeiro em TODOS os ajustes (inclusive no perfil
##          em k). Estudo de referência para isolar o efeito de estimar phi:
##          quando phi é desconhecido, a modificação em k = 0 pode ser absorvida
##          por phi (confundimento entre k e phi). Com phi conhecido:
##          EP(mu) = 1/sqrt(J_{mu mu}); EP(p) pelo método delta em (omega, mu);
##          a linha de phi sai das tabelas e não há réplicas na fronteira.
##
## Medidas (Seção 4.1):
##   CP  : probabilidade de cobertura (%) do IC de 95%
##   B   : viés absoluto médio = média de |theta_hat - theta|
##   Vies: viés absoluto da média = |média(theta_hat) - theta|
##         (as colunas B das Tabelas 1 e 2 do paper para a NB parecem usar esta
##          definição; para a Poisson, B do paper coincide com o viés absoluto médio)
##   R   : MSE / Var das estimativas
##   fr(Ed), fr(KL), fr(SKL): % de amostras em que a medida de evidência
##        (Seção 3.1) escolhe o k verdadeiro, ajustando a k-MNB para todos os
##        valores distintos observados na amostra.
##   fr(lp) (extra): % de amostras com k_hat (perfilada, eq. 9) = k verdadeiro.
##   REPOSIÇÃO COMPLETA: todas as medidas (CP, B, R e fr) são calculadas sobre
##   as MESMAS L réplicas válidas. Uma réplica é válida quando (i) o ajuste não
##   falha, (ii) phi_hat está em [PHI_LIM_INF, PHI_LIM] e (iii) todos os EPs
##   (mu, phi e p) são finitos. Caso contrário, é substituída por nova amostra.
##   Assim, todas as porcentagens são múltiplos de 100/L (0,2 para L = 500).
##   As colunas fr_*_todas do resumo repetem o cálculo de fr sobre todas as
##   amostras ajustadas (inclusive as substituídas), só como diagnóstico.
##
## Escolha do k usado na estimação (chave USAR_K_VERDADEIRO no bloco CONFIGURAÇÃO):
##   TRUE : mu, phi e p estimados no k verdadeiro (comparável ao paper);
##   FALSE: estimados em k_hat, o k que maximiza a perfilada (eq. 9).
## As medidas fr não dependem dessa escolha (mas dependem de PHI_CONHECIDO).
##
## Fronteiras de phi: com mu pequeno, a NB k-subtraída é pouco informativa
## sobre phi e phi_hat pode divergir para os dois lados:
##   phi_hat -> Inf : a NB tende à Poisson                    (phi_hat >= PHI_LIM)
##   phi_hat -> 0   : a NB truncada tende à série logarítmica (phi_hat <= PHI_LIM_INF);
##                    para k = 0, pi_X(0) -> 1 e p_hat = omega/(1 - pi_X(0)) explode.
## Essas réplicas são contadas (colunas front_sup e front_inf) e, se
## DESCARTAR_FRONTEIRA = TRUE, substituídas por nova amostra (como as falhas e
## as réplicas sem EP finito, coluna sem_ep).
###############################################################################

## Run from the root of the repository, e.g.  Rscript simulations/study1_kMNB.R
## Outputs are written to output/.
dir.create("output", showWarnings = FALSE)

## ===========================================================================
## CONFIGURAÇÃO — todas as escolhas do estudo ficam aqui
## ===========================================================================
L                   <- 500     # réplicas por cenário (p.ex., 20 para um teste rápido)
if (nzchar(Sys.getenv("KMD_L"))) L <- as.integer(Sys.getenv("KMD_L"))  # quick test: KMD_L=20
semente             <- 2026

## Escolha do k usado para estimar mu, phi e p em cada réplica:
##   TRUE : k verdadeiro (o que gerou os dados) — comparável às Tabelas 1 e 2 do paper
##   FALSE: k_hat, o k que maximiza a log-verossimilhança perfilada (eq. 9)
## A identificação de k (colunas fr) é calculada da mesma forma nos dois casos.

USAR_K_VERDADEIRO   <- FALSE #TRUE

## phi conhecido? TRUE: phi fixado no valor verdadeiro (estudo de referência)
##                FALSE: phi estimado (situação prática)
PHI_CONHECIDO       <- FALSE

## Fronteiras de phi_hat (ver cabeçalho; sem efeito quando PHI_CONHECIDO = TRUE)
DESCARTAR_FRONTEIRA <- TRUE    # substitui réplicas com phi_hat fora de [PHI_LIM_INF, PHI_LIM]
PHI_LIM             <- 100     # fronteira superior (= 50 vezes o phi verdadeiro)
PHI_LIM_INF         <- 0.05    # fronteira inferior (= phi verdadeiro / 40)
PHI_MAX             <- 1e6     # limite superior de phi na otimização
MAX_TENT_FATOR      <- 20      # máximo de amostras geradas por cenário = MAX_TENT_FATOR * L

## Cenários a rodar: "deflacao", "inflacao" ou "ambos".
## As sementes dependem da posição do cenário na grade COMPLETA, de modo que
## rodar só a deflação reproduz exatamente as mesmas réplicas da rodada "ambos".
CENARIOS            <- "ambos"

## Command-line switches (override the two keys above):
##   Rscript simulations/study1_kMNB.R --true-k      Tables 3-4, column "True k"
##   Rscript simulations/study1_kMNB.R               Tables 3-4, column "Estimated k"
##   Rscript simulations/study1_kMNB.R --phi-known   Tables 5-6 (phi known)
.args <- commandArgs(trailingOnly = TRUE)
if ("--true-k" %in% .args)    USAR_K_VERDADEIRO <- TRUE
if ("--phi-known" %in% .args) PHI_CONHECIDO     <- TRUE

## Rótulo e sufixo dos arquivos de saída, derivados das escolhas de k e de phi
stopifnot(is.logical(USAR_K_VERDADEIRO), is.logical(PHI_CONHECIDO))
rotulo  <- paste0(if (USAR_K_VERDADEIRO) "k verdadeiro" else "k_hat",
                  if (PHI_CONHECIDO) ", phi conhecido" else ", phi estimado")
sufixo  <- paste0(if (USAR_K_VERDADEIRO) "_k" else "_k_hat",
                  if (PHI_CONHECIDO) "_phi_conhecido" else "")
arq_rds <- paste0(file.path("output", "sim_kmnb_resultados"), sufixo, ".rds")

cat(sprintf(paste0("Configuração: L = %d | estimação com %s | descartar fronteira = %s",
                   " | phi em [%g, %g]\nSaídas: *%s.csv e %s\n"),
            L, rotulo, DESCARTAR_FRONTEIRA, PHI_LIM_INF, PHI_LIM, sufixo, arq_rds))

## ---------------------------------------------------------------------------
## 0. Carrega SOMENTE as funções de kmd_negbin.R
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
print(carregar_funcoes(file.path("R", "kmd_negbin.R")))

## Garante que a versão corrigida de kmd_negbin.R foi carregada
if (!any(grepl("rcond", deparse(fit_kmnb_fixed_k))) ||
    !any(grepl("rcond", deparse(fit_kmnb))))
  stop("kmd_negbin.R desatualizado: substitua pela versão corrigida.")

## ---------------------------------------------------------------------------
## 0b. Ajuste da k-MNB com phi FIXO (usado quando PHI_CONHECIDO = TRUE)
## ---------------------------------------------------------------------------
## Reaproveita loglik_theta(), score_theta() e hess_theta() de kmd_negbin.R,
## maximizando só em mu (omega continua em forma fechada).
fit_kmnb_fixed_k_phi <- function(y, k, phi, freq = table(y)) {
  n  <- length(y)
  nk <- sum(y == k)
  if (nk == n) return(NULL)                     # sem observações fora de k
  omega_hat <- (n - nk) / n
  ystar <- y[y != k]

  ll_mu <- function(lmu) {
    v <- loglik_theta(c(exp(lmu), phi), freq, k)
    if (is.finite(v)) v else -1e100
  }
  opt <- optimize(ll_mu, interval = c(log(1e-8), log(max(ystar) + 10) + 2),
                  maximum = TRUE)
  mu_hat <- exp(opt$maximum)

  ## Refinamento por Newton-Raphson em mu (escore e hessiana analíticos)
  for (it in 1:50) {
    U <- score_theta(c(mu_hat, phi), freq, k)[1]
    H <- hess_theta(c(mu_hat, phi), freq, k)[1, 1]
    if (!is.finite(U) || !is.finite(H) || H >= 0) break
    novo <- mu_hat - U / H
    if (!is.finite(novo) || novo <= 0) break
    l_novo <- loglik_theta(c(novo, phi), freq, k)
    if (!is.finite(l_novo) || l_novo < loglik_theta(c(mu_hat, phi), freq, k) - 1e-8) break
    if (abs(novo - mu_hat) < 1e-10) { mu_hat <- novo; break }
    mu_hat <- novo
  }

  l_omega <- (if (nk > 0) nk * log((1 - omega_hat) / omega_hat) else 0) +
             n * log(omega_hat)
  lp <- l_omega + loglik_theta(c(mu_hat, phi), freq, k)
  if (!is.finite(lp)) return(NULL)

  pk    <- dnb_b12(k, mu_hat, phi)
  p_hat <- omega_hat / (1 - pk)

  ## Medidas de evidência (Seção 3.1)
  J     <- as.numeric(names(freq))
  Pj    <- as.numeric(freq) / n
  pihat <- dkmnb(J, mu_hat, phi, omega_hat, k)
  Ed  <- sqrt(sum((Pj - pihat)^2))
  KL  <- sum(Pj * log(Pj / pihat))
  SKL <- KL + sum(ifelse(pihat > 0, pihat * log(pihat / Pj), 0))

  list(k = k, nk = nk, mu = mu_hat, phi = phi, omega = omega_hat, p = p_hat,
       logLik = lp, hess_mu = hess_theta(c(mu_hat, phi), freq, k)[1, 1],
       Ed = Ed, KL = KL, SKL = SKL)
}

## Perfil em k com phi fixo: k_hat = argmax_k l_p(k) (eq. 9)
fit_kmnb_phi <- function(y, phi, k_grid = sort(unique(y))) {
  y    <- as.integer(y)
  freq <- table(y)
  fits <- lapply(k_grid, function(k)
    tryCatch(fit_kmnb_fixed_k_phi(y, k, phi, freq), error = function(e) NULL))
  ok <- !vapply(fits, is.null, logical(1))
  if (!any(ok)) stop("nenhum valor de k pôde ser ajustado (phi fixo)")
  fits <- fits[ok]
  perfil <- data.frame(k      = sapply(fits, `[[`, "k"),
                       logLik = sapply(fits, `[[`, "logLik"),
                       Ed     = sapply(fits, `[[`, "Ed"),
                       KL     = sapply(fits, `[[`, "KL"),
                       SKL    = sapply(fits, `[[`, "SKL"))
  list(perfil = perfil, k_hat = perfil$k[which.max(perfil$logLik)])
}

## ---------------------------------------------------------------------------
## 1. Ajuste de uma amostra
## ---------------------------------------------------------------------------
## Ajusta a k-MNB para todos os k em D com fit_kmnb() (identificação de k) e
## estima (mu, phi, p) com k fixo em k_uso (verdadeiro ou k_hat).

## usar_k_verdadeiro não tem valor padrão: precisa ser informado explicitamente.
## phi_conhecido: NULL (phi estimado) ou o valor em que phi é fixado.
ajusta_amostra <- function(y, k_true, usar_k_verdadeiro, phi_conhecido = NULL,
                           phi_max = 1e6, phi_lim = 100, phi_lim_inf = 0.05) {
  stopifnot(is.logical(usar_k_verdadeiro), length(usar_k_verdadeiro) == 1)
  y    <- as.integer(y)
  n    <- length(y)
  freq <- table(y)
  phi_fixo <- !is.null(phi_conhecido)

  ## Identificação de k: ajusta todos os k em D (valores distintos observados)
  fit <- if (phi_fixo) fit_kmnb_phi(y, phi_conhecido) else
         suppressWarnings(fit_kmnb(y, plot = FALSE, phi_max = phi_max))
  ## k que minimiza cada medida (NA se a medida não for finita para nenhum k)
  k_min <- function(v) {
    v[!is.finite(v)] <- NA
    i <- which.min(v)
    if (length(i)) fit$perfil$k[i] else NA_real_
  }
  sel_k <- c(Ed = k_min(fit$perfil$Ed), KL = k_min(fit$perfil$KL),
             SKL = k_min(fit$perfil$SKL))

  ## k usado para estimar mu, phi e p (e para classificar a fronteira de phi_hat)
  k_uso <- if (usar_k_verdadeiro) k_true else fit$k_hat

  fk <- if (phi_fixo) fit_kmnb_fixed_k_phi(y, k_uso, phi_conhecido, freq) else
        suppressWarnings(fit_kmnb_fixed_k(y, k_uso, freq, phi_max))
  if (is.null(fk)) stop("ajuste degenerado para o k usado")
  nk <- fk$nk

  var_w <- if (nk > 0 && nk < n)
             1 / (nk / (1 - fk$omega)^2 + (n - nk) / fk$omega^2) else NA
  pk    <- dnb_b12(k_uso, fk$mu, fk$phi)
  dpk   <- pk * dlogpi(k_uso, fk$mu, fk$phi)[1, ]          # (d/dmu, d/dphi)
  grad_w <- 1 / (1 - pk)
  grad_t <- fk$omega * dpk / (1 - pk)^2

  if (phi_fixo) {
    ## Só mu é estimado: EP(mu) = 1/sqrt(J_mu,mu); delta em (omega, mu)
    var_mu  <- if (is.finite(fk$hess_mu) && fk$hess_mu < 0) -1 / fk$hess_mu else NA
    var_phi <- NA
    var_p   <- grad_w^2 * var_w + grad_t[1]^2 * var_mu
  } else {
    ## Variância de (mu, phi): inversa da informação observada 2 x 2
    J_tt <- -fk$hess
    V_t  <- matrix(NA_real_, 2, 2)
    if (all(is.finite(J_tt))) {
      ev <- eigen(J_tt, symmetric = TRUE, only.values = TRUE)$values
      ## Informação mal condicionada (típico de phi_hat na fronteira): EPs = NA
      if (all(ev > 0) && rcond(J_tt) > 1e-12)
        V_t <- tryCatch(solve(J_tt), error = function(e) matrix(NA_real_, 2, 2))
    }
    var_mu  <- V_t[1, 1]
    var_phi <- V_t[2, 2]
    ## Método delta para p = omega / (1 - pi_X(k; mu, phi)) — como em fit_kmnb()
    var_p   <- grad_w^2 * var_w + drop(t(grad_t) %*% V_t %*% grad_t)
  }

  ## unname(): with phi known, var_p inherits the name "mu" from grad_t
  ep <- c(ep_mu = unname(sqrt(var_mu)), ep_phi = unname(sqrt(var_phi)), ep_p = unname(sqrt(var_p)))
  ## Todos os EPs dos parâmetros estimados devem ser finitos (phi só se estimado)
  ep_ok <- all(is.finite(ep[if (phi_fixo) c("ep_mu", "ep_p") else names(ep)]))

  c(mu = unname(fk$mu), phi = unname(fk$phi), p = unname(fk$p),
    ep, ep_ok = as.numeric(ep_ok),
    k_Ed = sel_k[["Ed"]], k_KL = sel_k[["KL"]],
    k_SKL = sel_k[["SKL"]], k_lp = fit$k_hat, k_uso = k_uso,
    ## fronteira: +1 se phi_hat >= phi_lim (NB -> Poisson);
    ##            -1 se phi_hat <= phi_lim_inf (NB truncada -> série logarítmica)
    ##             0 caso contrário (sempre 0 com phi conhecido)
    fronteira = if (phi_fixo) 0 else
                if (fk$phi >= phi_lim) 1 else if (fk$phi <= phi_lim_inf) -1 else 0)
}

## ---------------------------------------------------------------------------
## 2. Um cenário: L réplicas
## ---------------------------------------------------------------------------
## Reposição completa: réplicas cujo ajuste falha, sem EP finito ou (se
## descartar_fronteira = TRUE) com phi_hat fora de [phi_lim_inf, phi_lim] são
## substituídas por uma nova amostra, até max_tent tentativas no total; os
## números de falhas, de réplicas sem EP e de fronteiras são registrados. Se não
## se obtêm L réplicas válidas, a execução PARA (nenhuma tabela com menos de L). Com phi_conhecido, phi é fixado no valor verdadeiro (phi).

roda_cenario <- function(n, k, mu, phi, p, L, usar_k_verdadeiro,
                         phi_conhecido = FALSE, nivel = 0.95, semente = NULL,
                         descartar_fronteira = TRUE,
                         phi_max = 1e6, phi_lim = 100, phi_lim_inf = 0.05,
                         max_tent = 20 * L, progresso = TRUE) {
  if (!is.null(semente)) set.seed(semente)
  z     <- qnorm(1 - (1 - nivel) / 2)
  nomes <- c("mu", "phi", "p", "ep_mu", "ep_phi", "ep_p", "ep_ok",
             "k_Ed", "k_KL", "k_SKL", "k_lp", "k_uso", "fronteira")
  res <- matrix(NA_real_, L, length(nomes), dimnames = list(NULL, nomes))

  l <- 0; tent <- 0; falhas <- 0; n_front_sup <- 0; n_front_inf <- 0; sem_ep <- 0
  motivos <- character(0)                       # mensagens de erro das falhas
  cols_k  <- c("k_Ed", "k_KL", "k_SKL", "k_lp")
  k_todas <- matrix(NA_real_, max_tent, 4, dimnames = list(NULL, cols_k))
  m <- 0                                        # amostras ajustadas (válidas + fronteira)
  if (progresso) pb <- txtProgressBar(0, L, style = 3)
  while (l < L && tent < max_tent) {
    tent <- tent + 1
    y <- rkmnb(n, mu = mu, phi = phi, k = k, p = p)
    r <- tryCatch(ajusta_amostra(y, k_true = k,
                                 usar_k_verdadeiro = usar_k_verdadeiro,
                                 phi_conhecido = if (phi_conhecido) phi else NULL,
                                 phi_max = phi_max, phi_lim = phi_lim,
                                 phi_lim_inf = phi_lim_inf),
                  error = function(e)
                    paste0(conditionMessage(e), " [em: ",
                           deparse(conditionCall(e))[1], "]"))
    if (is.character(r)) {
      falhas  <- falhas + 1
      motivos <- c(motivos, r)
      next
    }
    m <- m + 1
    k_todas[m, ] <- r[cols_k]                   # guarda antes de qualquer descarte
    if (r[["fronteira"]] != 0) {
      if (r[["fronteira"]] > 0) n_front_sup <- n_front_sup + 1
      else                      n_front_inf <- n_front_inf + 1
      if (descartar_fronteira) next
    }
    if (r[["ep_ok"]] != 1) {                    # informação observada singular
      sem_ep <- sem_ep + 1
      next
    }
    l <- l + 1
    res[l, ] <- r
    if (progresso) setTxtProgressBar(pb, l)
  }
  if (progresso) close(pb)
  if (n_front_sup + n_front_inf > 0)
    cat(sprintf("  Réplicas na fronteira: %d com phi_hat >= %g, %d com phi_hat <= %g.\n",
                n_front_sup, phi_lim, n_front_inf, phi_lim_inf))
  if (falhas > 0) {
    cat(sprintf("  %d falha(s). Motivos:\n", falhas))
    ## agrupa mensagens que diferem só em números (p.ex. o número de condição)
    print(sort(table(gsub("[0-9]+(\\.[0-9]+)?(e[-+]?[0-9]+)?", "#", motivos)), decreasing = TRUE))
  }
  if (sem_ep > 0)
    cat(sprintf("  Réplicas sem EP finito (substituídas): %d.\n", sem_ep))
  if (l < L)
    stop(sprintf(paste0("Cenário n=%d, k=%d, mu=%.1f: só %d réplicas válidas em %d ",
                        "tentativas. Aumente MAX_TENT_FATOR."), n, k, mu, l, tent))

  ## Medidas por parâmetro
  resume <- function(est, ep, verdadeiro) {
    li <- est - z * ep; ls <- est + z * ep
    cobre <- li <= verdadeiro & verdadeiro <= ls
    vies2 <- (mean(est) - verdadeiro)^2
    varr  <- mean((est - mean(est))^2)          # variância com divisor L
    stopifnot(!anyNA(cobre))                    # reposição completa: sem NA
    c(CP   = 100 * mean(cobre),
      B    = mean(abs(est - verdadeiro)),
      Vies = abs(mean(est) - verdadeiro),
      R    = (varr + vies2) / varr,               # MSE / Var
      n_ep_NA = sum(is.na(ep)))
  }
  taxa_acerto <- function(km) {
    acerto <- km == k
    acerto[is.na(acerto)] <- FALSE              # medida indefinida = escolha errada
    100 * colMeans(acerto)
  }
  fr       <- taxa_acerto(res[, cols_k, drop = FALSE])            # as L válidas
  fr_todas <- taxa_acerto(k_todas[seq_len(m), , drop = FALSE])    # diagnóstico

  ## Parâmetros avaliados: com phi conhecido, phi não é estimado (sai da tabela)
  pars  <- if (phi_conhecido) c("mu", "p") else c("mu", "phi", "p")
  verd  <- c(mu = mu, phi = phi, p = p)[pars]
  med   <- do.call(rbind, lapply(pars, function(a)
             resume(res[, a], res[, paste0("ep_", a)], verd[[a]])))
  so1   <- function(v) c(v, rep(NA, length(pars) - 1))   # valor só na 1ª linha

  tab <- data.frame(
    n = n, k = k, tipo = if (p < 1) "inflação" else "deflação",
    k_estimacao = if (usar_k_verdadeiro) "verdadeiro" else "k_hat",
    phi_estimacao = if (phi_conhecido) "conhecido" else "estimado",
    parametro  = pars,
    verdadeiro = unname(verd),
    med,
    fr_Ed  = so1(fr[["k_Ed"]]),
    fr_KL  = so1(fr[["k_KL"]]),
    fr_SKL = so1(fr[["k_SKL"]]),
    fr_lp  = so1(fr[["k_lp"]]),
    fr_Ed_todas  = so1(fr_todas[["k_Ed"]]),
    fr_KL_todas  = so1(fr_todas[["k_KL"]]),
    fr_SKL_todas = so1(fr_todas[["k_SKL"]]),
    fr_lp_todas  = so1(fr_todas[["k_lp"]]),
    n_ajustadas = m,                            # nº de amostras ajustadas (fr_*_todas)
    pct_k_uso_correto = 100 * mean(res[, "k_uso"] %in% k),  # 100 se k verdadeiro
    L_validas = l, falhas = falhas, sem_ep = sem_ep,
    front_sup = n_front_sup, front_inf = n_front_inf,
    tentativas = tent,
    row.names = NULL
  )
  list(resumo = tab, replicas = res, k_todas = k_todas[seq_len(m), , drop = FALSE],
       motivos = table(motivos))
}

## ---------------------------------------------------------------------------
## 3. Grade de cenários (Seção 4.1)
## ---------------------------------------------------------------------------
PHI <- 2.0
cen_inf <- expand.grid(mu = c(0.5, 2.0, 5.0), k = c(0, 2, 5), n = c(200, 500))
cen_inf$p <- 0.7
cen_def <- expand.grid(mu = c(0.5, 1.0, 1.5), k = c(0, 1), n = c(200, 500))
cen_def$p <- 1.2
cenarios <- rbind(cen_inf, cen_def)
cenarios$phi <- PHI
cenarios <- cenarios[, c("n", "k", "mu", "phi", "p")]
cenarios$id <- seq_len(nrow(cenarios))     # posição na grade completa (define a semente)
stopifnot(CENARIOS %in% c("deflacao", "inflacao", "ambos"))
if (CENARIOS == "deflacao") cenarios <- subset(cenarios, p > 1)
if (CENARIOS == "inflacao") cenarios <- subset(cenarios, p < 1)

## Checagem do espaço paramétrico (eq. 3): 0 <= p <= 1 / (1 - pi_X(k; mu, phi))
cenarios$p_max <- 1 / (1 - dnb_b12(cenarios$k, cenarios$mu, cenarios$phi))
stopifnot(all(cenarios$p <= cenarios$p_max))
cenarios

## ---------------------------------------------------------------------------
## 4. Execução
## ---------------------------------------------------------------------------
## (as escolhas — L, semente, USAR_K_VERDADEIRO, PHI_CONHECIDO, fronteiras — estão no bloco
##  CONFIGURAÇÃO, no início do arquivo)

config <- list(L = L, semente = semente, USAR_K_VERDADEIRO = USAR_K_VERDADEIRO,
               CENARIOS = CENARIOS, MAX_TENT_FATOR = MAX_TENT_FATOR,
               PHI_CONHECIDO = PHI_CONHECIDO,
               DESCARTAR_FRONTEIRA = DESCARTAR_FRONTEIRA, PHI_LIM = PHI_LIM,
               PHI_LIM_INF = PHI_LIM_INF, PHI_MAX = PHI_MAX)
resultados <- vector("list", nrow(cenarios))
t0 <- Sys.time()
for (i in seq_len(nrow(cenarios))) {
  cs <- cenarios[i, ]
  cat(sprintf("\n[%2d/%d] n = %d, k = %d, mu = %.1f, phi = %.1f, p = %.1f\n",
              i, nrow(cenarios), cs$n, cs$k, cs$mu, cs$phi, cs$p))
  resultados[[i]] <- roda_cenario(n = cs$n, k = cs$k, mu = cs$mu, phi = cs$phi,
                                  p = cs$p, L = L,
                                  usar_k_verdadeiro = USAR_K_VERDADEIRO,
                                  phi_conhecido = PHI_CONHECIDO,
                                  semente = semente + cs$id,   # = semente + i da grade completa
                                  descartar_fronteira = DESCARTAR_FRONTEIRA,
                                  phi_max = PHI_MAX, phi_lim = PHI_LIM,
                                  phi_lim_inf = PHI_LIM_INF,
                                  max_tent = MAX_TENT_FATOR * L)
  saveRDS(list(config = config, cenarios = cenarios, resultados = resultados),
          arq_rds)                                                  # salva parcial
}
print(Sys.time() - t0)

## ---------------------------------------------------------------------------
## 5. Tabelas no formato das Tabelas 1 (deflação) e 2 (inflação) do artigo
## ---------------------------------------------------------------------------
resumo <- do.call(rbind, lapply(resultados, `[[`, "resumo"))

npar <- if (PHI_CONHECIDO) 2 else 3           # linhas por cenário (mu, [phi], p)
formata <- function(tab) {
  out <- tab[order(tab$n, tab$k, rep(seq_len(nrow(tab) / npar), each = npar)),
             c("n", "k", "parametro", "verdadeiro", "CP", "B", "Vies", "R",
               "fr_Ed", "fr_KL", "fr_SKL", "fr_lp")]
  num <- c("CP", "B", "Vies", "R", "fr_Ed", "fr_KL", "fr_SKL", "fr_lp")
  out[num] <- lapply(out[num], round, 2)
  rownames(out) <- NULL
  out
}

tab1_deflacao <- if (any(resumo$tipo == "deflação")) formata(subset(resumo, tipo == "deflação")) else NULL
tab2_inflacao <- if (any(resumo$tipo == "inflação")) formata(subset(resumo, tipo == "inflação")) else NULL

if (!is.null(tab1_deflacao)) {
  cat(sprintf("\nTabela 1 — k-deflated negative binomial (%s)\n", rotulo))
  print(tab1_deflacao, na.print = "-")
}
if (!is.null(tab2_inflacao)) {
  cat(sprintf("\nTabela 2 — k-inflated negative binomial (%s)\n", rotulo))
  print(tab2_inflacao, na.print = "-")
}

## Diagnóstico: réplicas sem EP, ajustes que falharam e phi_hat na fronteira
print(subset(resumo, parametro == "mu",
             select = c(n, k, tipo, verdadeiro, k_estimacao, pct_k_uso_correto,
                        L_validas, tentativas, falhas, sem_ep, front_sup, front_inf)))
stopifnot(all(resumo$L_validas == L), all(resumo$n_ep_NA == 0))   # reposição completa

## Taxa de descarte por fronteira e efeito do descarte sobre fr
## (fr_*: as L réplicas válidas — vão para a tabela; fr_*_todas: todas as ajustadas)
diag_fr <- subset(resumo, parametro == "mu",
                  select = c(n, k, tipo, verdadeiro, tentativas, n_ajustadas, falhas,
                             sem_ep, front_sup, front_inf,
                             fr_Ed, fr_Ed_todas, fr_KL, fr_KL_todas,
                             fr_SKL, fr_SKL_todas, fr_lp, fr_lp_todas))
## % de amostras geradas que foram substituídas (por qualquer motivo)
diag_fr$pct_substituidas <- 100 * (diag_fr$tentativas - L) / diag_fr$tentativas
names(diag_fr)[names(diag_fr) == "verdadeiro"] <- "mu"
num <- sapply(diag_fr, is.numeric)
diag_fr[num] <- lapply(diag_fr[num], round, 2)
rownames(diag_fr) <- NULL
print(diag_fr)
write.csv2(diag_fr, paste0(file.path("output", "sim_kmnb_diagnostico"), sufixo, ".csv"),
           row.names = FALSE, na = "-")

## Arquivos (write.csv2: separador ";" e vírgula decimal, para o Excel em pt-BR)
if (!is.null(tab1_deflacao))
  write.csv2(tab1_deflacao, paste0(file.path("output", "sim_kmnb_tabela1_deflacao"), sufixo, ".csv"),
             row.names = FALSE, na = "-")
if (!is.null(tab2_inflacao))
  write.csv2(tab2_inflacao, paste0(file.path("output", "sim_kmnb_tabela2_inflacao"), sufixo, ".csv"),
             row.names = FALSE, na = "-")
saveRDS(list(config = config, cenarios = cenarios, resultados = resultados,
             resumo = resumo), arq_rds)


