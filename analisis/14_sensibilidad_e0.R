# Sensibilidad de la demanda a la evasión de referencia e0 (director, 3 nov 2026), sin reajustar.
# La verosimilitud depende de (e, psi) solo por rho = psi / (1 - e), y la previa de nivel va sobre m
# (anexo B, cresta entre evasión y registro). Con psi ~ Beta(2, 1), la posterior de e dado lo demás es
# Beta(a_e, b_e + 2) truncada en 1 - 1/rho, y m, rho y p no dependen de e0. Cambiar e0 solo cambia la
# previa de e, y mu = m / (1 - e) escala todas las filas de lambda por el mismo factor. Aquí:
#  1. se reponderan las extracciones del 09 por el cociente de previas (PSIS, con su k de Pareto), y
#  2. se comprueba con la condicional exacta: e nueva de Beta(a_e, b_e + 2) truncada, con las m del 09.
# Las dos deben coincidir. La asignación sí hay que repetirla por nivel, porque la capacidad no es
# lineal en lambda. Guarda od_am_v<variante>_sensibilidad_e0.csv. Requiere 09.

source('analisis/00_configuracion.R')

variante <- get0('variante', ifnotfound = 2L)
niveles  <- c(0.14, 0.16, 0.18, 0.20, 0.22)
e.ref    <- 0.18; e.sd <- 0.03   # los del 09
set.seed(20261105)

forma <- function(e0) { k <- e0 * (1 - e0) / e.sd^2 - 1; c(a = e0 * k, b = (1 - e0) * k) }

archivos <- list.files(file.path(dir.resultados, 'cadenas', sprintf('real_v%d', variante)), 'csv$', full.names = TRUE)
d <- as.data.table(posterior::as_draws_df(
  cmdstanr::read_cmdstan_csv(archivos, variables = c('e', 'kappa', 'mu'))$post_warmup_draws))
M <- as.matrix(d[, grep('^mu\\[', names(d)), with = FALSE])
m.tot <- rowSums(M) * (1 - d$e)            # entradas pagas medias totales, sum_i m_i
rho   <- d$kappa / (1 - d$e)
cat(sprintf('Correlación posterior entre e y sum m: %.3f; entre e y rho: %.3f\n', cor(d$e, m.tot), cor(d$e, rho)))

cuantiles <- function(x, w = NULL) {
  if (is.null(w)) return(c(media = mean(x), q05 = quantile(x, .05, names = FALSE), q95 = quantile(x, .95, names = FALSE)))
  o <- order(x); cw <- cumsum(w[o]) / sum(w)
  c(media = sum(w * x) / sum(w), q05 = x[o][which(cw >= .05)[1]], q95 = x[o][which(cw >= .95)[1]])
}

p.ref <- forma(e.ref)
tabla <- rbindlist(lapply(niveles, function(e0) {
  p <- forma(e0)
  # 1. Reponderación
  logw <- dbeta(d$e, p['a'], p['b'], log = TRUE) - dbeta(d$e, p.ref['a'], p.ref['b'], log = TRUE)
  if (e0 == e.ref) ps <- list(diagnostics = list(pareto_k = NA_real_, n_eff = length(logw)))
  else ps <- loo::psis(logw, r_eff = 1)
  w <- if (e0 == e.ref) rep(1 / length(logw), length(logw)) else as.numeric(weights(ps, log = FALSE, normalize = TRUE))
  e.w <- cuantiles(d$e, w); tot.w <- cuantiles(m.tot / (1 - d$e), w)
  # 2. Condicional exacta, truncada en 1 - 1/rho
  li <- pmax(0, 1 - 1 / rho)
  u  <- runif(length(li), pbeta(li, p['a'], p['b'] + 2), 1)
  e.n <- qbeta(u, p['a'], p['b'] + 2)
  e.c <- cuantiles(e.n); tot.c <- cuantiles(m.tot / (1 - e.n))
  data.table(e0 = e0, k_pareto = ps$diagnostics$pareto_k, ess_psis = round(ps$diagnostics$n_eff),
             e_media = e.w[['media']], e_q05 = e.w[['q05']], e_q95 = e.w[['q95']],
             viajes_media = tot.w[['media']], viajes_q05 = tot.w[['q05']], viajes_q95 = tot.w[['q95']],
             e_media_exacta = e.c[['media']], viajes_media_exacta = tot.c[['media']],
             viajes_q05_exacta = tot.c[['q05']], viajes_q95_exacta = tot.c[['q95']])
}))
tabla[, cambio_viajes := viajes_media_exacta / tabla[e0 == e.ref, viajes_media_exacta] - 1]
print(tabla, digits = 4)
fwrite(tabla, file.path(dir.resultados, sprintf('od_am_v%d_sensibilidad_e0.csv', variante)))
