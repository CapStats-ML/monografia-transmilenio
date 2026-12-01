# Compara los reajustes del 25 (tau = 0 y 10; ventana de salidas corrida -15 y +15 minutos) con el
# ajuste base del 09 (variante b): convergencia, parámetros escalares, total de viajes, matriz p y
# contrafactuales (horas-pasajero por código con 400 extracciones, penalidad de 10 minutos, como el 19).
# Guarda sensibilidad_retardo_reajuste.csv y sensibilidad_retardo_reajuste_orden.csv.
# Requiere 09, 17, 18 y 25.

source('analisis/00_configuracion.R')
Rcpp::sourceCpp('analisis/estrategias.cpp')

R <- 400
ins  <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
base <- readRDS(file.path(dir.resultados, 'asignacion_base.rds'))
red  <- readRDS(file.path(dir.resultados, 'red_estados.rds'))
est <- ins$estaciones; n <- nrow(est)
prm <- red$parametros; a <- base$aristas; V <- red$vertices$nombre
O <- match(paste0('O:', est$estacion), V) - 1L; Dd <- match(paste0('D:', est$estacion), V) - 1L
codigos <- sort(unique(a$codigo))

# Cambio de costo de cada código (no depende de la matriz) -----------------------------------------
costos <- function(activa) {
  b <- a[activa]; costo <- b$tiempo + fifelse(b$tipo == 'transbordo', 10, 0)
  G <- matrix(NA_real_, n, n)
  for (j in seq_len(n)) G[, j] <- sf_destino(b$i0, b$j0, costo, b$frec, b$tiempo * (b$tipo == 'recorrido'),
                                             b$tipo == 'transbordo', length(V), prm$beta.espera * prm$eta,
                                             prm$eta, Dd[j], O, FALSE)$costo
  diag(G) <- NA; G[!is.finite(G)] <- NA; as.vector(G)
}
g0 <- costos(rep(TRUE, nrow(a)))
DG <- sapply(codigos, function(k) { g1 <- costos(is.na(a$codigo) | a$codigo != k); fifelse(!is.na(g0) & !is.na(g1), g1 - g0, 0) })

zonas <- factor(est$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g.log <- log(ins$c.min); diag(g.log) <- 0; h <- ins$c.min / 60; diag(h) <- 0
idz <- outer(zona, zona, function(a, b) (a - 1) * Z + b)
escalares <- c('a_imp', 'b_imp', 'sigma_beta', 'sigma_z[1]', 'e', 'kappa', 'alpha_enc', 'alpha_mod', 'sigma_dia', 'phi_N', 'phi_X')

analizar <- function(carpeta, nombre) {
  arch <- list.files(file.path(dir.resultados, 'cadenas', carpeta), 'csv$', full.names = TRUE)
  stopifnot(length(arch) == 4)
  lee <- cmdstanr::read_cmdstan_csv(arch, variables = c(escalares, 'beta', 'mu', 'epsz'))
  dr <- lee$post_warmup_draws
  conv <- posterior::summarise_draws(posterior::subset_draws(dr, variable = escalares), 'mean', 'rhat', 'ess_bulk', 'ess_tail')
  diag <- lee$post_warmup_sampler_diagnostics
  div <- sum(posterior::extract_variable_matrix(diag, 'divergent__'))
  d <- unclass(posterior::as_draws_matrix(dr))
  tot <- rowSums(d[, grep('^mu\\[', colnames(d))])
  par <- data.table(escenario = nombre, divergencias = div, rhat_max = max(conv$rhat), ess_min = min(conv$ess_bulk, conv$ess_tail),
                    a = mean(d[, 'a_imp']), b = mean(d[, 'b_imp']), pico = mean(60 * d[, 'a_imp'] / d[, 'b_imp']),
                    psi = mean(d[, 'kappa']), rho = mean(d[, 'kappa'] / (1 - d[, 'e'])),
                    alpha_E = mean(d[, 'alpha_enc']), alpha_M = mean(d[, 'alpha_mod']),
                    total = mean(tot), total_q05 = quantile(tot, .05), total_q95 = quantile(tot, .95))
  d <- d[round(seq(1, nrow(d), length.out = R)), ]
  ib <- grep('^beta\\[', colnames(d)); imu <- grep('^mu\\[', colnames(d)); iz <- grep('^epsz\\[', colnames(d))
  Pm <- matrix(0, n, n); H <- matrix(NA_real_, R, length(codigos), dimnames = list(NULL, codigos))
  for (r in seq_len(R)) {
    eta <- matrix(d[r, ib], n, n, byrow = TRUE) + d[r, 'a_imp'] * g.log - d[r, 'b_imp'] * h + matrix(d[r, iz][idz], n, n)
    diag(eta) <- -50
    E <- exp(eta - apply(eta, 1, max)); P <- E / rowSums(E); Pm <- Pm + P / R
    H[r, ] <- crossprod(DG, as.vector(d[r, imu] * P * base$fraccion.punta)) / 60
  }
  rango <- t(apply(-H, 1, rank, ties.method = 'min'))
  ord <- data.table(escenario = nombre, codigo = codigos, horas_media = colMeans(H),
                    horas_q05 = apply(H, 2, quantile, .05), horas_q95 = apply(H, 2, quantile, .95),
                    prob_top10 = colMeans(rango <= 10))
  list(par = par, ord = ord, P = Pm)
}

carpetas <- c(base = 'real_v2', 'tau = 0' = 'sens_tau0', 'tau = 10' = 'sens_tau10',
              'ventana - 15 min' = 'sens_ventana_menos15', 'ventana + 15 min' = 'sens_ventana_mas15')
carpetas <- carpetas[file.exists(file.path(dir.resultados, 'cadenas', carpetas))]
res <- lapply(names(carpetas), function(s) analizar(carpetas[[s]], s)); names(res) <- names(carpetas)

par <- rbindlist(lapply(res, `[[`, 'par'))
P0 <- res$base$P
par[, vt_p_media := sapply(res, function(x) mean(rowSums(abs(x$P - P0)) / 2))]   # variación total media de p frente a la base
ord <- rbindlist(lapply(res, `[[`, 'ord'))
ref <- ord[escenario == 'base']
comp <- ord[, .(spearman = cor(horas_media, ref$horas_media[match(codigo, ref$codigo)], method = 'spearman'),
                top10_comunes = length(intersect(codigo[order(-horas_media)][1:10], ref$codigo[order(-ref$horas_media)][1:10])),
                cambio_medio_horas = mean(horas_media / ref$horas_media[match(codigo, ref$codigo)] - 1)), by = escenario]
par <- merge(par, comp, by = 'escenario', sort = FALSE)
fwrite(par, file.path(dir.resultados, 'sensibilidad_retardo_reajuste.csv'))
fwrite(ord, file.path(dir.resultados, 'sensibilidad_retardo_reajuste_orden.csv'))

print(par, digits = 4)
top.base <- ref$codigo[order(-ref$horas_media)][1:11]
cat('\nProbabilidad top 10 de los once primeros de la base\n')
print(dcast(ord[codigo %in% top.base], codigo ~ escenario, value.var = 'prob_top10')[match(top.base, codigo)], digits = 2)
cat('\nHoras-pasajero (media) de los once primeros\n')
print(dcast(ord[codigo %in% top.base], codigo ~ escenario, value.var = 'horas_media')[match(top.base, codigo)], digits = 4)
