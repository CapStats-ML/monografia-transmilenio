# Sensibilidad al retardo tau y a la ventana de salidas, sin reajustar el modelo (revisión del
# director, 14 nov 2026; tabla B.3). tau y la ventana solo entran en el bloque de las salidas: en el
# núcleo F_ij y, si se mueve la ventana, en los conteos X. Por eso la posterior con otro valor es
#   pi_nuevo(theta) ∝ pi(theta) * L_X,nuevo(theta) / L_X(theta),
# y se aproxima re-pesando las extracciones del ajuste con muestreo de importancia suavizado de Pareto
# (PSIS; Vehtari et al., 2024). Si el k de Pareto es < 0,7 la aproximación es confiable; si no, el
# cambio mueve demasiado la posterior y habría que reajustar.
# Escenarios: tau = 0 y 10 minutos (base 5) con la ventana fija, y ventana de salidas corrida -15 y
# +15 minutos (base 6:15-9:15) con tau = 5. Variante b, penalidad de 10 minutos.
# Guarda sensibilidad_retardo.csv (diagnósticos y parámetros) y sensibilidad_retardo_orden.csv.
# Requiere 03, 07, 09, 17 y 18.

source('analisis/00_configuracion.R')
Rcpp::sourceCpp('analisis/estrategias.cpp')
library(loo)
set.seed(20261116)

ins  <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
base <- readRDS(file.path(dir.resultados, 'asignacion_base.rds'))
red  <- readRDS(file.path(dir.resultados, 'red_estados.rds'))
est <- ins$estaciones; n <- nrow(est); red.est <- est$estacion
anomalia <- 0.2   # como en el 07

# Insumos con otro tau u otra ventana (misma construcción que el 07) -------------------------------

cuartos <- fread(file.path(dir.resultados, 'demanda_dia_cuarto.csv'), colClasses = list(character = 'estacion'))
perfil <- dcast(cuartos[cuarto >= ins$entrada[1] & cuarto < ins$entrada[2], .(v = mean(entradas)), by = .(estacion, cuarto)],
                estacion ~ cuarto, value.var = 'v', fill = 0)
q <- as.numeric(names(perfil)[-1]) + 7.5
Wq <- as.matrix(perfil[match(red.est, estacion), -1]); Wq <- Wq / rowSums(Wq)
nucleo <- function(espera, salida) {
  F <- matrix(0, n, n)
  for (k in seq_along(q)) F <- F + Wq[, k] * ((q[k] + ins$c.min + espera) >= salida[1] & (q[k] + ins$c.min + espera) < salida[2])
  diag(F) <- 0; F
}
salidas <- function(salida) {
  m <- dcast(cuartos[cuarto >= salida[1] & cuarto < salida[2], .(v = sum(salidas)), by = .(fecha, estacion)],
             fecha ~ estacion, value.var = 'v', fill = 0)
  M <- as.matrix(m[, ..red.est]); rownames(M) <- as.character(m$fecha)
  ref <- apply(M, 2, function(v) median(v[v > 0]))
  M[sweep(M, 2, anomalia * ref, '<')] <- NA
  M[rownames(ins$X), ]   # mismos días que el ajuste
}
F0 <- nucleo(ins$espera, ins$salida)
cat(sprintf('Control: F reconstruido frente al del 07, diferencia máxima %.2e\n', max(abs(F0 - ins$F))))
stopifnot(max(abs(F0 - ins$F)) < 1e-8)
escenarios <- list(
  'tau = 0'          = list(F = nucleo(0, ins$salida),  X = ins$X),
  'tau = 10'         = list(F = nucleo(10, ins$salida), X = ins$X),
  'ventana - 15 min' = list(F = nucleo(ins$espera, ins$salida - 15), X = salidas(ins$salida - 15)),
  'ventana + 15 min' = list(F = nucleo(ins$espera, ins$salida + 15), X = salidas(ins$salida + 15)))
for (s in names(escenarios)) cat(sprintf('%s: F medio %.3f (base %.3f); salidas por día %.0f (base %.0f)\n', s,
  mean(escenarios[[s]]$F[row(F0) != col(F0)]), mean(F0[row(F0) != col(F0)]),
  mean(rowSums(escenarios[[s]]$X, na.rm = TRUE)), mean(rowSums(ins$X, na.rm = TRUE))))

# Cambio de costo de cada código (como en el 23) --------------------------------------------------

prm <- red$parametros; a <- base$aristas; V <- red$vertices$nombre
O <- match(paste0('O:', red.est), V) - 1L; Dd <- match(paste0('D:', red.est), V) - 1L
codigos <- sort(unique(a$codigo))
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

# Extracciones: verosimilitud de las salidas y horas-pasajero por extracción -----------------------

zonas <- factor(est$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g.log <- log(ins$c.min); diag(g.log) <- 0; h <- ins$c.min / 60; diag(h) <- 0
idz <- outer(zona, zona, function(a, b) (a - 1) * Z + b)
arch <- list.files(file.path(dir.resultados, 'cadenas', 'real_v2'), 'csv$', full.names = TRUE)
d <- unclass(posterior::as_draws_matrix(cmdstanr::read_cmdstan_csv(arch,
       variables = c('beta', 'a_imp', 'b_imp', 'mu', 'epsz', 'kappa', 'dia', 'phi_X', 'e'))$post_warmup_draws))
d <- d[seq(1, nrow(d), by = 4), ]   # 4.000 extracciones, 1.000 por cadena
R <- nrow(d); D <- nrow(ins$X)
cb <- function(v, k) grep(sprintf('^%s\\[', v), colnames(d))[seq_len(k)]
ib <- cb('beta', n); imu <- cb('mu', n); iz <- cb('epsz', Z * Z); idia <- cb('dia', D)

obs <- function(X) { o <- which(!is.na(X), arr.ind = TRUE); list(d = o[, 1], j = o[, 2], x = X[o]) }
oX <- c(list(base = obs(ins$X)), lapply(escenarios, function(e) obs(e$X)))
Fs <- c(list(base = F0), lapply(escenarios, `[[`, 'F'))
ll <- matrix(NA_real_, R, length(Fs), dimnames = list(NULL, names(Fs)))
H <- matrix(NA_real_, R, length(codigos), dimnames = list(NULL, codigos))
t0 <- Sys.time()
for (r in seq_len(R)) {
  eta <- matrix(d[r, ib], n, n, byrow = TRUE) + d[r, 'a_imp'] * g.log - d[r, 'b_imp'] * h + matrix(d[r, iz][idz], n, n)
  diag(eta) <- -50
  E <- exp(eta - apply(eta, 1, max)); P <- E / rowSums(E)
  mu <- d[r, imu]; dia <- d[r, idia]
  for (s in names(Fs)) {
    esp <- as.vector(crossprod(P * Fs[[s]], mu))   # sum_i mu_i p_ij F_ij
    o <- oX[[s]]
    ll[r, s] <- sum(dnbinom(o$x, size = d[r, 'phi_X'], mu = d[r, 'kappa'] * esp[o$j] * dia[o$d], log = TRUE))
  }
  H[r, ] <- crossprod(DG, as.vector(mu * P * base$fraccion.punta)) / 60
}
cat(sprintf('%d extracciones: %.1f min\n', R, as.numeric(difftime(Sys.time(), t0, units = 'mins'))))

# PSIS y resúmenes re-pesados ----------------------------------------------------------------------

cadena <- rep(1:4, each = R / 4)
wq <- function(x, w, p) { o <- order(x); x[o][which(cumsum(w[o]) >= p)[1]] }
resumen <- function(x, w) c(media = sum(w * x), q05 = wq(x, w, .05), q95 = wq(x, w, .95))
param <- cbind(a = d[, 'a_imp'], b = d[, 'b_imp'], pico = 60 * d[, 'a_imp'] / d[, 'b_imp'],
               psi = d[, 'kappa'], rho = d[, 'kappa'] / (1 - d[, 'e']), total = rowSums(d[, imu]))
rango <- t(apply(-H, 1, rank, ties.method = 'min'))
top.base <- names(sort(-colMeans(H)))[1:11]
filas <- list(); orden <- list()
for (s in c('base', names(escenarios))) {
  if (s == 'base') { w <- rep(1 / R, R); k <- NA; ess <- R } else {
    ps <- psis(ll[, s] - ll[, 'base'], r_eff = NA)
    w <- as.vector(weights(ps, log = FALSE, normalize = TRUE)); k <- pareto_k_values(ps); ess <- 1 / sum(w^2)
  }
  filas[[s]] <- data.table(escenario = s, k_pareto = k, ess = ess,
                           t(unlist(lapply(colnames(param), function(v) setNames(resumen(param[, v], w), paste(v, c('media', 'q05', 'q95'), sep = '_'))))))
  hm <- colSums(w * H)
  orden[[s]] <- data.table(escenario = s, codigo = codigos, horas_media = hm,
                           horas_q05 = apply(H, 2, wq, w = w, p = .05), horas_q95 = apply(H, 2, wq, w = w, p = .95),
                           prob_top10 = colSums(w * (rango <= 10)))
}
res <- rbindlist(filas); ord <- rbindlist(orden)
fwrite(res, file.path(dir.resultados, 'sensibilidad_retardo.csv'))
fwrite(ord, file.path(dir.resultados, 'sensibilidad_retardo_orden.csv'))

cat('\nDiagnóstico de PSIS y parámetros re-pesados (k < 0,7: confiable)\n')
print(res[, .(escenario, k_pareto, ess, a_media, b_media, pico_media, psi_media, rho_media, total_media)], digits = 4)
ref <- ord[escenario == 'base']
cat('\nOrden por horas-pasajero frente a la base\n')
print(ord[, .(spearman = cor(horas_media, ref$horas_media[match(codigo, ref$codigo)], method = 'spearman'),
              top10_comunes = length(intersect(codigo[order(-horas_media)][1:10], ref$codigo[order(-ref$horas_media)][1:10])),
              cambio_medio_horas = mean(horas_media / ref$horas_media[match(codigo, ref$codigo)] - 1)), by = escenario], digits = 3)
cat('\nProbabilidad top 10 de los once primeros de la base\n')
print(dcast(ord[codigo %in% top.base], codigo ~ escenario, value.var = 'prob_top10')[match(top.base, codigo)], digits = 2)
