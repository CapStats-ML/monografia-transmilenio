# Contrafactuales: eliminación de cada código comercial, punta AM (cap. 5, §5.4-5.5; plan del 5 nov,
# D). Cesar decidió (5 nov) el código comercial como unidad: se quitan todas las capas (route_id) del
# código, con sus dos sentidos y variantes. Sin congestión, los costos esperados g de cada escenario no
# dependen de lambda; las medidas son lineales en lambda y salen para las 400 extracciones de la
# posterior con productos de matrices:
#  - horas-pasajero adicionales en la punta de 6:00 a 8:00, sum lambda (g' - g), en los pares que
#    siguen con camino;
#  - pasajeros sin servicio: pares que se quedan sin camino o cuyo costo sube más de 30 minutos;
#  - transbordos adicionales;
#  - capacidad (solo variante b y penalidad base): tramos entre estaciones con utilización mayor que 1
#    y pasajeros por hora por encima de la capacidad, frente a la red base. La utilización se lee de
#    forma relativa: la asignación da del 70 al 82 % de la carga del FOV (18).
# Repeticiones: variante (a), y penalidades de 5 y 20 minutos. Con e0 todas las medidas, salvo la
# capacidad, se multiplican por el mismo factor (cap. 6, sensibilidad a e0), así que el orden no cambia.
# Guarda contrafactuales.csv (por código y escenario: media e IC 90 %) y contrafactuales_orden.csv
# (correlación del orden entre escenarios). Requiere 09 (las dos variantes), 17 y 18.

source('analisis/00_configuracion.R')
Rcpp::sourceCpp('analisis/estrategias.cpp')
library(Matrix)

umbral <- 30                    # minutos de aumento del costo a partir de los cuales el viaje se cuenta sin servicio
penalidades <- c(5, 10, 20)
R <- 400
set.seed(20261108)

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
base <- readRDS(file.path(dir.resultados, 'asignacion_base.rds'))
red  <- readRDS(file.path(dir.resultados, 'red_estados.rds'))
prm <- red$parametros
est <- ins$estaciones; n <- nrow(est)
a <- base$aristas; V <- red$vertices$nombre
O <- match(paste0('O:', est$estacion), V) - 1L
D <- match(paste0('D:', est$estacion), V) - 1L
codigos <- sort(unique(a$codigo))

asignar <- function(activa, penalidad, cargar = FALSE) {
  b <- a[activa]; idx <- which(activa)
  costo <- b$tiempo + fifelse(b$tipo == 'transbordo', penalidad, 0)
  G <- Tr <- matrix(NA_real_, n, n); trip <- list()
  for (j in seq_len(n)) {
    r <- sf_destino(b$i0, b$j0, costo, b$frec, b$tiempo * (b$tipo == 'recorrido'), b$tipo == 'transbordo',
                    length(V), prm$beta.espera * prm$eta, prm$eta, D[j], O, cargar)
    G[, j] <- r$costo; Tr[, j] <- r$transbordos
    if (cargar && length(r$arista)) trip[[j]] <- data.table(arista = idx[r$arista], par = (j - 1) * n + r$origen, prob = r$prob)
  }
  diag(G) <- NA; G[!is.finite(G)] <- NA; Tr[is.na(G)] <- NA
  out <- list(costo = as.vector(G), transbordos = as.vector(Tr))
  if (cargar) { t <- rbindlist(trip); out$uso <- sparseMatrix(i = t$arista, j = t$par, x = t$prob, dims = c(nrow(a), n * n)) }
  out
}

# Extracciones de lambda, por hora de punta (como en el 09 y el 18) --------------------------------

zonas <- factor(est$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g.log <- log(ins$c.min); diag(g.log) <- 0
h <- ins$c.min / 60; diag(h) <- 0
extracciones <- function(variante) {
  arch <- list.files(file.path(dir.resultados, 'cadenas', sprintf('real_v%d', variante)), 'csv$', full.names = TRUE)
  vars <- c('beta', 'a_imp', 'b_imp', 'mu', if (variante >= 2) 'epsz')
  d <- posterior::as_draws_matrix(cmdstanr::read_cmdstan_csv(arch, variables = vars)$post_warmup_draws)
  d <- d[round(seq(1, nrow(d), length.out = R)), ]
  ex <- function(r, v, k) as.numeric(d[r, sprintf('%s[%d]', v, seq_len(k))])
  vapply(seq_len(R), function(r) {
    eta <- matrix(ex(r, 'beta', n), n, n, byrow = TRUE) + as.numeric(d[r, 'a_imp']) * g.log - as.numeric(d[r, 'b_imp']) * h
    if (variante >= 2) eta <- eta + matrix(ex(r, 'epsz', Z * Z)[outer(zona, zona, function(a, b) (a - 1) * Z + b)], n, n)
    diag(eta) <- -50
    E <- exp(eta - apply(eta, 1, max)); P <- E / rowSums(E)
    as.vector(ex(r, 'mu', n) * P * base$fraccion.punta)   # viajes de 6:00 a 8:00 (dos horas)
  }, numeric(n * n))
}
L <- list(b = extracciones(2), a = extracciones(1))   # n^2 x R

# Capacidad por tramo entre estaciones ------------------------------------------------------------

rec <- which(a$tipo == 'recorrido')
ab <- a[tipo == 'abordaje', .(hacia, frecuencia)]
tramo <- a[rec, .(arista = rec, codigo, tramo = paste(sub('^R:[^:]+:', '', desde), sub('^R:[^:]+:', '', hacia)),
                  cap.h = 60 * ab$frecuencia[match(desde, ab$hacia)] * base$capacidad[tipo.veh])]
utilizacion <- function(uso, activa) {   # por extracción: tramos con u > 1 y pasajeros por hora sobre la capacidad
  F <- as.matrix(uso[rec, ] %*% L$b) / 2   # pasajeros por hora por arista de recorrido
  t <- tramo[activa[rec]]
  Fg <- rowsum(F[activa[rec], , drop = FALSE], t$tramo)
  kap <- as.numeric(tapply(t$cap.h, t$tramo, sum)[rownames(Fg)])
  list(sobre = colSums(Fg > kap), exceso = colSums(pmax(Fg - kap, 0)), umax = apply(Fg / kap, 2, max))
}

# Escenarios ------------------------------------------------------------------------------------

resumir <- function(x) c(media = mean(x), q05 = quantile(x, .05, names = FALSE), q95 = quantile(x, .95, names = FALSE))
medidas <- function(g0, g1, lam) {
  sigue <- !is.na(g0) & !is.na(g1)
  pierde <- !is.na(g0) & (is.na(g1) | (g1 - g0 > umbral))
  list(horas = colSums(lam * fifelse(sigue, g1 - g0, 0)) / 60,
       sin.servicio = colSums(lam * pierde))
}
filas <- list(); H <- list()   # H: horas-pasajero por extracción, variante b y penalidad base
for (pe in penalidades) {
  t0 <- Sys.time()
  b0 <- asignar(rep(TRUE, nrow(a)), pe, cargar = pe == 10)
  if (pe == 10) cap0 <- utilizacion(b0$uso, rep(TRUE, nrow(a)))
  for (k in codigos) {
    activa <- is.na(a$codigo) | a$codigo != k
    b1 <- asignar(activa, pe, cargar = pe == 10)
    for (v in if (pe == 10) c('b', 'a') else 'b') {
      lam <- L[[v]]
      m <- medidas(b0$costo, b1$costo, lam)
      sigue <- !is.na(b0$costo) & !is.na(b1$costo)
      dtr <- colSums(lam * fifelse(sigue, b1$transbordos - b0$transbordos, 0))
      fila <- data.table(codigo = k, variante = v, penalidad = pe,
                         t(setNames(resumir(m$horas), paste0('horas_', c('media', 'q05', 'q95')))),
                         t(setNames(resumir(m$sin.servicio), paste0('sin_servicio_', c('media', 'q05', 'q95')))),
                         t(setNames(resumir(dtr), paste0('transbordos_', c('media', 'q05', 'q95')))),
                         pares_sin_camino = sum(!is.na(b0$costo) & is.na(b1$costo)))
      if (pe == 10 && v == 'b') {
        H[[k]] <- m$horas
        c1 <- utilizacion(b1$uso, activa)
        fila[, `:=`(sobre_capacidad_media = mean(c1$sobre - cap0$sobre), exceso_media = mean(c1$exceso - cap0$exceso),
                    exceso_q05 = quantile(c1$exceso - cap0$exceso, .05), exceso_q95 = quantile(c1$exceso - cap0$exceso, .95),
                    umax_media = mean(c1$umax))]
      }
      filas[[length(filas) + 1]] <- fila
    }
  }
  cat(sprintf('Penalidad %d: %.1f min\n', pe, as.numeric(difftime(Sys.time(), t0, units = 'mins'))))
}
res <- rbindlist(filas, fill = TRUE)
res[, rango := frank(-horas_media, ties.method = 'min'), by = .(variante, penalidad)]
# Incertidumbre del orden: rango de cada código en cada extracción (variante b, penalidad base)
Hm <- do.call(rbind, H)
rangos <- apply(-Hm, 2, rank, ties.method = 'min')
incert <- data.table(codigo = rownames(Hm), prob_top10 = rowMeans(rangos <= 10),
                     rango_q05 = apply(rangos, 1, quantile, .05), rango_q95 = apply(rangos, 1, quantile, .95))
res[incert, on = 'codigo', `:=`(prob_top10 = fifelse(variante == 'b' & penalidad == 10, i.prob_top10, NA_real_),
                                 rango_q05 = fifelse(variante == 'b' & penalidad == 10, i.rango_q05, NA_real_),
                                 rango_q95 = fifelse(variante == 'b' & penalidad == 10, i.rango_q95, NA_real_))]
saveRDS(list(horas = Hm), file.path(dir.resultados, 'contrafactuales_extracciones.rds'))
fwrite(res, file.path(dir.resultados, 'contrafactuales.csv'))

# Robustez del orden entre escenarios ----------------------------------------------------------------

ref <- res[variante == 'b' & penalidad == 10]
orden <- rbindlist(lapply(list(c('a', 10), c('b', 5), c('b', 20)), function(s) {
  x <- res[variante == s[1] & penalidad == as.numeric(s[2])][match(ref$codigo, codigo)]
  top <- function(v, k = 10) ref$codigo[order(-v)][1:k]
  data.table(escenario = sprintf('variante %s, penalidad %s', s[1], s[2]),
             spearman_horas = cor(ref$horas_media, x$horas_media, method = 'spearman'),
             spearman_sin_servicio = cor(ref$sin_servicio_media, x$sin_servicio_media, method = 'spearman'),
             top10_comunes = length(intersect(top(ref$horas_media), top(x$horas_media))))
}))
fwrite(orden, file.path(dir.resultados, 'contrafactuales_orden.csv'))

cat('\nCasos base: horas-pasajero de la punta y pasajeros\n')
cat(sprintf('Variante b: %.0f viajes en la punta (media)\n', mean(colSums(L$b))))
print(orden, digits = 3)
cat('\nLos 15 códigos más críticos por horas-pasajero (variante b, penalidad 10)\n')
print(ref[order(rango)][1:15, .(codigo, horas_media, horas_q05, horas_q95, sin_servicio_media, transbordos_media,
                                 sobre_capacidad_media, exceso_media, pares_sin_camino, prob_top10, rango_q05, rango_q95)], digits = 3)
cat('\nTotales sobre los 86 códigos (variante b, penalidad base)\n')
print(ref[, .(horas_min = min(horas_media), horas_mediana = median(horas_media), horas_max = max(horas_media),
              con_sin_camino = sum(pares_sin_camino > 0), seguros_top10 = sum(prob_top10 > .9))])
