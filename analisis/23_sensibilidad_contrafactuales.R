# Sensibilidad de los contrafactuales (revisión del director, 14 nov 2026). Variante b, penalidad de
# 10 minutos. Hace dos cosas:
#  1. Separa a los pasajeros que se quedan sin camino de los que conservan un camino cuyo costo
#     generalizado sube más que un umbral, con umbrales de 20, 30 y 40 minutos.
#  2. Infla la incertidumbre de la matriz: aleja cada extracción de la posterior de su media por un
#     factor k (theta* = media + k (theta - media)) en los parámetros beta, a_imp, b_imp, epsz y
#     log mu. Si la posterior es aproximadamente normal, multiplicar las desviaciones por k equivale
#     a elevar la verosimilitud a 1/k^2, es decir, a tener k^2 veces menos información, que es lo
#     que pasaría si los bloques de datos no fueran independientes. Se usan k = 1 (la posterior),
#     1,5 y 2.
# Los costos de cada escenario no dependen de la matriz, así que la asignación se corre una vez por
# código. Guarda sensibilidad_umbral.csv, sensibilidad_inflacion.csv y sensibilidad_resumen.csv.
# Requiere 09, 17 y 18.

source('analisis/00_configuracion.R')
Rcpp::sourceCpp('analisis/estrategias.cpp')

umbrales <- c(20, 30, 40)
factores <- c(1, 1.5, 2)
penalidad <- 10
R <- 400
set.seed(20261115)

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
base <- readRDS(file.path(dir.resultados, 'asignacion_base.rds'))
red  <- readRDS(file.path(dir.resultados, 'red_estados.rds'))
prm <- red$parametros
est <- ins$estaciones; n <- nrow(est)
a <- base$aristas; V <- red$vertices$nombre
O <- match(paste0('O:', est$estacion), V) - 1L
D <- match(paste0('D:', est$estacion), V) - 1L
codigos <- sort(unique(a$codigo))

costos <- function(activa) {   # costo esperado de cada par (n^2), como en el 19 sin cargar la red
  b <- a[activa]
  costo <- b$tiempo + fifelse(b$tipo == 'transbordo', penalidad, 0)
  G <- Tr <- matrix(NA_real_, n, n)
  for (j in seq_len(n)) {
    r <- sf_destino(b$i0, b$j0, costo, b$frec, b$tiempo * (b$tipo == 'recorrido'), b$tipo == 'transbordo',
                    length(V), prm$beta.espera * prm$eta, prm$eta, D[j], O, FALSE)
    G[, j] <- r$costo
    # tiempo de reloj: el costo sin el peso extra de la espera ni la penalidad por transbordo
    Tr[, j] <- r$costo - (prm$beta.espera - 1) * r$espera - penalidad * r$transbordos
  }
  diag(G) <- NA; G[!is.finite(G)] <- NA; Tr[is.na(G)] <- NA
  g <- as.vector(G); attr(g, 'reloj') <- as.vector(Tr)
  g
}

# Extracciones de lambda con la incertidumbre inflada por k ----------------------------------------

zonas <- factor(est$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g.log <- log(ins$c.min); diag(g.log) <- 0
h <- ins$c.min / 60; diag(h) <- 0
arch <- list.files(file.path(dir.resultados, 'cadenas', 'real_v2'), 'csv$', full.names = TRUE)
d <- posterior::as_draws_matrix(cmdstanr::read_cmdstan_csv(arch, variables = c('beta', 'a_imp', 'b_imp', 'mu', 'epsz'))$post_warmup_draws)
d <- unclass(d[round(seq(1, nrow(d), length.out = R)), ])
col.mu <- grep('^mu\\[', colnames(d))
d[, col.mu] <- log(d[, col.mu])                    # mu se infla en escala logarítmica
extracciones <- function(k) {
  dk <- sweep(sweep(d, 2, colMeans(d)) * k, 2, colMeans(d), '+')
  ex <- function(r, v, m) dk[r, sprintf('%s[%d]', v, seq_len(m))]
  vapply(seq_len(R), function(r) {
    eta <- matrix(ex(r, 'beta', n), n, n, byrow = TRUE) + dk[r, 'a_imp'] * g.log - dk[r, 'b_imp'] * h +
      matrix(ex(r, 'epsz', Z * Z)[outer(zona, zona, function(a, b) (a - 1) * Z + b)], n, n)
    diag(eta) <- -50
    E <- exp(eta - apply(eta, 1, max)); P <- E / rowSums(E)
    as.vector(exp(ex(r, 'mu', n)) * P * base$fraccion.punta)
  }, numeric(n * n))
}
L <- lapply(factores, extracciones); names(L) <- paste0('k', factores)
cat(sprintf('a_imp con k = 2: mínimo %.3f; b_imp: mínimo %.3f\n',
            min(colMeans(d)['a_imp'] + 2 * (d[, 'a_imp'] - mean(d[, 'a_imp']))),
            min(colMeans(d)['b_imp'] + 2 * (d[, 'b_imp'] - mean(d[, 'b_imp'])))))

# Escenarios --------------------------------------------------------------------------------------

resumir <- function(x) c(media = mean(x), q05 = quantile(x, .05, names = FALSE), q95 = quantile(x, .95, names = FALSE))
g0 <- costos(rep(TRUE, nrow(a)))
fu <- list(); fi <- list(); H <- setNames(vector('list', length(factores)), names(L))
t0 <- Sys.time()
for (cod in codigos) {
  g1 <- costos(is.na(a$codigo) | a$codigo != cod)
  sin.camino <- !is.na(g0) & is.na(g1)
  sigue <- !is.na(g0) & !is.na(g1)
  lam <- L$k1
  fu[[cod]] <- data.table(codigo = cod, pares_sin_camino = sum(sin.camino),
                          horas_costo = mean(colSums(lam * fifelse(sigue, g1 - g0, 0))) / 60,
                          horas_reloj = mean(colSums(lam * fifelse(sigue, attr(g1, 'reloj') - attr(g0, 'reloj'), 0))) / 60,
                          sin_camino = mean(colSums(lam * sin.camino)),
                          t(sapply(setNames(umbrales, paste0('aumento_', umbrales)),
                                   function(u) mean(colSums(lam * (sigue & (g1 - g0 > u)))))),
                          t(sapply(setNames(umbrales, paste0('pares_aumento_', umbrales)),
                                   function(u) sum(sigue & (g1 - g0 > u)))))
  for (k in names(L)) {
    hr <- colSums(L[[k]] * fifelse(sigue, g1 - g0, 0)) / 60
    H[[k]][[cod]] <- hr
    fi[[length(fi) + 1]] <- data.table(codigo = cod, k = as.numeric(sub('k', '', k)),
                                       t(setNames(resumir(hr), paste0('horas_', c('media', 'q05', 'q95')))),
                                       t(setNames(resumir(colSums(L[[k]] * (sin.camino | (sigue & (g1 - g0 > 30))))),
                                                  paste0('sin_servicio_', c('media', 'q05', 'q95')))))
  }
}
cat(sprintf('Asignación de los %d códigos: %.1f min\n', length(codigos), as.numeric(difftime(Sys.time(), t0, units = 'mins'))))

umb <- rbindlist(fu)
for (u in umbrales) umb[, (paste0('sin_servicio_', u)) := sin_camino + get(paste0('aumento_', u))]
inf <- rbindlist(fi)
for (nk in names(H)) {   # probabilidad de quedar entre los diez primeros con cada k
  Hm <- do.call(rbind, H[[nk]])
  pt <- rowMeans(apply(-Hm, 2, rank, ties.method = 'min') <= 10)
  kv <- as.numeric(sub('k', '', nk))
  inf[k == kv, prob_top10 := pt[codigo]]
}
inf[, ancho_rel := (horas_q95 - horas_q05) / horas_media]
fwrite(umb, file.path(dir.resultados, 'sensibilidad_umbral.csv'))
fwrite(inf, file.path(dir.resultados, 'sensibilidad_inflacion.csv'))

# Resúmenes ---------------------------------------------------------------------------------------

top <- function(x, v, m = 10) x$codigo[order(-x[[v]])][1:m]
r1 <- rbindlist(lapply(c(20, 40), function(u) data.table(
  comparacion = sprintf('umbral %d frente a 30', u),
  spearman = cor(umb$sin_servicio_30, umb[[paste0('sin_servicio_', u)]], method = 'spearman'),
  top10_comunes = length(intersect(top(umb, 'sin_servicio_30'), top(umb, paste0('sin_servicio_', u)))),
  codigos_con_sin_servicio = sum(umb[[paste0('sin_servicio_', u)]] > 0.5),
  total = sum(umb[[paste0('sin_servicio_', u)]]))))
r1 <- rbind(data.table(comparacion = 'umbral 30', spearman = 1, top10_comunes = 10,
                       codigos_con_sin_servicio = sum(umb$sin_servicio_30 > 0.5), total = sum(umb$sin_servicio_30)), r1)
ref <- inf[k == 1]
r2 <- rbindlist(lapply(factores[-1], function(kk) {
  x <- inf[k == kk][match(ref$codigo, codigo)]
  data.table(comparacion = sprintf('k = %s frente a k = 1', kk),
             spearman = cor(ref$horas_media, x$horas_media, method = 'spearman'),
             top10_comunes = length(intersect(top(ref, 'horas_media'), top(x, 'horas_media'))),
             codigos_con_sin_servicio = sum(x$prob_top10 > .9),   # aquí: códigos con prob. top 10 > 0,9
             total = median(x$ancho_rel / ref$ancho_rel))         # aquí: razón mediana de anchos relativos
}))
resumen <- rbind(r1, r2)
fwrite(resumen, file.path(dir.resultados, 'sensibilidad_resumen.csv'))

cat('\nUmbral (primeras filas) e inflación (últimas): en las de inflación, la columna 4 es el número de',
    'códigos con prob. top 10 > 0,9 y la 5 la razón mediana de anchos relativos del IC\n')
print(resumen, digits = 3)
cat(sprintf('\nCódigos con prob. top 10 > 0,9 con k = 1: %d\n', sum(ref$prob_top10 > .9)))
cat('\nLos 12 códigos con más pasajeros sin servicio (umbral 30): sin camino y aumento\n')
print(umb[order(-sin_servicio_30)][1:12, .(codigo, sin_camino, aumento_20, aumento_30, aumento_40,
                                           pares_sin_camino, pares_aumento_30)], digits = 3)
umb[, razon_reloj := horas_reloj / horas_costo]
cat('\nTiempo de reloj frente a costo generalizado (horas adicionales)\n')
print(umb[order(-horas_costo)][1:10, .(codigo, horas_costo, horas_reloj, razon_reloj)], digits = 3)
print(umb[, .(razon_mediana = median(razon_reloj), razon_min = min(razon_reloj), razon_max = max(razon_reloj),
              total_costo = sum(horas_costo), total_reloj = sum(horas_reloj))], digits = 3)
cat('\nTop 10 por horas con k = 1, 1,5 y 2\n')
print(sapply(factores, function(kk) top(inf[k == kk], 'horas_media')))
