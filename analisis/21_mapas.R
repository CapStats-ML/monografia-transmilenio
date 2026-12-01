# Mapas de la red troncal para los caps. 1 y 6: la red con sus corredores y portales, la carga de la
# asignación base en la punta y el cambio de carga al eliminar el C25, el código más crítico (19).
# Las cargas son pasajeros por hora en la punta de 6:00 a 8:00 con la media a posteriori de lambda
# (variante b) y la penalidad base. Una arista de recorrido de un expreso une paradas no consecutivas:
# su carga se reparte sobre los tramos físicos del camino más corto entre ellas (en km).
# Además, el cambio al eliminar otros cuatro códigos críticos (B12, B46, B72 y B28), con una escala común.
# Guarda monografia/figuras/red_troncal.pdf, cargas_base.pdf, efecto_C25.pdf y efecto_otros.pdf.
# Requiere 02, 03, 17 y 18.

# Idioma: con idioma <- 'en' antes del source() hace las versiones en inglés para el artículo
# (articulo/plots/), con los mismos nombres de archivo.

source('analisis/00_configuracion.R')
Rcpp::sourceCpp('analisis/estrategias.cpp')
library(Matrix)

idioma <- get0('idioma', ifnotfound = 'es')
en <- idioma == 'en'
if (en) { dir.figuras <- 'articulo/plots'; dir.create(dir.figuras, recursive = TRUE, showWarnings = FALSE) }
miles <- function(x) format(x, big.mark = if (en) ',' else '.', decimal.mark = if (en) '.' else ',')
txt <- if (en) list(pasajeros = 'passengers/hour', sentido = 'Busiest direction', cambio = 'Change (passengers/hour)',
                    sin = 'Without %s (%s)', jimenez = 'Av. Jiménez') else list(pasajeros = 'pasajeros/hora', sentido = 'Sentido más cargado', cambio = 'Cambio (pasajeros/hora)',
                 sin = 'Sin el %s (%s)', jimenez = 'Av. Jiménez')

codigo.mapa <- 'C25'
extremos <- c(B12 = 'Sur – Norte', B46 = 'San Mateo – Norte', B72 = 'Usme – Toberín', B28 = 'Américas – Norte')

oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
ins  <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
base <- readRDS(file.path(dir.resultados, 'asignacion_base.rds'))
red  <- readRDS(file.path(dir.resultados, 'red_estados.rds'))
zona <- fread(file.path(dir.resultados, 'estacion_zona.csv'), colClasses = 'character')
prm <- red$parametros; n <- nrow(ins$estaciones); a <- base$aristas; V <- red$vertices$nombre
O <- match(paste0('O:', ins$estaciones$estacion), V) - 1L
D <- match(paste0('D:', ins$estaciones$estacion), V) - 1L

tr <- oferta$tramos
est <- oferta$estaciones[estacion %in% c(tr$desde, tr$hacia)]
est[zona, on = 'estacion', corredor := sub('^Zona [A-Z] ', '', i.linea)]

# Carga por tramo físico ----------------------------------------------------------------------------

# Los tramos del 02 unen paradas consecutivas de cada patrón, así que incluyen los saltos de los
# expresos. Se agregan de menor a mayor longitud, y un tramo es físico si los ya agregados no unen
# sus extremos por un camino de longitud parecida (así el salto no se confunde con un retorno).
setorder(tr, km)
g.fis <- make_empty_graph(n = 0, directed = TRUE) + vertices(unique(c(tr$desde, tr$hacia)))
salto <- logical(nrow(tr))
for (k in seq_len(nrow(tr))) {
  d <- distances(g.fis, tr$desde[k], tr$hacia[k], mode = 'out', weights = E(g.fis)$weight)[1, 1]
  salto[k] <- d <= 1.6 * tr$km[k]
  if (!salto[k]) g.fis <- add_edges(g.fis, c(tr$desde[k], tr$hacia[k]), weight = tr$km[k])
}
tr <- tr[!salto]
g <- graph_from_data_frame(tr[, .(desde, hacia, weight = km)], directed = TRUE)
rec <- which(a$tipo == 'recorrido')
par.rec <- a[rec, .(arista = rec, desde = sub('^R:[^:]+:', '', desde), hacia = sub('^R:[^:]+:', '', hacia))]
pares <- unique(par.rec[, .(desde, hacia)])
# Tramos físicos (índice en tr) de cada par de paradas
camino <- lapply(seq_len(nrow(pares)), function(k) {
  p <- shortest_paths(g, pares$desde[k], pares$hacia[k], output = 'epath')$epath[[1]]
  as.integer(p)
})
M <- sparseMatrix(i = unlist(camino), j = rep(seq_len(nrow(pares)), lengths(camino)), x = 1,
                  dims = c(nrow(tr), nrow(pares)))   # tramo x par de paradas
par.rec[, k := match(paste(desde, hacia), paste(pares$desde, pares$hacia))]
A <- sparseMatrix(i = par.rec$k, j = seq_len(nrow(par.rec)), x = 1, dims = c(nrow(pares), nrow(par.rec)))
carga <- function(uso) {   # pasajeros por hora en cada tramo físico (dirigido)
  f <- as.vector(uso[rec, ] %*% as.vector(base$lambda.hora))
  as.vector(M %*% (A %*% f))
}

asignar <- function(activa) {
  b <- a[activa]; idx <- which(activa)
  costo <- b$tiempo + fifelse(b$tipo == 'transbordo', base$penalidad, 0)
  trip <- vector('list', n)
  for (j in seq_len(n)) {
    r <- sf_destino(b$i0, b$j0, costo, b$frec, b$tiempo * (b$tipo == 'recorrido'), b$tipo == 'transbordo',
                    length(V), prm$beta.espera * prm$eta, prm$eta, D[j], O, TRUE)
    if (length(r$arista)) trip[[j]] <- data.table(arista = idx[r$arista], par = (j - 1) * n + r$origen, prob = r$prob)
  }
  t <- rbindlist(trip)
  sparseMatrix(i = t$arista, j = t$par, x = t$prob, dims = c(nrow(a), n * n))
}

tr[, carga0 := carga(base$uso)]
# Capacidad por hora de los buses que pasan por cada tramo físico (como en el 19)
ab <- a[tipo == 'abordaje', .(hacia, frecuencia)]
cap.rec <- a[rec, 60 * ab$frecuencia[match(desde, ab$hacia)] * base$capacidad[tipo.veh]]
tr[, capacidad := as.vector(M %*% (A %*% cap.rec))]
tr[, carga1 := carga(asignar(is.na(a$codigo) | a$codigo != codigo.mapa))]
# Cada tramo se dibuja una vez, con el sentido más cargado
tr[, clave := ifelse(desde < hacia, paste(desde, hacia), paste(hacia, desde))]
mapa <- tr[order(-carga0), .SD[1], by = clave]
cambio <- tr[, .SD[which.max(abs(carga1 - carga0))], by = clave]

# Dibujo ------------------------------------------------------------------------------------------

lienzo <- function(archivo, ancho = 5.6, xlim = range(est$lon) + c(-0.012, 0.03), ylim = NULL) {
  # los dos mapas de carga van lado a lado, más angostos
  pdf(file.path(dir.figuras, archivo), width = ancho, height = ancho * (if (ancho < 5) 7.4 else 6.4) / 5.6, pointsize = if (ancho < 5) 11 else 14)
  par(mar = c(0.5, 0.5, 0.5, 0.5))
  plot(est$lon, est$lat, type = 'n', asp = 1, axes = FALSE, xlab = '', ylab = '', xlim = xlim, ylim = ylim)
}
portales <- est[grepl('^Portal|^Terminal$|^San Mateo$', nombre)]
portales[, etiqueta := trimws(sub(' -.*| –.*', '', sub('^Portal ', 'P. ', nombre)))]
portales[, pos := fifelse(etiqueta %in% c('Terminal', 'P. Norte'), 2, 4)]
marcar.portales <- function(excluir = character()) {
  p <- portales[!etiqueta %in% excluir]
  points(p$lon, p$lat, pch = 15, cex = 0.7)
  text(p$lon, p$lat, gsub('  ', ' ', p$etiqueta), cex = 0.6, pos = p$pos, offset = 0.3)
}
escala <- function() {   # barra de 2 km
  u <- par('usr'); x0 <- u[1] + 0.05 * (u[2] - u[1]); y0 <- u[3] + 0.03 * (u[4] - u[3])
  dx <- 2 / (111.32 * cos(4.65 * pi / 180))
  segments(x0, y0, x0 + dx, y0, lwd = 2); text(x0 + dx / 2, y0, '2 km', pos = 3, cex = 0.6)
}

lienzo('red_troncal.pdf')
segments(mapa$lon1, mapa$lat1, mapa$lon2, mapa$lat2, col = 'grey35', lwd = 1.6)
points(est$lon, est$lat, pch = 19, cex = 0.3, col = 'grey20')
cen <- est[!is.na(corredor), .(lon = mean(lon), lat = mean(lat)), by = corredor]
# Posición de cada etiqueta respecto al centro del corredor (1 abajo, 2 izquierda, 3 arriba, 4 derecha)
lado <- c('AutoNorte' = 4, 'Av. Suba' = 4, 'Calle 80' = 1, 'Calle 26' = 2, 'NQS Central' = 2, 'Caracas' = 4,
          'Calle 13' = 2, 'Av. Américas' = 3, 'Av. Cali Sur' = 3, 'NQS Sur' = 1, 'Caracas Sur' = 1,
          'Eje Ambiental' = 4, 'Carrera 10' = 2)
cen[, pos := ifelse(corredor %in% names(lado), lado[corredor], 2)]
# Corrimientos (grados) para las que quedan sobre otras líneas
cen[corredor == 'Caracas Sur', lon := lon + 0.006]
otras <- cen[corredor != 'Calle 80']   # la Calle 80 va paralela a su línea, entre la Av. Suba y la Calle 26
text(otras$lon, otras$lat, otras$corredor, cex = 0.62, font = 3, col = 'grey10', pos = otras$pos, offset = 0.9)
with(cen[corredor == 'Calle 80'], text(lon, lat, corredor, cex = 0.62, font = 3, col = 'grey10', srt = -38, adj = c(0.5, 1.6)))
marcar.portales(); escala()
dev.off()

# Etiquetas de los corredores que nombra el texto, para leer los mapas de carga
etiquetas <- function(corr, cex = 0.55) {
  x <- cen[corredor %in% corr]
  if (nrow(x)) text(x$lon, x$lat, sub('Eje Ambiental', 'Av. Jiménez', x$corredor), cex = cex, font = 3, col = 'grey10',
       pos = x$pos, offset = 0.6)
}
calle100 <- est[grepl('^Calle 100', nombre)][1]
umbral.dibujo <- 500   # los cambios menores no se dibujan, para que se lean los principales

lienzo('cargas_base.pdf', 3.6)
segments(mapa$lon1, mapa$lat1, mapa$lon2, mapa$lat2, col = 'grey85', lwd = 0.8)
segments(mapa$lon1, mapa$lat1, mapa$lon2, mapa$lat2, col = 'grey15', lwd = 0.3 + 5 * mapa$carga0 / max(mapa$carga0), lend = 1)
marcar.portales(); escala()
ref <- c(10000, 25000, 50000)
legend('bottomleft', inset = c(0, 0.07), paste(miles(ref), txt$pasajeros), lwd = 0.3 + 5 * ref / max(mapa$carga0),
       col = 'grey15', bty = 'n', cex = 0.65, title = txt$sentido)
etiquetas(c('NQS Central', 'Caracas', 'AutoNorte'))
dev.off()

d <- cambio$carga1 - cambio$carga0; esc <- max(abs(d))
visible <- abs(d) > umbral.dibujo
# Se acerca a la zona de los cambios dibujados, con margen para la leyenda abajo a la izquierda
lienzo('efecto_C25.pdf', 3.6,
       xlim = range(c(cambio$lon1[visible], cambio$lon2[visible])) + c(-0.05, 0.03),
       ylim = range(c(cambio$lat1[visible], cambio$lat2[visible])) + c(-0.045, 0.02))
box(col = 'grey70')
segments(mapa$lon1, mapa$lat1, mapa$lon2, mapa$lat2, col = 'grey85', lwd = 0.8)
with(cambio[visible], segments(lon1, lat1, lon2, lat2, col = ifelse(d[visible] > 0, 'firebrick', 'steelblue'),
                               lwd = 0.6 + 4.5 * abs(d[visible]) / esc, lend = 'round'))
marcar.portales(excluir = c('P. Tunal', 'P. 80')); escala()   # quedarían bajo la leyenda o en el borde
etiquetas(c('Carrera 10', 'NQS Central', 'Eje Ambiental', 'Calle 13', 'Caracas'))
ref <- c(1000, 3000, 6000)
legend('bottomleft', inset = c(0, 0.07), c(paste('+', miles(ref)), paste('−', miles(ref))),
       lwd = rep(0.6 + 4.5 * ref / esc, 2), col = rep(c('firebrick', 'steelblue'), each = 3), bty = 'n', cex = 0.65,
       title = txt$cambio, ncol = 2)
dev.off()

# Cambio de carga al eliminar otros códigos críticos, en un panel con la misma escala
otros <- c('B12', 'B46', 'B72', 'B28')
cambios <- lapply(otros, function(k) {
  tr[, carga.k := carga(asignar(is.na(a$codigo) | a$codigo != k))]
  tr[, .SD[which.max(abs(carga.k - carga0))], by = clave][, .(lon1, lat1, lon2, lat2, desde, hacia, d = carga.k - carga0)]
})
names(cambios) <- otros
esc.o <- max(sapply(cambios, function(x) max(abs(x$d))))
# Cuatro mapas en 2 x 2 (para el anexo, a página completa), más una franja inferior para la leyenda
corr.otros <- list(B12 = c('AutoNorte', 'NQS Central'), B46 = c('AutoNorte'),
                   B72 = c('Caracas Sur', 'Eje Ambiental', 'Caracas'), B28 = c('AutoNorte', 'NQS Central'))
# Se acerca a la zona donde están los cambios dibujados de los cuatro códigos (con un margen)
vis <- rbindlist(lapply(cambios, function(x) x[abs(d) > umbral.dibujo]))
zx <- range(c(vis$lon1, vis$lon2)) + c(-0.03, 0.03); zy <- range(c(vis$lat1, vis$lat2)) + c(-0.02, 0.015)
pdf(file.path(dir.figuras, 'efecto_otros.pdf'), width = 6.4, height = 8.6, pointsize = 11)
layout(rbind(1:2, 3:4, 5), heights = c(1, 1, 0.07))
par(mar = c(0.2, 0.2, 1.8, 0.2))
for (k in otros) {
  x <- cambios[[k]]
  plot(est$lon, est$lat, type = 'n', asp = 1, axes = FALSE, xlab = '', ylab = '', xlim = zx, ylim = zy)
  box(col = 'grey70')
  title(sprintf(txt$sin, k, extremos[k]), cex.main = 0.9, font.main = 1, line = 0.3)
  segments(mapa$lon1, mapa$lat1, mapa$lon2, mapa$lat2, col = 'grey80', lwd = 0.7)
  v <- abs(x$d) > umbral.dibujo
  with(x[v], segments(lon1, lat1, lon2, lat2, col = ifelse(d > 0, 'firebrick', 'steelblue'), lwd = 0.6 + 4 * abs(d) / esc.o, lend = 'round'))
  marcar.portales()
  points(calle100$lon, calle100$lat, pch = 21, bg = 'white', cex = 0.8)
  text(calle100$lon, calle100$lat, 'Calle 100', pos = 4, cex = 0.6, offset = 0.4)
  etiquetas(setdiff(corr.otros[[k]], 'AutoNorte'), cex = 0.6)
  # el centro de la Autonorte queda fuera del acercamiento: se rotula al norte de la Calle 100
  if ('AutoNorte' %in% corr.otros[[k]]) text(calle100$lon + 0.004, calle100$lat + 0.025, 'AutoNorte', cex = 0.6, font = 3, pos = 4)
}
par(mar = c(0, 0, 0, 0)); plot.new()
ref <- c(1000, 3000, 6000)
legend('center', c(paste('+', miles(ref)), paste('−', miles(ref))),
       lwd = rep(0.6 + 4 * ref / esc.o, 2), col = rep(c('firebrick', 'steelblue'), each = 3), bty = 'n', cex = 0.8,
       horiz = TRUE, title = NULL, x.intersp = 0.5)
dev.off()
for (k in otros) {
  x <- cambios[[k]]
  cat(sprintf('\nSin %s: cambio máximo +%.0f / %.0f pasajeros/hora\n', k, max(x$d), min(x$d)))
  print(x[order(-d)][1:4, .(desde = est$nombre[match(desde, est$estacion)], hacia = est$nombre[match(hacia, est$estacion)], cambio = round(d))])
  print(x[order(d)][1:4, .(desde = est$nombre[match(desde, est$estacion)], hacia = est$nombre[match(hacia, est$estacion)], cambio = round(d))])
}

cat(sprintf('Carga máxima de la base: %.0f pasajeros/hora en %s\n', max(tr$carga0),
            tr[which.max(carga0), paste(desde, hacia)]))
print(tr[order(-carga0)][1:8, .(desde = est$nombre[match(desde, est$estacion)], hacia = est$nombre[match(hacia, est$estacion)],
                                carga0 = round(carga0), capacidad = round(capacidad), u = round(carga0 / capacidad, 2))])
cat(sprintf('Tramos físicos con carga sobre la capacidad: %d de %d\n', tr[, sum(carga0 > capacidad)], nrow(tr)))
cat(sprintf('\nSin %s: cambio máximo +%.0f / %.0f pasajeros/hora\n', codigo.mapa, max(d), min(d)))
print(cambio[order(-(carga1 - carga0))][1:6, .(desde = est$nombre[match(desde, est$estacion)], hacia = est$nombre[match(hacia, est$estacion)], cambio = round(carga1 - carga0))])
print(cambio[order(carga1 - carga0)][1:6, .(desde = est$nombre[match(desde, est$estacion)], hacia = est$nombre[match(hacia, est$estacion)], cambio = round(carga1 - carga0))])
