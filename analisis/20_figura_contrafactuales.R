# Figura y nombres de los contrafactuales para el cap. 6 (§6.4). Lee contrafactuales.csv del 19.
# Guarda monografia/figuras/contrafactuales.pdf: cada código en el plano de horas-pasajero adicionales
# (con su IC 90 %) y transbordos adicionales; se marcan los que dejan más de 100 viajes sin servicio.
# Añade a contrafactuales.csv los usuarios de cada código (minutos por usuario del cap. 6).
# Requiere 17, 18 y 19.

source('analisis/00_configuracion.R')

res <- fread(file.path(dir.resultados, 'contrafactuales.csv'))
# Nombre: las estaciones extremas del patrón más frecuente del código en día hábil (un sentido)
oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
nom <- setNames(oferta$estaciones$nombre, oferta$estaciones$estacion)
v <- oferta$viajes[habil == TRUE][oferta$rutas, on = 'route_id', codigo := i.nombre]
nombres <- v[, .N, by = .(codigo, patron)][order(-N)][, .(patron = patron[1]), by = codigo]
nombres[, nombre := vapply(strsplit(patron, '>'), function(p) paste(nom[p[1]], nom[p[length(p)]], sep = ' -- '), '')]
res[, nombre := NULL]
res[nombres, on = 'codigo', nombre := i.nombre]
# Usuarios de cada código en la red base (penalidad 10, media a posteriori de lambda): abordajes
# esperados en la punta de dos horas. Sin congestión, solo cambian los costos de quien usaba el código,
# así que horas / usuarios es el aumento medio por usuario.
base <- readRDS(file.path(dir.resultados, 'asignacion_base.rds'))
library(Matrix)
sube <- base$aristas$tipo %in% c('abordaje', 'transbordo')
abordajes <- as.vector(base$uso[sube, ] %*% (2 * as.vector(base$lambda.hora)))
usu <- data.table(codigo = base$aristas$codigo[sube], x = abordajes)[, .(usuarios = sum(x)), by = codigo]
if ('usuarios' %in% names(res)) res[, usuarios := NULL]
res[usu, on = 'codigo', usuarios := i.usuarios]
fwrite(res, file.path(dir.resultados, 'contrafactuales.csv'))

b <- res[variante == 'b' & penalidad == 10]
# Con idioma <- 'en' antes del source() guarda la versión en inglés en articulo/plots/
en <- get0('idioma', ifnotfound = 'es') == 'en'
if (en) dir.create('articulo/plots', recursive = TRUE, showWarnings = FALSE)
pdf(if (en) 'articulo/plots/contrafactuales.pdf' else 'monografia/figuras/contrafactuales.pdf', width = 6.5, height = 4.6)
par(mar = c(4.2, 4.5, 1, 1))
plot(b$horas_media, b$transbordos_media / 1000, type = 'n', xlim = c(0, max(b$horas_q95) * 1.04),
     xlab = if (en) 'Additional passenger-hours in the peak (6:00-8:00)' else 'Horas-pasajero adicionales en la punta (6:00-8:00)',
     ylab = if (en) 'Additional transfers (thousands)' else 'Transbordos adicionales (miles)')
abline(h = 0, col = 'grey45', lty = 2)
segments(b$horas_q05, b$transbordos_media / 1000, b$horas_q95, b$transbordos_media / 1000, col = 'grey60')
sin <- b$sin_servicio_media > 100
points(b$horas_media, b$transbordos_media / 1000, pch = ifelse(sin, 17, 19), col = ifelse(sin, 'firebrick', 'grey20'), cex = 0.8)
marcar <- b$rango <= 10 | sin
text(b$horas_media[marcar], b$transbordos_media[marcar] / 1000, b$codigo[marcar], cex = 0.7,
     pos = ifelse(b$codigo[marcar] %in% c('K16', 'B72', 'A61'), 4, ifelse(b$codigo[marcar] == 'F23', 2, 3)))
legend(1900, 1.5, if (en) c('Route code', 'Leaves more than 100 trips unserved') else c('Código', 'Deja más de 100 viajes sin servicio'), pch = c(19, 17), col = c('grey20', 'firebrick'),
       bty = 'n', cex = 0.8)
dev.off()

b[, min.usuario := 60 * horas_media / usuarios]
print(b[order(rango)][1:10, .(codigo, nombre, usuarios, min.usuario)])
print(summary(b$min.usuario))

# Transbordos de los usuarios de algunos códigos, antes y sin el código (cap. 6, §6.4: por qué el
# B72 añade horas sin añadir transbordos). Pares ponderados por lambda y por los abordajes del código.
Rcpp::sourceCpp('analisis/estrategias.cpp')
ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
red <- readRDS(file.path(dir.resultados, 'red_estados.rds'))
prm <- red$parametros; n <- nrow(ins$estaciones); a <- base$aristas; V <- red$vertices$nombre
O <- match(paste0('O:', ins$estaciones$estacion), V) - 1L
D <- match(paste0('D:', ins$estaciones$estacion), V) - 1L
sin.codigo <- function(k) {   # costos y transbordos esperados sin el código k, penalidad base
  q <- a[is.na(codigo) | codigo != k]
  costo <- q$tiempo + fifelse(q$tipo == 'transbordo', base$penalidad, 0)
  G <- Tr <- matrix(NA_real_, n, n)
  for (j in seq_len(n)) {
    r <- sf_destino(q$i0, q$j0, costo, q$frec, q$tiempo * (q$tipo == 'recorrido'), q$tipo == 'transbordo',
                    length(V), prm$beta.espera * prm$eta, prm$eta, D[j], O, FALSE)
    G[, j] <- r$costo; Tr[, j] <- r$transbordos
  }
  G[!is.finite(G)] <- NA; diag(G) <- NA
  list(costo = as.vector(G), transbordos = as.vector(Tr))
}
lam <- 2 * as.vector(base$lambda.hora)
for (k in c('C25', 'B72', 'B28')) {
  usa <- as.vector(colSums(base$uso[sube & a$codigo %in% k, , drop = FALSE]))
  s1 <- sin.codigo(k)
  ok <- usa > 0 & !is.na(s1$costo) & !is.na(as.vector(base$costo))
  w <- lam[ok] * usa[ok]; t0 <- as.vector(base$transbordos)[ok]; t1 <- s1$transbordos[ok]
  cat(sprintf('%s: transbordos por usuario %.2f -> %.2f; ya transbordaba %.2f; transborda menos %.2f, más %.2f\n',
              k, sum(w * t0) / sum(w), sum(w * t1) / sum(w), sum(w[t0 >= .5]) / sum(w),
              sum(w[t1 < t0 - .05]) / sum(w), sum(w[t1 > t0 + .05]) / sum(w)))
}
print(b[sin_servicio_media > 100, .(codigo, nombre, rango)])
