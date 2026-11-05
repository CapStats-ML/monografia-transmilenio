# Insumos del modelo OD, etapa 1: punta AM (propuestas/2026-10-18_modelo_od.md).
#  - estaciones de la red con su zona troncal según TMSA
#  - costo entre estaciones: tiempo mínimo en vehículo por la red (GTFS, día hábil, punta AM)
#  - entradas por día en el periodo de entrada (4:00-9:00) y salidas en la ventana de salida, más el
#    núcleo de retardo F_ij: fracción de las entradas de i cuya salida por j cae en la ventana
#  - conteos de la EODI AM por par, con los destinos cerrados reasignados (D4), sin los encuestados que
#    abordaron en una estación cerrada, y los grupos de destino donde la red cambió entre 2023 y 2026
#  - la MOD de TMSA (tarjeta, 2023-II) en la misma ventana, con el mismo tratamiento y sus propios grupos
#  - V5: ¿los residuos diarios de los conteos los domina un factor común?
# Requiere 02, 03 y 04.

source('analisis/00_configuracion.R')

oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
red    <- sort(unique(c(oferta$tramos$desde, oferta$tramos$hacia)))
n      <- length(red)

ventana  <- c(5.5, 8.5) * 60   # minutos del día, periodo AM de la EODI
entrada  <- c(4, 9) * 60       # periodo de entrada: incluye a quien entra antes y sale dentro de la ventana de salida
espera   <- 5                  # minutos de acceso y espera que se suman al tiempo en vehículo (supuesto; sensibilidad)
anomalia <- 0.2                # un día con menos de esta fracción de la mediana de la estación se trata como faltante

# Estaciones ------------------------------------------------------------------------------------

zona <- fread(file.path(dir.resultados, 'estacion_zona.csv'), colClasses = list(character = 'estacion'), encoding = 'UTF-8')
estaciones <- oferta$estaciones[estacion %in% red][order(match(estacion, red))]
estaciones[, idx := seq_len(.N)]
estaciones[zona, on = 'estacion', zona := i.linea]

# Costo: tiempo mínimo en vehículo ----------------------------------------------------------------

# Tiempo de cada tramo: mediana entre los viajes de día hábil que lo recorren en la punta AM; si un
# tramo no tiene servicio en la punta, la mediana del día. El tiempo incluye la parada en la estación.
st <- oferta$st[trip_id %in% oferta$viajes[habil == TRUE]$trip_id]
setorder(st, trip_id, stop_sequence)
st[, t.sig := shift(t, type = 'lead'), by = trip_id]
seg <- st[!is.na(siguiente) & siguiente != estacion]
seg <- merge(seg[, .(min.dia = median(t.sig - t) / 60), by = .(desde = estacion, hacia = siguiente)],
             seg[t >= ventana[1] * 60 & t < ventana[2] * 60, .(min.am = median(t.sig - t) / 60), by = .(desde = estacion, hacia = siguiente)],
             by = c('desde', 'hacia'), all.x = TRUE)
seg[, minutos := pmax(fcoalesce(min.am, min.dia), 0.5)]   # piso de medio minuto para horarios redondeados

g <- graph_from_data_frame(seg[, .(desde, hacia, weight = minutos)], directed = TRUE, vertices = data.frame(name = red))
c.min <- distances(g, mode = 'out')[red, red]
c.km  <- outer(seq_len(n), seq_len(n), function(a, b) haversine(estaciones$lat[a], estaciones$lon[a],
                                                                 estaciones$lat[b], estaciones$lon[b]))
dimnames(c.km) <- dimnames(c.min)

# Encuesta EODI, punta AM ------------------------------------------------------------------------

eodi <- fread(file.path(dir.resultados, 'eodi_brt.csv'), encoding = 'UTF-8',
              colClasses = list(character = c('id_estacion', 'abordaje', 'salida', 'transbordo')))[periodo == 'AM']

# MOD de TMSA (radicado 2026-ER-59281): etapas troncales de tarjeta con bajada inferida, día hábil de
# 2023-II, por estación de subida y de bajada y por horas móviles (05-B). Las columnas de las horas que
# empiezan en 5:30, 6:30 y 7:30 cubren la ventana; los valores suman lunes a viernes (÷ 5, LEEME).
# Dos estaciones cambiaron de código en 2026: Cabecera Usme (9000) y Suba - Calle 100 (3011; esta no
# tiene viajes en la MOD de 2023-II)
mod <- fread(file.path(dir.datos, 'tmsa_2026-ER-59281', 'mod', 'II_2023', '05-B MOD_ETAPAS_TRONCALDUAL_1HR_FH_DLN.csv'))
mod <- mod[grepl('^E', Origen) & grepl('^E', Destino)]
horas <- sprintf('%02dh%02d', seq(ventana[1], ventana[2] - 60, 60) %/% 60, seq(ventana[1], ventana[2] - 60, 60) %% 60)
recodificar <- function(x) { x <- sub('^E0?', '', x); x[x == '9000'] <- '90004'; x[x == '3011'] <- '90007'; x }
mod[, `:=`(subida = recodificar(Origen), bajada = recodificar(Destino), v = rowSums(.SD) / 5), .SDcols = horas]

# D4: una estación cerrada en 2026 pasa a la abierta más cercana del mismo bloque de código TMSA
# (aproximación al corredor: las cerradas no tienen zona en los conteos de 2026); si no hay, la más cercana
todas <- as.data.table(leer.gtfs('stops.txt'))[location_type == '1',
  .(estacion = stop_id, nombre = stop_name, lat = as.numeric(stop_lat), lon = as.numeric(stop_lon))]
bloque <- function(e) { k <- as.integer(e); ifelse(k >= 10000, k %/% 1000, k %/% 100) }
cerradas <- todas[estacion %in% setdiff(c(eodi$abordaje, eodi$salida, mod$subida, mod$bajada), red)]
cerradas[, destino := vapply(seq_len(.N), function(k) {
  d <- haversine(lat[k], lon[k], estaciones$lat, estaciones$lon)
  mismo <- bloque(estaciones$estacion) == bloque(estacion[k])
  if (any(mismo)) d[!mismo] <- Inf
  estaciones$estacion[which.min(d)]
}, character(1))]
cerradas[estaciones, on = c(destino = 'estacion'), `:=`(nombre.destino = i.nombre,
  km = haversine(lat, lon, i.lat, i.lon))]
reasignar <- function(x) ifelse(x %in% cerradas$estacion, cerradas$destino[match(x, cerradas$estacion)], x)

eodi[, `:=`(i = reasignar(abordaje), j = reasignar(salida))]
# Los encuestados que abordaron en una estación cerrada en 2026 se descartan: su fila de destinos no
# corresponde a ninguna estación de origen de 2026. D4 se mantiene solo para los destinos.
od.am <- eodi[abordaje %in% red & j %in% red & i != j, .N, by = .(i, j)]
y <- matrix(0L, n, n, dimnames = list(red, red))
y[cbind(match(od.am$i, red), match(od.am$j, red))] <- od.am$N
n.enc <- rowSums(y)

# Grupos de destino de la encuesta (datos agrupados). Donde la red de 2023 y la de 2026 no se
# corresponden estación por estación, la encuesta informa solo el destino del grupo, y los conteos
# reparten dentro de él:
#  - Caracas Centro (Zona A en los conteos): en sep 2026 opera con estaciones temporales y una
#    definitiva, en lugares distintos de las de 2023 (obras del metro)
#  - NQS Sur, alrededor de SENA (cerrada desde nov 2023), con CL 38A Sur y NQS Calle 30 Sur, que no
#    aparecen en la EODI
#  - NQS Central, alrededor de 7 de Agosto y Av. El Dorado, que existían en 2023 pero no aparecen en
#    la EODI
# Las demás estaciones son grupos de una sola estación.
grupos.def <- list('Caracas Centro'           = estaciones[zona == 'Zona A Caracas']$estacion,
                   'NQS Sur (SENA)'           = c('7006', '7007', '7008'),
                   'NQS Central (7 de Agosto)' = c('7103', '7104', '7105'),
                   'NQS Central (Av. El Dorado)' = c('7107', '7108', '7109'))
estaciones[, grupo.nombre := estacion]
for (k in names(grupos.def)) estaciones[estacion %in% grupos.def[[k]], grupo.nombre := k]
estaciones[, grupo := match(grupo.nombre, unique(grupo.nombre))]

# MOD por par, con el mismo tratamiento que la EODI: destinos cerrados reasignados (D4) y sin las
# subidas en estaciones cerradas. Sus grupos de destino son la Caracas Centro y NQS Sur (SENA), como en
# la EODI (7 de Agosto y Av. El Dorado sí están en la MOD), más las estaciones de 2026 que no existían
# o no tenían viajes en 2023-II (Las Aguas, Suba Calle 100, Danubio, las de la Av. Cali), cada una unida al grupo de la
# estación más cercana que sí tiene viajes en la MOD.
mod[, bajada := reasignar(bajada)]
od.mod <- mod[subida %in% red & bajada %in% red & subida != bajada, .(v = sum(v)), by = .(subida, bajada)]
y.mod <- matrix(0L, n, n, dimnames = list(red, red))
y.mod[cbind(match(od.mod$subida, red), match(od.mod$bajada, red))] <- as.integer(round(od.mod$v))
estaciones[, grupo.mod.nombre := fifelse(grupo.nombre %in% c('Caracas Centro', 'NQS Sur (SENA)'), grupo.nombre, estacion)]
sin.mod <- which(colSums(y.mod) == 0 & estaciones$grupo.mod.nombre == estaciones$estacion)
con.mod <- which(colSums(y.mod) > 0)
for (k in sin.mod) {
  d <- haversine(estaciones$lat[k], estaciones$lon[k], estaciones$lat[con.mod], estaciones$lon[con.mod])
  estaciones[k, grupo.mod.nombre := estaciones$grupo.mod.nombre[con.mod[which.min(d)]]]
}
estaciones[, grupo.mod := match(grupo.mod.nombre, unique(grupo.mod.nombre))]
# Ventana de salida: la de la EODI desplazada por la mediana del tiempo de viaje de los encuestados
viaje   <- c.min[cbind(match(eodi[i %in% red & j %in% red & i != j]$i, red),
                       match(eodi[i %in% red & j %in% red & i != j]$j, red))] + espera
desfase <- 15 * round(median(viaje) / 15)
salida  <- ventana + desfase

# Conteos diarios ---------------------------------------------------------------------------------

cuartos <- fread(file.path(dir.resultados, 'demanda_dia_cuarto.csv'), colClasses = list(character = 'estacion'))
a.matriz <- function(x) {
  m <- dcast(x[, .(v = sum(v)), by = .(fecha, estacion)], fecha ~ estacion, value.var = 'v', fill = 0)
  M <- as.matrix(m[, ..red]); rownames(M) <- as.character(m$fecha)
  # Cierres o huecos: la referencia es la mediana de los días con conteo, porque una estación sin
  # registros la mitad de los días (fill = 0) tendría mediana 0 y no se marcaría
  ref <- apply(M, 2, function(v) median(v[v > 0]))
  M[sweep(M, 2, anomalia * ref, '<')] <- NA
  M
}
N <- a.matriz(cuartos[cuarto >= entrada[1] & cuarto < entrada[2], .(fecha, estacion, v = entradas)])
X <- a.matriz(cuartos[cuarto >= salida[1]  & cuarto < salida[2],  .(fecha, estacion, v = salidas)])
dias <- rownames(N)

# Núcleo de retardo. Perfil medio de entradas de cada estación por cuarto de hora en el periodo de
# entrada; quien entra por i en el cuarto q sale por j hacia q + c_ij + espera. F_ij es la fracción de
# las entradas de i en el periodo cuya salida por j cae en la ventana de salida.
perfil <- dcast(cuartos[cuarto >= entrada[1] & cuarto < entrada[2], .(v = mean(entradas)), by = .(estacion, cuarto)],
                estacion ~ cuarto, value.var = 'v', fill = 0)
q <- as.numeric(names(perfil)[-1]) + 7.5   # centro del cuarto de hora
W <- as.matrix(perfil[match(red, estacion), -1]); W <- W / rowSums(W)
F <- matrix(0, n, n, dimnames = list(red, red))
for (k in seq_along(q)) {
  llega <- q[k] + c.min + espera
  F <- F + W[, k] * (llega >= salida[1] & llega < salida[2])
}
diag(F) <- 0

# V5. Factor común en los residuos diarios --------------------------------------------------------

# Residuo: log del conteo del día menos la media de la estación, solo en estaciones sin días faltantes.
# Si una sola componente explica casi toda la variación, los días mueven todas las estaciones a la vez
# (choques comunes) y las covarianzas entre entradas y salidas no informan los pares, que es lo que
# necesitaría el método de Cao et al. (2000)
completas <- function(M) M[, colSums(is.na(M)) == 0 & apply(M, 2, function(v) all(v > 0, na.rm = TRUE))]
residuo <- function(M) scale(log(completas(M)), center = TRUE, scale = FALSE)
pc1 <- function(M) { s <- svd(residuo(M))$d; s[1]^2 / sum(s^2) }
cor.media <- function(M) { r <- cor(residuo(M)); mean(r[upper.tri(r)]) }
r.NX <- cor(residuo(N), residuo(X))
cv.dias  <- apply(completas(N), 2, function(v) sd(v) / mean(v))
cv.poiss <- 1 / sqrt(colMeans(completas(N)))
dia.semana <- format(as.Date(dias), '%u')

# Resultados -------------------------------------------------------------------------------------

res <- resumen(
  'Estaciones | zonas TMSA'                               = c(n, uniqueN(estaciones$zona)),
  'Estaciones sin zona'                                   = sum(is.na(estaciones$zona)),
  'Tramos con tiempo | sin servicio en la punta'          = c(nrow(seg), sum(is.na(seg$min.am))),
  'Tiempo de tramo, min (p10 | p50 | p90)'                = round(quantile(seg$minutos, c(.1, .5, .9)), 1),
  'Pares sin camino'                                      = sum(!is.finite(c.min[row(c.min) != col(c.min)])),
  'Tiempo entre estaciones, min (p10 | p50 | p90)'        = round(quantile(c.min[row(c.min) != col(c.min)], c(.1, .5, .9)), 1),
  'Viaje + espera de los encuestados, min (p10 | p50 | p90)' = round(quantile(viaje, c(.1, .5, .9)), 1),
  'Desfase | ventana de salida (min del día)'             = c(desfase, salida),
  'Estaciones cerradas reasignadas'                       = nrow(cerradas),
  'EODI AM: encuestados descartados por abordar en una cerrada' = eodi[abordaje %in% cerradas$estacion, .N],
  'Grupos de destino: total | de más de una estación'     = c(max(estaciones$grupo), length(grupos.def)),
  'EODI AM: encuestas usadas | pares'                     = c(sum(y), sum(y > 0)),
  'Estaciones con encuesta AM | sin encuesta'             = c(sum(n.enc > 0), sum(n.enc == 0)),
  'Encuestas por estación encuestada (p10 | p50 | p90)'   = quantile(n.enc[n.enc > 0], c(.1, .5, .9)),
  'MOD: viajes por día en la ventana | fracción fuera de la red 2026' = c(round(sum(y.mod)), round(1 - sum(od.mod$v) / sum(mod$v), 3)),
  'MOD: estaciones de origen | grupos de destino'         = c(sum(rowSums(y.mod) > 0), max(estaciones$grupo.mod)),
  'Estación-días faltantes: entradas | salidas'           = c(sum(is.na(N)), sum(is.na(X))),
  'Estaciones con algún día faltante: entradas | salidas' = c(sum(colSums(is.na(N)) > 0), sum(colSums(is.na(X)) > 0)),
  'Estaciones con algún día en 0: entradas | salidas'     = c(sum(colSums(N == 0, na.rm = TRUE) > 0), sum(colSums(X == 0, na.rm = TRUE) > 0)),
  'Estaciones usadas en V5: entradas | salidas'           = c(ncol(completas(N)), ncol(completas(X))),
  'Días | entradas 4:00-9:00 por día (media)'             = c(length(dias), round(mean(rowSums(N, na.rm = TRUE)))),
  'Salidas en la ventana de salida por día (media)'       = round(mean(rowSums(X, na.rm = TRUE))),
  'F_ij: fracción que sale en la ventana (p10 | p50 | p90)' = round(quantile(F[row(F) != col(F)], c(.1, .5, .9)), 2),
  'Entradas por día según el día de la semana (lu…vi)'    = round(tapply(rowSums(N, na.rm = TRUE), dia.semana, mean)),
  'V5: varianza explicada por 1a componente, entradas | salidas (%)' = round(100 * c(pc1(N), pc1(X)), 1),
  'V5: correlación media entre estaciones, entradas | salidas'       = round(c(cor.media(N), cor.media(X)), 3),
  'V5: correlación entradas_i-salidas_j (p10 | p50 | p90)'           = round(quantile(r.NX, c(.1, .5, .9)), 3),
  'V5: CV entre días / CV Poisson (p10 | p50 | p90)'                  = round(quantile(cv.dias / cv.poiss, c(.1, .5, .9)), 1)
)
print(res)
raras <- function(M) colSums(is.na(M) | M == 0, na.rm = TRUE)
faltan <- which(raras(N) + raras(X) > 0)
print(estaciones[faltan, .(estacion, nombre, dias.raros.entradas = raras(N)[faltan], dias.raros.salidas = raras(X)[faltan],
                           mediana.entradas = apply(N, 2, median, na.rm = TRUE)[faltan],
                           mediana.salidas  = apply(X, 2, median, na.rm = TRUE)[faltan])])
print(cerradas[, .(estacion, nombre, destino, nombre.destino, km = round(km, 2))])
print(estaciones[, .N, by = zona][order(-N)])
print(estaciones[grupo.nombre %in% names(grupos.def), .(grupo.nombre, estacion, nombre)])
print(estaciones[sin.mod, .(estacion, nombre, grupo.mod.nombre)])

fwrite(res, file.path(dir.resultados, 'insumos_od_resumen.csv'))
fwrite(cerradas[, .(estacion, nombre, destino, nombre.destino, km)], file.path(dir.resultados, 'insumos_od_cerradas.csv'))
saveRDS(list(estaciones = estaciones, c.min = c.min, c.km = c.km, y = y, y.mod = y.mod, N = N, X = X, F = F,
             ventana = ventana, entrada = entrada, salida = salida, espera = espera, tramos = seg),
        file.path(dir.resultados, 'insumos_od_am.rds'))
