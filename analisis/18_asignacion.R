# Asignación por estrategias óptimas sin congestión, punta AM (cap. 5, §5.3; plan del 5 nov, C).
# Cesar decidió (5 nov) estrategias óptimas de Spiess y Florian (1989) y el código comercial como
# unidad de los contrafactuales. Sobre la red de estados del 17, para cada destino el algoritmo de
# estrategias.cpp da el costo esperado de cada origen, sus componentes y la probabilidad de usar cada
# arista. Sin congestión todo es lineal en lambda: flujos f = A lambda, horas-pasajero = sum lambda g.
# Demanda: la media posterior de lambda (09, variante b), que cuenta las entradas de 4:00 a 9:00, se
# lleva a la punta de 6:00 a 8:00 con la fracción de las entradas de cada estación en esas dos horas
# (conteos, 03), y se divide por dos para tener pasajeros por hora.
# Validación:
#  - transbordos esperados en los pares de la EODI de la mañana frente a los declarados, y estaciones
#    de transbordo, con sensibilidad a la penalidad;
#  - ocupación por bus de cada servicio en los puntos del FOV (mayo de 2026) que caen sobre la troncal,
#    frente a la carga asignada por bus en el mismo tramo y sentido.
# La capacidad de cada servicio sale del FOV (tipo de vehículo más observado: articulado 160,
# biarticulado 250, dual 80); los no observados se toman como articulados.
# Guarda asignacion_base.rds (costos, componentes, matriz de uso de aristas, flujos, capacidad),
# asignacion_resumen.csv, asignacion_transbordos.csv y asignacion_fov.csv. Requiere 03, 07, 09 y 17.

source('analisis/00_configuracion.R')
Rcpp::sourceCpp('analisis/estrategias.cpp')
library(Matrix)

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
red <- readRDS(file.path(dir.resultados, 'red_estados.rds'))
est <- ins$estaciones; n <- nrow(est)
prm <- red$parametros
penalidad <- get0('penalidad', ifnotfound = prm$penalidad)
oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))

a <- copy(red$aristas)
a[oferta$rutas, on = 'route_id', codigo := i.nombre]
V <- red$vertices$nombre
a[, `:=`(i0 = match(desde, V) - 1L, j0 = match(hacia, V) - 1L,
         frec = fifelse(tipo %in% c('abordaje', 'transbordo'), frecuencia, Inf))]
O <- match(paste0('O:', est$estacion), V) - 1L
D <- match(paste0('D:', est$estacion), V) - 1L

# Asigna con las aristas activas; devuelve matrices origen x destino y, si se pide, el uso de aristas
asignar <- function(activa = rep(TRUE, nrow(a)), penalidad, cargar = FALSE) {
  b <- a[activa]; idx <- which(activa)
  costo <- b$tiempo + fifelse(b$tipo == 'transbordo', penalidad, 0)
  M <- lapply(c('costo', 'vehiculo', 'espera', 'transbordos'), function(k) matrix(NA_real_, n, n))
  names(M) <- c('costo', 'vehiculo', 'espera', 'transbordos')
  trip <- list()
  for (j in seq_len(n)) {
    r <- sf_destino(b$i0, b$j0, costo, b$frec, b$tiempo * (b$tipo == 'recorrido'), b$tipo == 'transbordo',
                    length(V), prm$beta.espera * prm$eta, prm$eta, D[j], O, cargar)
    for (k in names(M)) M[[k]][, j] <- r[[k]]
    if (cargar && length(r$arista)) trip[[j]] <- data.table(arista = idx[r$arista], par = (j - 1) * n + r$origen, prob = r$prob)
  }
  for (k in names(M)) { diag(M[[k]]) <- NA; M[[k]][!is.finite(M$costo)] <- NA }
  if (cargar) {
    t <- rbindlist(trip)
    M$uso <- sparseMatrix(i = t$arista, j = t$par, x = t$prob, dims = c(nrow(a), n * n))   # par = (j - 1) n + i
  }
  M
}

# Demanda de la punta, pasajeros por hora --------------------------------------------------------

cuartos <- fread(file.path(dir.resultados, 'demanda_dia_cuarto.csv'), colClasses = list(character = 'estacion'))
fr <- cuartos[cuarto >= ins$entrada[1] & cuarto < ins$entrada[2], .(punta = sum(entradas[cuarto >= 360 & cuarto < 480]), total = sum(entradas)), by = estacion]
s <- fr$punta[match(est$estacion, fr$estacion)] / fr$total[match(est$estacion, fr$estacion)]
mat <- fread(file.path(dir.resultados, 'od_am_v2_matriz.csv'), colClasses = list(character = c('origen', 'destino')))
lam <- matrix(0, n, n, dimnames = list(est$estacion, est$estacion))
lam[cbind(mat$origen, mat$destino)] <- mat$lambda
lam.h <- lam * s / 2   # filas: fracción de las entradas de i entre 6:00 y 8:00

# Asignación base -------------------------------------------------------------------------------

base <- asignar(penalidad = penalidad, cargar = TRUE)
flujo <- as.numeric(base$uso %*% as.vector(lam.h))   # pasajeros por hora en cada arista
a[, flujo := flujo]
servido <- !is.na(base$costo)
tot <- function(M) sum((lam.h * M)[servido], na.rm = TRUE)
cap <- c(A = 160, B = 250, D = 80)

# Ocupación en los puntos del FOV ---------------------------------------------------------------

fov <- as.data.table(readxl::read_excel(file.path(dir.datos, 'tmsa_2026-ER-59281', 'FORMATO FOV_MAYO_2026..xlsx')))[!is.na(FECHA)]
setnames(fov, c('ESTACION O DIRECCIÒN', 'HORA DE PASO', 'TIPODEVEHICULO'), c('punto', 'hora', 'tipo'))
fov[, `:=`(codigo = sub('_.*', '', SERVICIO), min = 60 * as.integer(substr(hora, 1, 2)) + as.integer(substr(hora, 4, 5)))]
tipo.cod <- fov[, .N, by = .(codigo, tipo)][order(-N)][, .(tipo = tipo[1]), by = codigo]
a[tipo.cod, on = 'codigo', tipo.veh := i.tipo]
a[is.na(tipo.veh), tipo.veh := 'A']
a[, capacidad := cap[tipo.veh] * frecuencia]   # en las aristas de abordaje: pasajeros por minuto que ofrece la ruta

# Cada observación se ubica en el tramo de su servicio más cercano al punto con el mismo sentido
xy <- est[, .(estacion, lat, lon)]
rec <- a[tipo == 'recorrido'][, idx := which(a$tipo == 'recorrido')]
rec[, `:=`(v1 = sub('^R:[^:]+:', '', desde), v2 = sub('^R:[^:]+:', '', hacia))]
rec[xy, on = c(v1 = 'estacion'), `:=`(lat1 = i.lat, lon1 = i.lon)]
rec[xy, on = c(v2 = 'estacion'), `:=`(lat2 = i.lat, lon2 = i.lon)]
dist.tramo <- function(px, py, x1, y1, x2, y2) {   # metros, proyección local
  k <- 111320; cx <- cos(py * pi / 180)
  ax <- (x1 - px) * k * cx; ay <- (y1 - py) * k; bx <- (x2 - px) * k * cx; by <- (y2 - py) * k
  dx <- bx - ax; dy <- by - ay; t <- pmin(1, pmax(0, -(ax * dx + ay * dy) / pmax(dx^2 + dy^2, 1e-9)))
  sqrt((ax + t * dx)^2 + (ay + t * dy)^2)
}
sentido.ok <- function(sentido, dlon, dlat) switch(sentido,
  'OCCIDENTE-ORIENTE' = dlon > 0, 'ORIENTE-OCCIDENTE' = dlon < 0,
  'SUR-NORTE' = dlat > 0, 'NORTE-SUR' = dlat < 0, rep(FALSE, length(dlon)))
# La ocupación del FOV es el extremo superior de su categoría (20 %, 40 %, ..., 100 % de la capacidad);
# se calcula también con el punto medio (10 %, 30 %, ..., 90 %)
fov[, capacidad := cap[tipo]]
obs <- fov[min >= 360 & min < 480, .(pasos = .N, ocupacion = mean(Ocupacion), ocupacion.media = mean(Ocupacion - 0.1 * capacidad),
                                     llenos = mean(PerOcup == 1), dias = uniqueN(FECHA), X = X[1], Y = Y[1]),
           by = .(punto, SENTIDO, codigo)]
ubicar <- function(k) {
  r <- rec[codigo == obs$codigo[k]]
  if (!nrow(r)) return(NA_integer_)
  d <- dist.tramo(obs$X[k], obs$Y[k], r$lon1, r$lat1, r$lon2, r$lat2)
  ok <- sentido.ok(obs$SENTIDO[k], r$lon2 - r$lon1, r$lat2 - r$lat1) & d < 300
  if (!any(ok)) NA_integer_ else r$idx[ok][which.min(d[ok])]
}
obs[, arista := vapply(seq_len(.N), ubicar, integer(1))]
obs <- obs[!is.na(arista)]
obs[, flujo := a$flujo[arista]]
# buses por hora de la ruta en el tramo: los de su arista de abordaje en la estación de partida
ab <- a[tipo == 'abordaje', .(hacia, frecuencia)]
obs[, buses.h := 60 * ab$frecuencia[match(a$desde[arista], ab$hacia)]]
obs[, `:=`(buses.obs.h = pasos / (2 * dias), carga.bus = flujo / buses.h)]
# Por punto y sentido: pasajeros por hora observados (servicios troncales del GTFS) y asignados
puntos <- obs[, .(servicios = .N, observados = sum(ocupacion * pasos) / (2 * dias[1]),
                  observados.media = sum(ocupacion.media * pasos) / (2 * dias[1]), asignados = sum(flujo),
                  llenos = weighted.mean(llenos, pasos), buses.obs = sum(buses.obs.h), buses.gtfs = sum(buses.h)), by = .(punto, SENTIDO)]
puntos[, `:=`(cociente = asignados / observados, cociente.media = asignados / observados.media)]

# Transbordos frente a la EODI -------------------------------------------------------------------

eodi <- fread(file.path(dir.resultados, 'eodi_brt.csv'), encoding = 'UTF-8',
              colClasses = list(character = c('id_estacion', 'abordaje', 'salida', 'transbordo')))[
  periodo == 'AM' & abordaje %in% est$estacion & salida %in% est$estacion & abordaje != salida]
eodi[, `:=`(i = match(abordaje, est$estacion), j = match(salida, est$estacion), declara = transbordo %in% est$estacion)]
w <- eodi[, .N, by = .(i, j)]
trans.eodi <- function(M) w[, sum(N * M$transbordos[cbind(i, j)], na.rm = TRUE) / sum(N[!is.na(M$transbordos[cbind(i, j)])])]
sens <- rbindlist(lapply(c(0, 5, 10, 15, 20), function(pe) {
  M <- if (pe == penalidad) base else asignar(penalidad = pe)
  data.table(penalidad = pe, transbordos_por_viaje = trans.eodi(M),
             transbordos_lambda = tot(M$transbordos) / sum(lam.h[servido]))
}))
sens[, declarado := mean(eodi$declara)]

# Estaciones de transbordo: uso esperado de las aristas de transbordo en los pares de la EODI
peso <- numeric(n * n); peso[(w$j - 1) * n + w$i] <- w$N
uso.t <- as.numeric(base$uso %*% peso)
est.t <- a[, .(estacion = sub('^A:', '', desde), x = uso.t)][grepl('^A:', a$desde) & a$tipo == 'transbordo'][, .(predichas = sum(x)), by = estacion]
decl <- eodi[declara == TRUE, .(declaradas = .N), by = .(estacion = transbordo)]
comp <- merge(decl, est.t, by = 'estacion', all = TRUE)
comp[is.na(declaradas), declaradas := 0]; comp[is.na(predichas), predichas := 0]
comp[, `:=`(declaradas = 100 * declaradas / sum(declaradas), predichas = 100 * predichas / sum(predichas))]
comp[est, on = 'estacion', nombre := i.nombre]

# Resumen ---------------------------------------------------------------------------------------

resumen <- data.table(
  cifra = c('viajes_hora', 'viajes_hora_sin_servicio', 'costo_medio', 'vehiculo_medio', 'espera_media',
            'transbordos_por_viaje', 'penalidad', 'eodi_transbordos_predichos', 'eodi_declara',
            'fov_observaciones', 'fov_puntos', 'fov_puntos_sentido', 'fov_cor_log_carga_bus', 'fov_cor_log_buses',
            'fov_cociente_buses_mediano', 'fov_cociente_total', 'fov_cociente_total_media', 'fov_cociente_mediano',
            'fov_cociente_mediano_media', 'fov_cor_log_puntos', 'fov_llenos'),
  valor = c(sum(lam.h), sum(lam.h[!servido]), tot(base$costo) / sum(lam.h[servido]), tot(base$vehiculo) / sum(lam.h[servido]),
            tot(base$espera) / sum(lam.h[servido]), tot(base$transbordos) / sum(lam.h[servido]), penalidad,
            trans.eodi(base), mean(eodi$declara), nrow(obs), uniqueN(obs$punto), nrow(puntos),
            obs[carga.bus > 0, cor(log(carga.bus), log(ocupacion))],
            obs[, cor(log(buses.h), log(buses.obs.h))], obs[, median(buses.obs.h / buses.h)],
            puntos[, sum(asignados) / sum(observados)], puntos[, sum(asignados) / sum(observados.media)],
            median(puntos$cociente), median(puntos$cociente.media), puntos[, cor(log(asignados), log(observados))],
            obs[, weighted.mean(llenos, pasos)]))
print(resumen, digits = 4)
cat('\nSensibilidad de los transbordos a la penalidad\n'); print(sens, digits = 3)
cat('\nEstaciones de transbordo (%)\n'); print(comp[order(-declaradas)][1:12, .(nombre, declaradas = round(declaradas, 1), predichas = round(predichas, 1))])
cat('\nFOV por punto y sentido: pasajeros por hora observados y asignados\n')
print(puntos[order(cociente)], digits = 3)

saveRDS(list(costo = base$costo, vehiculo = base$vehiculo, espera = base$espera, transbordos = base$transbordos,
             uso = base$uso, aristas = a, lambda.hora = lam.h, fraccion.punta = s, penalidad = penalidad, capacidad = cap),
        file.path(dir.resultados, 'asignacion_base.rds'))
fwrite(resumen, file.path(dir.resultados, 'asignacion_resumen.csv'))
fwrite(sens, file.path(dir.resultados, 'asignacion_transbordos.csv'))
fwrite(obs, file.path(dir.resultados, 'asignacion_fov.csv'))
fwrite(puntos, file.path(dir.resultados, 'asignacion_fov_puntos.csv'))
