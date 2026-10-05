# ------------------- OFERTA TRONCAL A PARTIR DEL GTFS (CAPÍTULO 4, SECCIONES 4.1 Y 4.3) ------------------
# Describe la oferta de la red troncal en el GTFS del 30-sep-2026 (ver 00_configuracion.R):
#
# - rutas, viajes por tipo de día, patrones de parada (variantes) por ruta
# - frecuencia e intervalo en la punta de la mañana, duración de los viajes
# - perfil de viajes por hora en día hábil (figura)
# - tramos entre estaciones consecutivas: cuántos, autolazos, tramos largos (expresos)
#
# A diferencia de 'graph building.R' (datajam3), los tramos se arman VIAJE POR VIAJE. Así cada
# variante de una ruta aporta su propia secuencia y no se mezclan paradas de variantes distintas.
#
# Salidas: analisis/resultados/oferta_rutas.csv, oferta_tramos.csv, oferta_por_hora.csv,
#          oferta_troncal.rds (lo usa 05_caracterizacion_red.R) y monografia/figuras/viajes_por_hora.pdf
#
# Tarda unos minutos la primera vez: descarga el GTFS (~117 MB) y descomprime stop_times (~540 MB).

source('analisis/00_configuracion.R')

encabezado('GTFS: OFERTA TRONCAL')

# ------------------------------------- CARGA DE DATOS ---------------------------------------------

descargar(gtfs.url, gtfs.zip)
archivo.st <- file.path(gtfs.dir, 'stop_times.txt')
if (!file.exists(archivo.st)) unzip(gtfs.zip, files = 'stop_times.txt', exdir = gtfs.dir)

routes   <- as.data.table(leer.gtfs('routes.txt'))
trips    <- as.data.table(leer.gtfs('trips.txt'))
stops    <- as.data.table(leer.gtfs('stops.txt'))
calendar <- as.data.table(leer.gtfs('calendar.txt'))

# FILTER -> solo servicios troncales (agency_id 1 = Transmilenio-Troncal en agency.txt)
routes <- routes[agency_id == '1']
trips  <- trips[route_id %in% routes$route_id]

# Servicios activos un miércoles = día hábil típico
servicio.habil <- calendar[wednesday == '1', service_id]

st <- fread(archivo.st, select = c('trip_id', 'departure_time', 'stop_id', 'stop_sequence'),
            colClasses = 'character')
st <- st[trip_id %in% trips$trip_id]
st[, stop_sequence := as.integer(stop_sequence)]
st[, t := a.segundos(departure_time)]

# JOIN -> los stop_id son vagones; se usa la estación (parent_station) como nodo
stops[, estacion := ifelse(parent_station == '', stop_id, parent_station)]
st[stops, on = 'stop_id', estacion := i.estacion]
st[trips, on = 'trip_id', `:=`(route_id = i.route_id, service_id = i.service_id)]

estaciones <- stops[stop_id == estacion, .(estacion, nombre = stop_name,
                                           lat = as.numeric(stop_lat), lon = as.numeric(stop_lon))]

setorder(st, trip_id, stop_sequence)
st[, siguiente := shift(estacion, type = 'lead'), by = trip_id]

# ------------------------------------- VIAJES Y RUTAS ---------------------------------------------

viajes <- st[, .(patron    = paste(estacion, collapse = '>'),
                 n.paradas = .N,
                 inicio    = t[1],
                 duracion  = (t[.N] - t[1]) / 60),
             by = .(trip_id, route_id, service_id)]
viajes[, habil := service_id %in% servicio.habil]

rutas <- viajes[habil == TRUE, .(
  patrones         = uniqueN(patron),
  viajes.habil     = .N,
  viajes.pico      = sum(inicio >= 6 * 3600 & inicio < 8 * 3600),   # salidas entre 6:00 y 7:59
  paradas.mediana  = as.numeric(median(n.paradas)),   # median() de enteros puede dar entero o decimal
  duracion.mediana = as.numeric(median(duracion))
), by = route_id]
rutas[, frecuencia.pico := viajes.pico / 2]                              # buses por hora
rutas[, intervalo.pico  := ifelse(frecuencia.pico > 0, 60 / frecuencia.pico, NA)]
rutas[routes, on = 'route_id', nombre := i.route_short_name]
setcolorder(rutas, c('route_id', 'nombre'))

por.hora <- viajes[habil == TRUE, .(viajes = .N), by = .(hora = floor(inicio / 3600))][order(hora)]

# ------------------------------------- TRAMOS ---------------------------------------------

# Autolazos: dos paradas consecutivas de un viaje en la misma estación (dos vagones)
autolazos <- st[!is.na(siguiente) & siguiente == estacion]

tramos <- st[!is.na(siguiente) & siguiente != estacion & service_id %in% servicio.habil,
             .(viajes = .N, rutas = uniqueN(route_id)),
             by = .(desde = estacion, hacia = siguiente)]
tramos[estaciones, on = c(desde = 'estacion'), `:=`(lat1 = i.lat, lon1 = i.lon)]
tramos[estaciones, on = c(hacia = 'estacion'), `:=`(lat2 = i.lat, lon2 = i.lon)]
tramos[, km := haversine(lat1, lon1, lat2, lon2)]

estaciones.red <- unique(c(tramos$desde, tramos$hacia))

# ------------------------------------- RESULTADOS ---------------------------------------------

resultado('Rutas troncales en routes.txt', nrow(routes))
resultado('Viajes troncales (todos los días)', nrow(viajes))
resultado('Viajes por service_id', paste(names(table(viajes$service_id)), table(viajes$service_id), sep = ':'))
resultado('Viajes en día hábil', sum(viajes$habil))
resultado('Rutas con servicio en día hábil', nrow(rutas))
resultado('Rutas con más de un patrón de paradas', sum(rutas$patrones > 1))
resultado('Patrones por ruta: mediana | máximo', c(median(rutas$patrones), max(rutas$patrones)))
resultado('Paradas por viaje: mediana | p5 | p95', quantile(viajes$n.paradas, c(.5, .05, .95)))
resultado('Duración del viaje (min): mediana | p5 | p95', round(quantile(viajes$duracion, c(.5, .05, .95)), 1))
resultado('Rutas con servicio en punta AM (6-8 h)', sum(rutas$viajes.pico > 0))
resultado('Intervalo en punta AM (min): mediana | p10 | p90',
          round(quantile(rutas$intervalo.pico, c(.5, .1, .9), na.rm = TRUE), 1))
resultado('Buses por hora en punta AM, total red', sum(rutas$frecuencia.pico))
resultado('Hora con más salidas (día hábil)', por.hora[which.max(viajes), paste0(hora, ' h: ', viajes)])
resultado('Estaciones en la red de tramos', length(estaciones.red))
resultado('Tramos dirigidos (día hábil)', nrow(tramos))
resultado('Autolazos (filas | viajes | rutas)', c(nrow(autolazos), uniqueN(autolazos$trip_id), uniqueN(autolazos$route_id)))
resultado('Longitud de tramo (km): mediana | p90 | máximo', round(quantile(tramos$km, c(.5, .9, 1)), 2))
resultado('Tramos de más de 5 km | más de 10 km', c(sum(tramos$km > 5), sum(tramos$km > 10)))
resultado('Rutas por tramo: media | máximo', c(round(mean(tramos$rutas), 2), max(tramos$rutas)))

cat('\nRutas con bucles en el grafo de datajam3 (A60 y 5): patrones de parada en día hábil\n')
print(rutas[nombre %in% c('A60', '5'), .(nombre, route_id, patrones, viajes.habil, paradas.mediana)])

cat('\nLos 5 tramos más largos\n')
largos <- tramos[order(-km)][1:5]
largos[estaciones, on = c(desde = 'estacion'), nombre.desde := i.nombre]
largos[estaciones, on = c(hacia = 'estacion'), nombre.hacia := i.nombre]
print(largos[, .(nombre.desde, nombre.hacia, km = round(km, 1), rutas, viajes)])

# ------------------------------------- GUARDAR ---------------------------------------------

fwrite(rutas,    file.path(dir.resultados, 'oferta_rutas.csv'))
fwrite(tramos,   file.path(dir.resultados, 'oferta_tramos.csv'))
fwrite(por.hora, file.path(dir.resultados, 'oferta_por_hora.csv'))
saveRDS(list(tramos = tramos, estaciones = estaciones, viajes = viajes, rutas = rutas, st = st),
        file.path(dir.resultados, 'oferta_troncal.rds'))

pdf(file.path(dir.figuras, 'viajes_por_hora.pdf'), width = 7, height = 3.5)
par(mar = c(4, 4.5, 1, 1))
barplot(por.hora$viajes, names.arg = por.hora$hora, col = 'grey40', border = NA,
        xlab = 'Hora de salida', ylab = 'Viajes programados', las = 1)
dev.off()

cat('\nListo. Copia todo lo impreso desde la línea "==== GTFS: OFERTA TRONCAL ====".\n')
