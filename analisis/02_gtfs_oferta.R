# Oferta troncal a partir del GTFS: rutas, frecuencias, viajes por hora y tramos entre estaciones.
# La red se construye viaje por viaje, para no unir paradas de variantes distintas de una ruta.

source('analisis/00_configuracion.R')

descargar(gtfs.url, gtfs.zip)
arch.st <- file.path(gtfs.dir, 'stop_times.txt')
if (!file.exists(arch.st)) unzip(gtfs.zip, files = 'stop_times.txt', exdir = gtfs.dir)

routes   <- as.data.table(leer.gtfs('routes.txt'))[agency_id == '1']     # agency 1: troncal
trips    <- as.data.table(leer.gtfs('trips.txt'))[route_id %in% routes$route_id]
stops    <- as.data.table(leer.gtfs('stops.txt'))
calendar <- as.data.table(leer.gtfs('calendar.txt'))
serv.habil <- calendar[wednesday == '1', service_id]

st <- fread(arch.st, select = c('trip_id', 'departure_time', 'stop_id', 'stop_sequence'), colClasses = 'character')
st <- st[trip_id %in% trips$trip_id]
st[, `:=`(stop_sequence = as.integer(stop_sequence), t = a.segundos(departure_time))]

# stop_id es el vagón; el nodo de la red es la estación
stops[, estacion := ifelse(parent_station == '', stop_id, parent_station)]
st[stops, on = 'stop_id', estacion := i.estacion]
st[trips, on = 'trip_id', `:=`(route_id = i.route_id, service_id = i.service_id)]
setorder(st, trip_id, stop_sequence)
st[, siguiente := shift(estacion, type = 'lead'), by = trip_id]

estaciones <- stops[stop_id == estacion, .(estacion, nombre = stop_name,
                                           lat = as.numeric(stop_lat), lon = as.numeric(stop_lon))]

# Viajes y rutas ------------------------------------------------------------------------------

viajes <- st[, .(patron = paste(estacion, collapse = '>'), n.paradas = .N,
                 inicio = t[1], duracion = (t[.N] - t[1]) / 60),
             by = .(trip_id, route_id, service_id)]
viajes[, habil := service_id %in% serv.habil]

rutas <- viajes[habil == TRUE, .(patrones    = uniqueN(patron),
                                 viajes      = .N,
                                 viajes.pico = sum(inicio >= 6 * 3600 & inicio < 8 * 3600),
                                 paradas     = as.numeric(median(n.paradas)),
                                 duracion    = as.numeric(median(duracion))),
                by = route_id]
rutas[, intervalo.pico := ifelse(viajes.pico > 0, 120 / viajes.pico, NA)]   # minutos, 6:00-8:00
rutas[routes, on = 'route_id', nombre := i.route_short_name]

por.hora <- viajes[habil == TRUE, .(viajes = .N), by = .(hora = floor(inicio / 3600))][order(hora)]

# Tramos ---------------------------------------------------------------------------------------

autolazos <- st[siguiente == estacion]   # dos vagones consecutivos de la misma estación

tramos <- st[!is.na(siguiente) & siguiente != estacion & service_id %in% serv.habil,
             .(viajes = .N, rutas = uniqueN(route_id)), by = .(desde = estacion, hacia = siguiente)]
tramos[estaciones, on = c(desde = 'estacion'), `:=`(lat1 = i.lat, lon1 = i.lon)]
tramos[estaciones, on = c(hacia = 'estacion'), `:=`(lat2 = i.lat, lon2 = i.lon)]
tramos[, km := haversine(lat1, lon1, lat2, lon2)]

# Resultados -----------------------------------------------------------------------------------

res <- resumen(
  'Rutas troncales'                    = nrow(routes),
  'Viajes: hábil | sábado | domingo'   = as.vector(table(viajes$service_id)[c('1', '2', '4')]),
  'Rutas con más de un patrón'         = sum(rutas$patrones > 1),
  'Patrones por ruta (máx.)'           = max(rutas$patrones),
  'Paradas por viaje (p50 | p5 | p95)' = quantile(viajes$n.paradas, c(.5, .05, .95)),
  'Duración, min (p50 | p5 | p95)'     = round(quantile(viajes$duracion, c(.5, .05, .95))),
  'Rutas en punta AM'                  = sum(rutas$viajes.pico > 0),
  'Intervalo punta AM (p50 | p10 | p90)' = round(quantile(rutas$intervalo.pico, c(.5, .1, .9), na.rm = TRUE), 1),
  'Buses por hora en punta AM'         = sum(rutas$viajes.pico) / 2,
  'Hora con más salidas'               = por.hora[which.max(viajes), c(hora, viajes)],
  'Estaciones | tramos'                = c(uniqueN(c(tramos$desde, tramos$hacia)), nrow(tramos)),
  'Autolazos (viajes | rutas)'         = c(uniqueN(autolazos$trip_id), uniqueN(autolazos$route_id)),
  'Tramo, km (p50 | p90 | máx.)'       = round(quantile(tramos$km, c(.5, .9, 1)), 2),
  'Tramos > 5 km | > 10 km'            = c(sum(tramos$km > 5), sum(tramos$km > 10)),
  'Rutas por tramo (media | máx.)'     = c(round(mean(tramos$rutas), 2), max(tramos$rutas))
)
print(res)

fwrite(res,    file.path(dir.resultados, 'oferta_resumen.csv'))
fwrite(rutas,  file.path(dir.resultados, 'oferta_rutas.csv'))
fwrite(tramos, file.path(dir.resultados, 'oferta_tramos.csv'))
saveRDS(list(tramos = tramos, estaciones = estaciones, viajes = viajes, rutas = rutas, st = st),
        file.path(dir.resultados, 'oferta_troncal.rds'))

pdf(file.path(dir.figuras, 'viajes_por_hora.pdf'), width = 7, height = 3.5)
par(mar = c(4, 4.5, 1, 1))
barplot(por.hora$viajes, names.arg = por.hora$hora, col = 'grey40', border = NA, las = 1,
        xlab = 'Hora de salida', ylab = 'Viajes programados')
dev.off()
