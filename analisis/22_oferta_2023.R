# Rutas directas en 2023 para los pares de la EODI de la mañana (cap. 6, §6.1). La EODI se recogió de
# finales de marzo a finales de mayo de 2023; el GTFS más cercano que publica TMSA es el del 1 de
# octubre de 2023. Se comprueba si los encuestados que declaran un viaje directo, en pares sin ruta
# directa en 2026, sí la tenían en 2023. Ruta directa: algún viaje troncal de día hábil que pasa por
# la estación de entrada entre las 6:00 y las 8:00 y después por la de salida (como en el 17).
# Guarda oferta_2023_eodi.csv. Requiere 02, 04 y 07.

source('analisis/00_configuracion.R')

url.2023 <- 'https://storage.googleapis.com/gtfs-estaticos/GTFS-2023-10-01.zip'
zip.2023 <- file.path(dir.datos, 'gtfs', 'GTFS_20231001.zip')
dir.2023 <- file.path(dir.datos, 'gtfs', '20231001')
descargar(url.2023, zip.2023)
if (!file.exists(file.path(dir.2023, 'stop_times.txt'))) unzip(zip.2023, exdir = dir.2023)
leer <- function(a) fread(file.path(dir.2023, a), colClasses = 'character', encoding = 'UTF-8')

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds')); red <- ins$estaciones$estacion
routes <- leer('routes.txt')[agency_id == '1']   # agency 1: troncal
cal    <- leer('calendar.txt')
trips  <- leer('trips.txt')[route_id %in% routes$route_id & service_id %in% cal[wednesday == '1', service_id]]
stops  <- leer('stops.txt')
st <- fread(file.path(dir.2023, 'stop_times.txt'), select = c('trip_id', 'departure_time', 'stop_id', 'stop_sequence'),
            colClasses = 'character')[trip_id %in% trips$trip_id]
st[, `:=`(stop_sequence = as.integer(stop_sequence), t = a.segundos(departure_time))]
# En 2023 la estación es ESTACION_<código>, con el mismo código de 2026
stops[, estacion := sub('^ESTACION_', '', ifelse(parent_station == '', stop_id, parent_station))]
st[stops, on = 'stop_id', estacion := i.estacion]
st[trips, on = 'trip_id', route_id := i.route_id]
setorder(st, trip_id, stop_sequence)

pares.directos <- function(s) {
  s <- s[estacion %in% red, .(trip_id, estacion, t)][, k := seq_len(.N), by = trip_id]
  p <- merge(s, s, by = 'trip_id', allow.cartesian = TRUE)[k.x < k.y & t.x >= 6 * 3600 & t.x < 8 * 3600]
  unique(p[, paste(estacion.x, estacion.y)])
}
dir.23 <- pares.directos(st)
oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
dir.26 <- pares.directos(oferta$st[trip_id %in% oferta$viajes[habil == TRUE]$trip_id])

eodi <- fread(file.path(dir.resultados, 'eodi_brt.csv'), encoding = 'UTF-8',
              colClasses = list(character = c('id_estacion', 'abordaje', 'salida', 'transbordo')))[
  periodo == 'AM' & abordaje %in% red & salida %in% red & abordaje != salida]
eodi[, `:=`(declara = transbordo %in% red, declara.alguna = transbordo != '' & !is.na(transbordo),
            directa.2023 = paste(abordaje, salida) %in% dir.23, directa.2026 = paste(abordaje, salida) %in% dir.26)]

cat('Estaciones de la red de 2026 sin servicio troncal en el GTFS de 2023:',
    ins$estaciones[!estacion %in% st$estacion]$nombre, '\n')
cat(sprintf('Rutas troncales con viajes de día hábil: %d (%d códigos)\n', uniqueN(st$route_id),
            uniqueN(routes[route_id %in% st$route_id]$route_short_name)))
cat(sprintf('Pares con ruta directa en la punta: 2023 %d, 2026 %d, en los dos %d\n',
            length(dir.23), length(dir.26), length(intersect(dir.23, dir.26))))
tab <- eodi[, .(encuestas = .N, proporcion = .N / nrow(eodi), declara = mean(declara),
                declara_alguna = mean(declara.alguna)), by = .(directa.2023, directa.2026)][order(directa.2023, directa.2026)]
print(tab, digits = 3)
cat(sprintf('Sin ruta directa: 2023 %.3f, 2026 %.3f. Declaran transbordo: %.3f (%.3f contando estaciones fuera de la red de 2026)\n',
            mean(!eodi$directa.2023), mean(!eodi$directa.2026), mean(eodi$declara), mean(eodi$declara.alguna)))
fwrite(tab, file.path(dir.resultados, 'oferta_2023_eodi.csv'))
