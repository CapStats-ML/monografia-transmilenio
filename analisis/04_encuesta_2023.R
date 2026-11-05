# Viajes en TransMilenio en la Encuesta de Movilidad 2023, cruzados con las estaciones del GTFS.
#  - EODH (hogares): abordaje codificado en d15 (solo en la base sin procesar); bajada en texto (d20)
#  - EODI (interceptación): estación de encuesta por coordenadas; salida y transbordo por nombre

source('analisis/00_configuracion.R')
library(readxl)
library(stringdist)

oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
red    <- unique(c(oferta$tramos$desde, oferta$tramos$hacia))

# Se cruzan contra todas las estaciones del GTFS (location_type 1), incluidas las que en 2026 no tienen
# servicio troncal, porque la encuesta es de 2023
estaciones <- as.data.table(leer.gtfs('stops.txt'))[location_type == '1',
  .(estacion = stop_id, nombre = stop_name, lat = as.numeric(stop_lat), lon = as.numeric(stop_lon))]

numero <- function(x) as.numeric(gsub(',', '.', gsub('.', '', trimws(x), fixed = TRUE), fixed = TRUE))

# Emparejamiento de nombres ---------------------------------------------------------------------

vacias <- c('estacion', 'estaciones', 'transmilenio', 'tm', 'troncal', 'de', 'del', 'la', 'el', 'en',
            'los', 'las', 'bogota', 'y', 'con', 'sobre', 'por', 'av', 'avenida', 'calle', 'cl', 'cll',
            'cra', 'kr', 'carrera')

limpiar <- function(x) {
  vapply(strsplit(normalizar(x), ' ', fixed = TRUE), function(w) {
    w[w == 'u'] <- 'universidad'
    w[w %in% c('1', '1a', '1ra', '1o')] <- 'primero'
    paste(w[!w %in% vacias], collapse = ' ')
  }, character(1))
}

base.nombre <- function(x) sub('\\s+[-–]\\s+.*$', '', x)   # quita el patrocinador: 'Calle 100 - Marketmedios'

estaciones[, `:=`(completa = limpiar(nombre), base = limpiar(base.nombre(nombre)))]
estaciones[, base.unica := ifelse(duplicated(base) | duplicated(base, fromLast = TRUE), NA, base)]
estaciones[, palabras := strsplit(completa, ' ', fixed = TRUE)]

alias <- c('recinto ferial' = '6106', 'simon bolivar' = '7105', 'madelena|madalena' = '7002')   # nombres de 2023
equiv <- c('12003' = '7111', '14003' = '9110', '3011' = '90007')   # estaciones con dos registros en el GTFS

emparejar <- function(texto, max.dist = 0.12) {
  t.comp <- limpiar(texto)
  t.base <- limpiar(base.nombre(texto))
  id <- metodo <- rep(NA_character_, length(texto))

  # 1. nombre idéntico (completo, o base si no la comparten dos estaciones)
  for (m in list(match(t.comp, estaciones$completa), match(t.base, estaciones$base.unica),
                 match(t.comp, estaciones$base.unica))) {
    nuevo <- is.na(id) & !is.na(m)
    id[nuevo] <- estaciones$estacion[m[nuevo]]; metodo[nuevo] <- 'exacto'
  }
  # 2. todas las palabras en una sola estación; 3. nombre de estación contenido en el texto
  for (i in which(is.na(id) & t.base != '')) {
    w  <- strsplit(t.base[i], ' ', fixed = TRUE)[[1]]
    c1 <- which(vapply(estaciones$palabras, function(p) all(w %in% p), logical(1)))
    if (length(c1) == 1) { id[i] <- estaciones$estacion[c1]; metodo[i] <- 'palabras'; next }
    c2 <- which(vapply(estaciones$base, function(k) nchar(k) >= 4 && grepl(paste0('\\b', k, '\\b'), t.comp[i]), logical(1)))
    if (length(c2)) { id[i] <- estaciones$estacion[c2[which.max(nchar(estaciones$base[c2]))]]; metodo[i] <- 'contenido' }
  }
  # 4. Jaro-Winkler
  falta <- which(is.na(id) & t.base != '')
  j <- amatch(t.base[falta], estaciones$base, method = 'jw', p = 0.1, maxDist = max.dist)
  id[falta] <- estaciones$estacion[j]; metodo[falta[!is.na(j)]] <- 'aproximado'

  for (k in names(alias)) { a <- grepl(k, t.comp); id[a] <- alias[[k]]; metodo[a] <- 'alias' }
  id <- ifelse(id %in% names(equiv), equiv[id], id)
  data.table(texto = texto, estacion = id, metodo = metodo)
}

# EODH ------------------------------------------------------------------------------------------

dir.crudo <- file.path(encuesta.dir, 'EODH', '04_Base de datos sin procesar')
etapas <- fread(file.path(dir.crudo, 'f. Modulo_Etapas.csv'), sep = ';', encoding = 'Latin-1', colClasses = 'character')
tm <- etapas[d13 == '1']   # d13 = 1: TransMilenio
tm[, fexp := numero(Fexp)]

# Dominio de d15 en el diccionario: el código y el nombre están a la derecha de la celda 'd15'
dic <- as.data.frame(read_excel(file.path(dir.crudo, 'g. Diccionario base de datos.xlsx'),
                                sheet = 'Dominios Gral', col_names = FALSE, col_types = 'text', .name_repair = 'minimal'))
d15 <- unique(rbindlist(lapply(seq_len(nrow(dic)), function(i) {
  r <- unlist(dic[i, ], use.names = FALSE); j <- which(r == 'd15')[1]
  if (is.na(j)) NULL else data.table(codigo = r[j + 1], nombre = r[j + 2])
}))[!is.na(codigo)])

tm[d15, on = c(d15 = 'codigo'), abordaje.nombre := i.nombre]
tm[emparejar(unique(tm[!d15 %in% c('200', '300')]$abordaje.nombre)), on = c(abordaje.nombre = 'texto'), abordaje := i.estacion]
bajada <- emparejar(unique(tm$d20))
tm[bajada, on = c(d20 = 'texto'), `:=`(bajada = i.estacion, bajada.metodo = i.metodo)]

# EODI ------------------------------------------------------------------------------------------

eodi <- as.data.table(read_excel(file.path(encuesta.dir, 'EODI', '04_Base datos',
                                           'a. Base de datos con factores de ponderacion y sin dobles conteos.xlsx'),
                                 sheet = 'BD', col_types = 'text'))
setnames(eodi, gsub(' ', '_', normalizar(names(eodi))))
brt <- eodi[categoria == 'BRT']
brt[, fexp := as.numeric(fexp_sin_dc)]

puntos <- unique(brt[, .(id_estacion, lat = as.numeric(latitud_estacion), lon = as.numeric(longitud_estacion))])
puntos[lon > 0, lon := -lon]   # un punto trae la longitud con el signo invertido
dist <- sapply(seq_len(nrow(estaciones)), function(k) haversine(puntos$lat, puntos$lon, estaciones$lat[k], estaciones$lon[k]))
puntos[, `:=`(estacion = estaciones$estacion[apply(dist, 1, which.min)], distancia.km = apply(dist, 1, min))]
puntos[distancia.km > 0.5, estacion := NA]
puntos[estacion %in% names(equiv), estacion := equiv[estacion]]
brt[puntos, on = 'id_estacion', abordaje := i.estacion]

salida <- emparejar(unique(brt$estacion_sale))
brt[salida, on = c(estacion_sale = 'texto'), salida := i.estacion]
brt[emparejar(unique(brt[!cual_estacion %in% c('Ninguna', 'N/A', NA)]$cual_estacion)),
    on = c(cual_estacion = 'texto'), transbordo := i.estacion]

# Resultados ------------------------------------------------------------------------------------

en.red <- function(x) !is.na(x) & x %in% red
pares  <- length(red) * (length(red) - 1)
od.h   <- tm[en.red(abordaje) & en.red(bajada) & abordaje != bajada]
od.i   <- brt[en.red(abordaje) & en.red(salida) & abordaje != salida]
transborda <- normalizar(brt$hara_transferencia) == 'si'

res <- resumen(
  'EODH: etapas en TM (muestra | expandidas)'   = c(nrow(tm), round(sum(tm$fexp, na.rm = TRUE))),
  'EODH: abordaje codificado (%)'               = round(100 * mean(!tm$d15 %in% c('200', '300', '')), 1),
  'EODH: abordaje cruzado | en la red (%)'      = round(100 * c(mean(!is.na(tm$abordaje)), mean(en.red(tm$abordaje))), 1),
  'EODH: bajada cruzada | en la red (%)'        = round(100 * c(mean(!is.na(tm$bajada)), mean(en.red(tm$bajada))), 1),
  'EODH: etapas con OD | pares distintos'       = c(nrow(od.h), uniqueN(od.h[, .(abordaje, bajada)])),
  'EODI: encuestas (muestra | expandidas)'      = c(nrow(brt), round(sum(brt$fexp, na.rm = TRUE))),
  'EODI: puntos | descartados (> 500 m)'        = c(nrow(puntos), sum(is.na(puntos$estacion))),
  'EODI: AM | PM'                               = c(sum(brt$periodo == 'AM'), sum(brt$periodo == 'PM')),
  'EODI: declara transbordo (%)'                = round(100 * mean(transborda, na.rm = TRUE), 1),
  'EODI: salida cruzada | en la red (%)'        = round(100 * c(mean(!is.na(brt$salida)), mean(en.red(brt$salida))), 1),
  'EODI: encuestas con OD | pares distintos'    = c(nrow(od.i), uniqueN(od.i[, .(abordaje, salida)])),
  'EODI: pares observados (% de los posibles)'  = round(100 * uniqueN(od.i[, .(abordaje, salida)]) / pares, 1),
  'EODI: encuestas por par (p50 | p90 | máx.)'  = quantile(od.i[, .N, by = .(abordaje, salida)]$N, c(.5, .9, 1))
)
print(res)

# Estaciones de 2023 sin servicio troncal en septiembre de 2026
cerradas <- rbind(brt[!is.na(abordaje) & !en.red(abordaje), .(estacion = abordaje, uso = 'EODI encuesta')],
                  brt[!is.na(salida) & !en.red(salida), .(estacion = salida, uso = 'EODI salida')],
                  tm[!is.na(bajada) & !en.red(bajada), .(estacion = bajada, uso = 'EODH bajada')])
cerradas <- dcast(cerradas[estaciones, on = 'estacion', nombre := i.nombre][, .N, by = .(nombre, uso)],
                  nombre ~ uso, value.var = 'N', fill = 0)
print(cerradas)

fwrite(res,      file.path(dir.resultados, 'encuesta_resumen.csv'))
fwrite(cerradas, file.path(dir.resultados, 'encuesta_estaciones_cerradas.csv'))
fwrite(tm[, .(KEY, PARENT_KEY, abordaje, bajada, bajada.metodo, fexp)], file.path(dir.resultados, 'eodh_etapas_tm.csv'))
fwrite(brt[, .(id_estacion, abordaje, salida, transbordo, periodo, sentido, tipo_vehiculo_servicio, utilizo_otro_medio,
               hara_transferencia, zat_origen, zat_destino, sexo, edad, estrato, fexp)],
       file.path(dir.resultados, 'eodi_brt.csv'))
