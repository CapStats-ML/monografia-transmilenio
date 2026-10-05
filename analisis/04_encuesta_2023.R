# ------------------- ENCUESTA DE MOVILIDAD 2023: VIAJES EN TRANSMILENIO (CAPÍTULO 4, SECCIONES 4.1 Y 4.2) ------------------
# Prepara y describe las dos partes de la encuesta que informan la matriz OD entre estaciones:
#
# - EODH (hogares): etapas en TransMilenio. La estación de abordaje viene codificada (d15) solo en
#   la base SIN procesar; la de bajada (d20) es texto libre y se empareja con los nombres de estación.
# - EODI (interceptación): encuestas a usuarios del BRT. La estación de encuesta se ubica por sus
#   coordenadas (estación del GTFS más cercana); la de salida y la de transbordo, por nombre.
#
# Requiere haber corrido 01_contexto_encuesta_2023.R (descarga la encuesta) y 02_gtfs_oferta.R.
# Salidas: analisis/resultados/eodh_etapas_tm.csv, eodi_brt.csv, eodi_estaciones.csv,
#          encuesta_nombres_sin_cruce.csv

source('analisis/00_configuracion.R')
library(readxl)
library(stringdist)

encabezado('ENCUESTA DE MOVILIDAD 2023')

oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
estaciones.red <- unique(c(oferta$tramos$desde, oferta$tramos$hacia))

# Candidatas: todas las ESTACIONES del GTFS (location_type = 1), no los paraderos zonales. Se
# incluyen las que en septiembre de 2026 no tienen servicio troncal (p. ej. estaciones de la Caracas
# cerradas por obras), porque la encuesta es de 2023 y las menciona; se marcan con en.red = FALSE.
paradas <- as.data.table(leer.gtfs('stops.txt'))
estaciones <- paradas[location_type == '1', .(estacion = stop_id, nombre = stop_name,
                                               lat = as.numeric(stop_lat), lon = as.numeric(stop_lon))]
estaciones[, en.red := estacion %in% estaciones.red]

numero <- function(x) as.numeric(gsub(',', '.', gsub('.', '', trimws(x), fixed = TRUE), fixed = TRUE))
nombres.limpios <- function(x) gsub(' ', '_', normalizar(x))

# ------------------------------------- EMPAREJAR NOMBRES DE ESTACIÓN ---------------------------------------------

# Palabras que no ayudan a identificar la estación ('estacion de transmilenio de la 100')
vacias <- c('estacion', 'estaciones', 'transmilenio', 'tm', 'troncal', 'de', 'del', 'la', 'el',
            'en', 'los', 'las', 'bogota', 'y', 'con', 'sobre', 'por', 'av', 'avenida', 'calle', 'cl',
            'cll', 'cra', 'kr', 'carrera')

limpiar <- function(x) {
  p <- strsplit(normalizar(x), ' ', fixed = TRUE)
  vapply(p, function(w) {
    w[w == 'u'] <- 'universidad'                       # 'U. Nacional'
    w[w %in% c('1', '1a', '1ra', '1o')] <- 'primero'   # 'Av. 1 Mayo'
    paste(w[!w %in% vacias], collapse = ' ')
  }, character(1))
}

# Muchas estaciones llevan el nombre de un patrocinador después de un guion
# ('Calle 100 - Marketmedios'), y la encuesta dice solo 'Calle 100': se compara también la base
base.nombre <- function(x) sub('\\s+[-\u2013]\\s+.*$', '', x)

estaciones[, completa := limpiar(nombre)]
estaciones[, base := limpiar(base.nombre(nombre))]
estaciones[, base.unica := ifelse(duplicated(base) | duplicated(base, fromLast = TRUE), NA, base)]
estaciones[, palabras := strsplit(completa, ' ', fixed = TRUE)]

emparejar <- function(texto, maxima.distancia = 0.12) {
  # Devuelve el id de estación del GTFS para cada texto, en este orden:
  #  1. nombre completo o base idénticos (la base solo si no la comparten dos estaciones)
  #  2. todas las palabras del texto están en el nombre de UNA sola estación
  #  3. el nombre de una estación aparece dentro del texto (direcciones largas)
  #  4. similitud de Jaro-Winkler con la base
  t.completa <- limpiar(texto)
  t.base     <- limpiar(base.nombre(texto))
  id <- rep(NA_character_, length(texto)); metodo <- rep(NA_character_, length(texto))

  for (candidato in list(match(t.completa, estaciones$completa), match(t.base, estaciones$base.unica),
                         match(t.completa, estaciones$base.unica))) {
    nuevo <- is.na(id) & !is.na(candidato)
    id[nuevo] <- estaciones$estacion[candidato[nuevo]]; metodo[nuevo] <- 'exacto'
  }

  for (i in which(is.na(id) & t.base != '')) {
    w <- strsplit(t.base[i], ' ', fixed = TRUE)[[1]]
    c1 <- which(vapply(estaciones$palabras, function(p) all(w %in% p), logical(1)))
    if (length(c1) == 1) { id[i] <- estaciones$estacion[c1]; metodo[i] <- 'palabras'; next }
    c2 <- which(vapply(estaciones$base, function(k) nchar(k) >= 4 &&
                         grepl(paste0('\\b', k, '\\b'), t.completa[i]), logical(1)))
    if (length(c2) > 0) {
      id[i] <- estaciones$estacion[c2[which.max(nchar(estaciones$base[c2]))]]; metodo[i] <- 'contenido'
    }
  }

  falta <- which(is.na(id) & t.base != '')
  j <- amatch(t.base[falta], estaciones$base, method = 'jw', p = 0.1, maxDist = maxima.distancia)
  id[falta] <- estaciones$estacion[j]
  metodo[falta[!is.na(j)]] <- 'aproximado'

  # Nombres viejos que usa la encuesta de 2023 y que el GTFS de 2026 ya no tiene
  for (k in names(alias)) {
    cambiar <- grepl(k, t.completa)
    id[cambiar] <- alias[[k]]; metodo[cambiar] <- 'alias'
  }

  # Estaciones con dos registros en el GTFS (plataformas de un mismo intercambio): se usa el de la red
  doble <- !is.na(id) & id %in% names(equivalentes)
  id[doble] <- equivalentes[id[doble]]

  data.table(texto = texto, estacion = id, metodo = metodo)
}

alias <- c('recinto ferial' = '6106',   # hoy Corferias
           'simon bolivar'  = '7105',   # hoy Movistar Arena
           'madelena|madalena' = '7002')  # C.C Paseo Villa Del Rio - Madelena

equivalentes <- c('12003' = '7111',     # Ricaurte (dos plataformas)
                  '14003' = '9110',     # Avenida Jiménez: Eje Ambiental -> Caracas
                  '3011'  = '90007')    # Suba - Calle 100 (registro viejo)

# ------------------------------------- EODH: ETAPAS EN TRANSMILENIO ---------------------------------------------

archivo.etapas <- file.path(encuesta.dir, 'EODH', '04_Base de datos sin procesar', 'f. Modulo_Etapas.csv')
archivo.dic    <- file.path(encuesta.dir, 'EODH', '04_Base de datos sin procesar', 'g. Diccionario base de datos.xlsx')

etapas <- fread(archivo.etapas, sep = ';', encoding = 'Latin-1', colClasses = 'character')
tm <- etapas[d13 == '1']                       # d13 = 1: TransMilenio
tm[, fexp := numero(Fexp)]

# DOMINIO de d15 (estación de abordaje) en el diccionario: fila con 'd15', código y nombre a la derecha
dominios <- as.data.frame(read_excel(archivo.dic, sheet = 'Dominios Gral', col_names = FALSE, col_types = 'text'))
d15 <- rbindlist(lapply(seq_len(nrow(dominios)), function(i) {
  r <- unlist(dominios[i, ], use.names = FALSE)
  j <- which(r == 'd15')
  if (length(j) == 0) NULL else data.table(codigo = r[j[1] + 1], nombre = r[j[1] + 2])
}))
d15 <- unique(d15[!is.na(codigo)])

tm[d15, on = c(d15 = 'codigo'), abordaje.nombre := i.nombre]
abordaje <- emparejar(unique(tm[!d15 %in% c('200', '300')]$abordaje.nombre))
tm[abordaje, on = c(abordaje.nombre = 'texto'), abordaje := i.estacion]

bajada <- emparejar(unique(tm$d20))
tm[bajada, on = c(d20 = 'texto'), `:=`(bajada = i.estacion, bajada.metodo = i.metodo)]

# ------------------------------------- EODI: INTERCEPTACIÓN EN EL BRT ---------------------------------------------

archivo.eodi <- file.path(encuesta.dir, 'EODI', '04_Base datos',
                          'a. Base de datos con factores de ponderacion y sin dobles conteos.xlsx')
eodi <- as.data.table(read_excel(archivo.eodi, sheet = 'BD', col_types = 'text'))
setnames(eodi, nombres.limpios(names(eodi)))
brt <- eodi[categoria == 'BRT']
brt[, fexp := as.numeric(fexp_sin_dc)]

# Estación de encuesta: la del GTFS más cercana a las coordenadas del punto
puntos <- unique(brt[, .(id_estacion, lat = as.numeric(latitud_estacion), lon = as.numeric(longitud_estacion))])
puntos[lon > 0, lon := -lon]   # TM_63 trae la longitud con el signo invertido
distancias <- sapply(seq_len(nrow(estaciones)), function(k)
  haversine(puntos$lat, puntos$lon, estaciones$lat[k], estaciones$lon[k]))
distancias <- matrix(distancias, nrow = nrow(puntos))   # puntos x estaciones
puntos[, estacion := estaciones$estacion[apply(distancias, 1, which.min)]]
puntos[, distancia.km := apply(distancias, 1, min)]
# Un punto a más de 500 m de cualquier estación tiene coordenadas erróneas: queda sin estación
puntos[distancia.km > 0.5, estacion := NA]
puntos[estacion %in% names(equivalentes), estacion := equivalentes[estacion]]
brt[puntos, on = 'id_estacion', `:=`(abordaje = i.estacion, distancia.km = i.distancia.km)]

salida <- emparejar(unique(brt$estacion_sale))
brt[salida, on = c(estacion_sale = 'texto'), `:=`(salida = i.estacion, salida.metodo = i.metodo)]

transbordo.textos <- unique(brt[!cual_estacion %in% c('Ninguna', 'N/A', NA)]$cual_estacion)
transbordo <- emparejar(transbordo.textos)
brt[transbordo, on = c(cual_estacion = 'texto'), transbordo := i.estacion]

# ------------------------------------- RESULTADOS ---------------------------------------------

total.pares <- length(estaciones.red) * (length(estaciones.red) - 1)
en.red <- function(x) !is.na(x) & x %in% estaciones.red

encabezado('EODH (hogares)')
resultado('Etapas en TransMilenio (muestra | expandidas)', c(nrow(tm), round(sum(tm$fexp, na.rm = TRUE))))
resultado('Con estación de abordaje codificada (%)', round(100 * mean(!tm$d15 %in% c('200', '300', '')), 1))
resultado('Abordaje cruzado: con una estación | con la red de 2026 (%)',
          round(100 * c(mean(!is.na(tm$abordaje)), mean(en.red(tm$abordaje))), 1))
resultado('Bajada cruzada: con una estación | con la red de 2026 (%)',
          round(100 * c(mean(!is.na(tm$bajada)), mean(en.red(tm$bajada))), 1))
resultado('Bajada por método: exacto | palabras | contenido | aproximado',
          sapply(c('exacto', 'palabras', 'contenido', 'aproximado'), function(m) sum(tm$bajada.metodo == m, na.rm = TRUE)))
completas.h <- tm[en.red(abordaje) & en.red(bajada) & abordaje != bajada]
resultado('Etapas con abordaje y bajada (OD completa)', nrow(completas.h))
resultado('Pares OD distintos observados | % de los pares posibles',
          c(uniqueN(completas.h[, .(abordaje, bajada)]), round(100 * uniqueN(completas.h[, .(abordaje, bajada)]) / total.pares, 1)))

encabezado('EODI (interceptación)')
resultado('Encuestas BRT (muestra | expandidas)', c(nrow(brt), round(sum(brt$fexp, na.rm = TRUE))))
resultado('Puntos de encuesta | estaciones asignadas', c(nrow(puntos), uniqueN(na.omit(puntos$estacion))))
resultado('Distancia punto-estación (km): mediana | p95', round(quantile(puntos$distancia.km, c(.5, .95)), 3))
resultado('Puntos a más de 500 m de una estación (descartados)', sum(puntos$distancia.km > 0.5))
print(puntos[distancia.km > 0.5])
resultado('Periodo AM | PM', c(sum(brt$periodo == 'AM'), sum(brt$periodo == 'PM')))
resultado('Declara transbordo (%)', round(100 * mean(normalizar(brt$hara_transferencia) == 'si', na.rm = TRUE), 1))
resultado('Salida cruzada: con una estación | con la red de 2026 (%)',
          round(100 * c(mean(!is.na(brt$salida)), mean(en.red(brt$salida))), 1))
resultado('Transbordo cruzado (% de quienes transbordan)',
          round(100 * mean(!is.na(brt[normalizar(hara_transferencia) == 'si']$transbordo)), 1))

# Estaciones que aparecen en la encuesta de 2023 pero no tienen servicio troncal en sep-2026
fuera <- rbind(brt[!is.na(abordaje) & !en.red(abordaje), .(estacion = abordaje, uso = 'EODI encuesta')],
               brt[!is.na(salida) & !en.red(salida), .(estacion = salida, uso = 'EODI salida')],
               tm[!is.na(bajada) & !en.red(bajada), .(estacion = bajada, uso = 'EODH bajada')])
fuera <- fuera[, .N, by = .(estacion, uso)]
fuera[estaciones, on = 'estacion', nombre := i.nombre]
cat('\nEstaciones de la encuesta sin servicio troncal en septiembre de 2026 (registros)\n')
print(dcast(fuera, nombre + estacion ~ uso, value.var = 'N', fill = 0))

completas.i <- brt[en.red(abordaje) & en.red(salida) & abordaje != salida]
resultado('Encuestas con OD completa', nrow(completas.i))
pares.i <- completas.i[, .N, by = .(abordaje, salida)]
resultado('Pares OD distintos observados | % de los pares posibles',
          c(nrow(pares.i), round(100 * nrow(pares.i) / total.pares, 1)))
resultado('Encuestas por par: mediana | p90 | máximo', quantile(pares.i$N, c(.5, .9, 1)))
resultado('Estaciones de salida AM vs PM: distintas en AM | en PM',
          c(uniqueN(completas.i[periodo == 'AM']$salida), uniqueN(completas.i[periodo == 'PM']$salida)))

sin.cruce <- rbind(
  bajada[is.na(estacion)][, .(fuente = 'EODH d20', texto)],
  salida[is.na(estacion)][, .(fuente = 'EODI estacion_sale', texto)],
  transbordo[is.na(estacion)][, .(fuente = 'EODI cual_estacion', texto)]
)
cat('\nNombres de la EODI sin cruzar (todos; revisar a mano)\n')
print(sin.cruce[fuente != 'EODH d20'])
cat('\nEjemplos de bajadas de la EODH sin cruzar (20 al azar)\n')
set.seed(1305)
print(sample(sin.cruce[fuente == 'EODH d20']$texto, min(20, nrow(sin.cruce[fuente == 'EODH d20']))))

# ------------------------------------- GUARDAR ---------------------------------------------

fwrite(tm[, .(KEY, PARENT_KEY, d15, abordaje.nombre, abordaje, d20, bajada, bajada.metodo, fexp)],
       file.path(dir.resultados, 'eodh_etapas_tm.csv'))
fwrite(brt[, .(id = .I, abordaje, salida, transbordo, periodo, hara_transferencia, zat_origen, zat_destino,
               estrato, fexp)], file.path(dir.resultados, 'eodi_brt.csv'))
fwrite(puntos, file.path(dir.resultados, 'eodi_estaciones.csv'))
fwrite(sin.cruce, file.path(dir.resultados, 'encuesta_nombres_sin_cruce.csv'))

cat('\nListo. Copia todo lo impreso desde la línea "==== ENCUESTA DE MOVILIDAD 2023 ====".\n')
