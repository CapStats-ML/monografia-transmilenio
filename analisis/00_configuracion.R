# ------------------- CONFIGURACIÓN COMÚN DE LOS SCRIPTS DE ANÁLISIS ------------------
# Todos los scripts de analisis/ hacen source() de este archivo. Correr parado en la carpeta
# raíz del proyecto (por ejemplo, abriendo un proyecto de RStudio ahí).
#
# Paquetes: dplyr, data.table, igraph, readxl, stringdist. Instalar una vez con
#   install.packages(c('dplyr', 'data.table', 'igraph', 'readxl', 'stringdist'))

suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)   # fread: stop_times.txt pesa ~540 MB
  library(igraph)
})

# ------------------------------------- RUTAS ---------------------------------------------

dir.datos      <- 'datos'
dir.resultados <- file.path('analisis', 'resultados')
dir.figuras    <- file.path('monografia', 'figuras')

for (d in c(dir.datos, dir.resultados, dir.figuras)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------- FUENTES ---------------------------------------------

# GTFS de TRANSMILENIO S.A. TMSA publica una versión casi diaria en este mismo bucket. Se usa la
# del 30-sep-2026 para que la oferta coincida con el periodo de los conteos (días hábiles de
# septiembre de 2026). La del 27-jul-2026 que usaba datajam3 no incluye el corredor Av. Cali Sur
# (Tibanica, Laureles, Islandia), que empezó a operar en agosto de 2026.
gtfs.fecha <- '20260930'
gtfs.url   <- sprintf('https://storage.googleapis.com/gtfs-estaticos/GTFS_%s.zip', gtfs.fecha)
gtfs.zip   <- file.path(dir.datos, 'gtfs', sprintf('GTFS_%s.zip', gtfs.fecha))
gtfs.dir   <- file.path(dir.datos, 'gtfs', gtfs.fecha)   # aquí se descomprime stop_times.txt

# Entradas y salidas por estación, torniquete y 15 minutos. Los archivos diarios siguen un patrón
# fijo, así que no hace falta la lista de URL de datajam3 (el repositorio ya no es público).
salidas.url <- function(fecha) {
  sprintf('https://storage.googleapis.com/validaciones_tmsa/Salidas/salidas%s.zip', format(fecha, '%Y%m%d'))
}

# Encuesta de Movilidad 2023 (ver analisis/01_contexto_encuesta_2023.R, que la descarga)
encuesta.dir <- file.path(dir.datos, 'encuesta_movilidad_2023', '2.PublicacionSIMUR')

# ------------------------------------- UTILIDADES ---------------------------------------------

descargar <- function(url, destino) {
  # Descarga solo si el archivo no existe todavía
  if (!file.exists(destino)) {
    dir.create(dirname(destino), recursive = TRUE, showWarnings = FALSE)
    options(timeout = 1800)
    download.file(url, destino, mode = 'wb', quiet = TRUE)
  }
  destino
}

leer.gtfs <- function(archivo, ...) {
  # Lee un archivo del ZIP del GTFS sin descomprimirlo completo
  descargar(gtfs.url, gtfs.zip)
  read.csv(unz(gtfs.zip, archivo), colClasses = 'character', encoding = 'UTF-8', ...)
}

a.segundos <- function(hora) {
  # '06:15:30' -> 22530; admite horas mayores a 24 (servicios después de medianoche). Vectorizada,
  # porque se aplica a cientos de miles de filas de stop_times.
  as.numeric(sub('^(\\d+):.*$', '\\1', hora)) * 3600 +
    as.numeric(sub('^\\d+:(\\d+):.*$', '\\1', hora)) * 60 +
    as.numeric(sub('^.*:(\\d+)$', '\\1', hora))
}

haversine <- function(lat1, lon1, lat2, lon2) {
  # Distancia en km entre puntos (vectorizada)
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(sqrt(a))
}

normalizar <- function(x) {
  # Texto en minúscula, sin tildes ni signos, para comparar nombres de estación. Las vocales con
  # tilde se escriben con \u para que funcione igual sin importar la codificación del sistema.
  x <- tolower(enc2utf8(as.character(x)))
  x <- chartr('áéíóúüñàèìòù',
              'aeiouunaeiou', x)
  x <- gsub('[^a-z0-9 ]', ' ', x)
  gsub('\\s+', ' ', trimws(x))
}

resultado <- function(titulo, valor) {
  # Imprime una línea del bloque de resultados en un formato fácil de copiar
  cat(sprintf('%-60s %s\n', titulo, paste(format(valor, big.mark = '.', decimal.mark = ','), collapse = ' | ')))
}

encabezado <- function(texto) cat('\n==================== ', texto, ' ====================\n', sep = '')
