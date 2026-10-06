# Configuración común: paquetes, rutas, fuentes de datos y funciones auxiliares.
# Los scripts se corren desde la raíz del proyecto.

suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(igraph)
})

dir.datos      <- 'datos'
dir.resultados <- 'analisis/resultados'
dir.figuras    <- 'monografia/figuras'
for (d in c(dir.datos, dir.resultados, dir.figuras)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# GTFS del 30-sep-2026: coincide con el periodo de los conteos e incluye el corredor
# Av. Cali Sur, que abrió en agosto de 2026
gtfs.fecha <- '20260930'
gtfs.url   <- sprintf('https://storage.googleapis.com/gtfs-estaticos/GTFS_%s.zip', gtfs.fecha)
gtfs.zip   <- file.path(dir.datos, 'gtfs', sprintf('GTFS_%s.zip', gtfs.fecha))
gtfs.dir   <- file.path(dir.datos, 'gtfs', gtfs.fecha)

salidas.url <- function(fecha) {
  sprintf('https://storage.googleapis.com/validaciones_tmsa/Salidas/salidas%s.zip', format(fecha, '%Y%m%d'))
}

encuesta.dir <- file.path(dir.datos, 'encuesta_movilidad_2023', '2.PublicacionSIMUR')

# Funciones auxiliares -----------------------------------------------------------------------

descargar <- function(url, destino) {
  if (!file.exists(destino)) {
    dir.create(dirname(destino), recursive = TRUE, showWarnings = FALSE)
    options(timeout = 1800)
    download.file(url, destino, mode = 'wb', quiet = TRUE)
  }
  destino
}

leer.gtfs <- function(archivo) {
  descargar(gtfs.url, gtfs.zip)
  read.csv(unz(gtfs.zip, archivo), colClasses = 'character', encoding = 'UTF-8')
}

a.segundos <- function(hora) {
  # hh:mm:ss -> segundos; el GTFS usa horas mayores a 24 después de medianoche
  p <- tstrsplit(hora, ':', fixed = TRUE, type.convert = TRUE)
  p[[1]] * 3600 + p[[2]] * 60 + p[[3]]
}

haversine <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(sqrt(a))
}

normalizar <- function(x) {
  x <- tolower(enc2utf8(as.character(x)))
  x <- chartr('áéíóúüñàèìòù', 'aeiouunaeiou', x)
  gsub('\\s+', ' ', trimws(gsub('[^a-z0-9 ]', ' ', x)))
}

resumen <- function(...) {
  # Tabla de dos columnas con los valores que se reportan en el documento
  x <- list(...)
  data.table(medida = names(x),
             valor  = vapply(x, function(v) paste(format(v, big.mark = '.', decimal.mark = ','),
                                                  collapse = ' | '), character(1)))
}
