# ------------------- CIFRAS DE CONTEXTO DEL CAPÍTULO 1 (ENCUESTA DE MOVILIDAD 2023) ------------------
# Reproduce las cifras de la sección 1.1 de la monografía a partir de los microdatos procesados de la
# Encuesta Origen-Destino de Hogares (EODH) 2023 de la Secretaría Distrital de Movilidad:
#
# - viajes diarios con origen y destino en Bogotá, sin contar caminatas de menos de 15 minutos
# - viajes con TransMilenio como modo principal y su participación
# - duración promedio de los viajes en TransMilenio frente al total
# - distribución por estrato del hogar de los viajes en TransMilenio
#
# Todas las cifras están expandidas con el factor de expansión del viaje (fexp_vj).
#
# Fuente: https://www.simur.gov.co/encuestas-de-movilidad (ZIP único de ~205 MB)
#
# Resultado (4 de octubre de 2026): 11,86 millones de viajes; 1,71 millones en TM (14,4 %);
# 83,3 frente a 52,9 minutos; 88,6 % en estratos 1 a 3.
#
# Correr parado en la raíz del proyecto (los datos se guardan en datos/, que no se versiona).

library(dplyr)   # Manejo de datos

# ------------------------------------- CARGA DE DATOS ---------------------------------------------

dir.datos <- 'datos/encuesta_movilidad_2023'
zip.url   <- 'https://www.simur.gov.co/sites/www.simur.gov.co/files/2024-05-21/basico/2.PublicacionSIMUR-20240521T211042Z-001.zip'
archivo.viajes <- file.path(dir.datos, '2.PublicacionSIMUR', 'EODH', '05_Base datos procesada',
                            'CSV', 'd. Modulo viajes.csv')

# DOWNLOAD -> solo la primera vez; el ZIP pesa ~205 MB y se descomprime a ~454 MB
if (!file.exists(archivo.viajes)) {
  dir.create(dir.datos, recursive = TRUE, showWarnings = FALSE)
  archivo.zip <- file.path(dir.datos, 'encuesta_movilidad_2023.zip')
  options(timeout = 1800)
  download.file(zip.url, archivo.zip, mode = 'wb')
  unzip(archivo.zip, exdir = dir.datos)
}

# READ -> el CSV viene en latin1, separado por ';', con coma decimal y espacios alrededor de algunos
#         números y nombres de columna; se lee todo como texto y se convierte después
viajes <- read.csv(archivo.viajes, sep = ';', fileEncoding = 'latin1',
                   colClasses = 'character', check.names = FALSE)
names(viajes) <- trimws(names(viajes))

numero <- function(x) {
  # '1.234,5' -> 1234.5
  as.numeric(gsub(',', '.', gsub('.', '', trimws(x), fixed = TRUE), fixed = TRUE))
}

viajes <- viajes |>
  mutate(fexp     = numero(fexp_vj),
         duracion = suppressWarnings(numero(duracion_min)),
         modo     = trimws(modo_principal_desagrupado),
         estrato  = trimws(estra_hg))

# FILTER -> viajes con origen y destino en Bogotá, sin las caminatas de menos de 15 minutos (así
#           los reporta la Secretaría de Movilidad en sus cifras de viajes diarios)
bogota <- viajes |>
  filter(startsWith(nom_mun_ori, 'Bogot'),
         startsWith(nom_mun_des, 'Bogot'),
         !grepl('<15', modo_principal_agrupado))

tm <- bogota |>
  filter(modo == 'TransMilenio')

# ------------------------------------- CIFRAS ---------------------------------------------

viajes.total <- sum(bogota$fexp)
viajes.tm    <- sum(tm$fexp)

cat('Viajes diarios Bogotá -> Bogotá (sin caminatas < 15 min):', round(viajes.total), '\n')
cat('Viajes con TransMilenio como modo principal:', round(viajes.tm),
    sprintf('(%.1f %%)', 100 * viajes.tm / viajes.total), '\n')

cat('Duración promedio (min) — todos:', round(weighted.mean(bogota$duracion, bogota$fexp, na.rm = TRUE), 1),
    '| TransMilenio:', round(weighted.mean(tm$duracion, tm$fexp, na.rm = TRUE), 1), '\n')

por.estrato <- tm |>
  group_by(estrato) |>
  summarise(viajes = sum(fexp), .groups = 'drop') |>
  mutate(porcentaje = round(100 * viajes / sum(viajes), 1))

print(por.estrato)
cat('Participación de estratos 1 a 3:',
    sum(por.estrato$porcentaje[por.estrato$estrato %in% c('1', '2', '3')]), '%\n')
