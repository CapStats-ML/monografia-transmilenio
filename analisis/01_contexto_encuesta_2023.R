# Cifras de contexto (sección 1.1) a partir de la Encuesta de Movilidad 2023 (EODH).
# Viajes con origen y destino en Bogotá, sin caminatas de menos de 15 minutos, expandidos con fexp_vj.

source('analisis/00_configuracion.R')

dir.em  <- file.path(dir.datos, 'encuesta_movilidad_2023')
url.em  <- 'https://www.simur.gov.co/sites/www.simur.gov.co/files/2024-05-21/basico/2.PublicacionSIMUR-20240521T211042Z-001.zip'
arch.vj <- file.path(encuesta.dir, 'EODH', '05_Base datos procesada', 'CSV', 'd. Modulo viajes.csv')

if (!file.exists(arch.vj)) unzip(descargar(url.em, file.path(dir.em, 'encuesta_movilidad_2023.zip')), exdir = dir.em)

numero <- function(x) as.numeric(gsub(',', '.', gsub('.', '', trimws(x), fixed = TRUE), fixed = TRUE))

viajes <- read.csv(arch.vj, sep = ';', fileEncoding = 'latin1', colClasses = 'character', check.names = FALSE)
names(viajes) <- trimws(names(viajes))

bogota <- viajes |>
  mutate(fexp = numero(fexp_vj), duracion = suppressWarnings(numero(duracion_min)),
         modo = trimws(modo_principal_desagrupado), estrato = trimws(estra_hg)) |>
  filter(startsWith(nom_mun_ori, 'Bogot'), startsWith(nom_mun_des, 'Bogot'),
         !grepl('<15', modo_principal_agrupado))

tm <- filter(bogota, modo == 'TransMilenio')

por.estrato <- tm |>
  group_by(estrato) |>
  summarise(viajes = sum(fexp), .groups = 'drop') |>
  mutate(porcentaje = round(100 * viajes / sum(viajes), 1))

res <- resumen(
  'Viajes diarios en Bogotá'         = round(sum(bogota$fexp)),
  'Viajes en TM (modo principal)'    = round(sum(tm$fexp)),
  'Participación de TM (%)'          = round(100 * sum(tm$fexp) / sum(bogota$fexp), 1),
  'Duración media, todos (min)'      = round(weighted.mean(bogota$duracion, bogota$fexp, na.rm = TRUE), 1),
  'Duración media, TM (min)'         = round(weighted.mean(tm$duracion, tm$fexp, na.rm = TRUE), 1),
  'Viajes en TM de estratos 1-3 (%)' = sum(por.estrato$porcentaje[por.estrato$estrato %in% 1:3])
)

print(res)
print(por.estrato)
fwrite(res, file.path(dir.resultados, 'contexto_resumen.csv'))

# Motivo de los viajes en TM que empiezan entre las 5:00 y las 9:00 (cap. 6, §6.2)
motivo.am <- tm |>
  mutate(hora = numero(hora_ini), motivo = trimws(motivo_viaje)) |>
  filter(hora >= 5, hora < 9) |>
  group_by(motivo) |>
  summarise(viajes = sum(fexp), .groups = 'drop') |>
  mutate(porcentaje = round(100 * viajes / sum(viajes), 1)) |>
  arrange(desc(viajes))
print(motivo.am)
fwrite(motivo.am, file.path(dir.resultados, 'contexto_motivo_am.csv'))
