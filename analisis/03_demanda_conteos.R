# ------------------- ENTRADAS Y SALIDAS POR ESTACIÓN (CAPÍTULO 4, SECCIONES 4.1 Y 4.2) ------------------
# Resume los conteos de entradas y salidas del sistema troncal en los días hábiles de septiembre de
# 2026 (periodo de referencia):
#
# - promedio diario de entradas y salidas y su razón (en la red completa y por estación)
# - perfil por hora (figura) y hora de máxima demanda
# - cruce de los códigos de estación de TMSA con las estaciones del GTFS
#
# Los archivos diarios vienen por torniquete y cada 15 minutos. Se agregan por estación y cuarto de hora.
#
# Requiere haber corrido 02_gtfs_oferta.R (usa las estaciones del GTFS para el cruce).
# Salidas: analisis/resultados/demanda_estaciones.csv, demanda_por_hora.csv, demanda_no_cruzadas.csv
#          y monografia/figuras/demanda_por_hora.pdf

source('analisis/00_configuracion.R')

encabezado('CONTEOS DE ENTRADAS Y SALIDAS')

oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))

# ------------------------------------- PERIODO ---------------------------------------------

# Días hábiles de septiembre de 2026 (en Colombia no hay festivos en septiembre)
fechas <- seq(as.Date('2026-09-01'), as.Date('2026-09-30'), by = 'day')
fechas <- fechas[!format(fechas, '%u') %in% c('6', '7')]

# ------------------------------------- CARGA DE DATOS ---------------------------------------------

leer.dia <- function(fecha) {
  destino <- file.path(dir.datos, 'salidas', basename(salidas.url(fecha)))
  ok <- tryCatch({ descargar(salidas.url(fecha), destino); TRUE }, error = function(e) FALSE)
  if (!ok) { message('No se pudo descargar ', fecha); return(NULL) }

  interno <- unzip(destino, list = TRUE)$Name[1]
  x <- as.data.table(read.csv(unz(destino, interno), colClasses = 'character', encoding = 'UTF-8'))

  # '(10000)Portal 20 de Julio' -> código '10000' (sin ceros a la izquierda, como en station_demand.R)
  x[, codigo := as.character(as.numeric(sub('^\\((\\d+)\\).*$', '\\1', Estacion)))]
  x[, nombre := trimws(sub('^\\(\\d+\\)', '', Estacion))]
  x[, .(entradas = sum(as.numeric(Entradas_E)), salidas = sum(as.numeric(Salidas_S))),
    by = .(fecha = Fecha_Transaccion, codigo, nombre, hora = as.integer(substr(Tiempo, 1, 2)))]
}

conteos <- rbindlist(lapply(fechas, leer.dia))

# ------------------------------------- CRUCE CON EL GTFS ---------------------------------------------

# Crosswalk de datajam3 (code/funct/station_demand.R), ampliado:
# - códigos de TMSA que son la misma estación troncal bajo otra plataforma o punto temporal
# - estaciones del corredor Av. Cali Sur (agosto de 2026), que en el GTFS tienen otro código
# - corrales de alimentadores: el pasajero que llega en alimentador entra al troncal por el corral
#   (y el que sale hacia un alimentador sale por él), así que se asignan a su estación troncal.
#   datajam3 los excluía; Corral Portal Dorado registra ~31.000 entradas diarias.
crosswalk <- c('12003' = '7111',  '3011' = '90007', '57503' = '7503',  '59503' = '7503',
               '9000'  = '90004', '9005' = '90008', '9125'  = '9119',  '9126'  = '9118',
               '9127'  = '9121',  '9128' = '9110',  '9129'  = '9113',  '9130'  = '9116',
               '15001' = '90009', '15002' = '90010', '15003' = '90011',     # Tibanica, Laureles, Islandia
               '50008' = '6000',  '50003' = '9001',  '50002' = '9100')      # corrales: Portal El Dorado, Molinos, Calle 40 Sur
# No son estaciones troncales: TransMiCable y bicicleteros
excluir <- c('2305', '40000', '40001', '40002', '40003', '40004')

estaciones.red <- unique(c(oferta$tramos$desde, oferta$tramos$hacia))

# '4100 Carrera 77' es la estación Granja - Carrera 77 (datajam3 la excluía; ~5.900 entradas
# diarias). El GTFS tiene dos códigos para ella (4004 y 4100): se usa el que está en la red.
if (!'4100' %in% estaciones.red && '4004' %in% estaciones.red) crosswalk['4100'] <- '4004'
if (!'4004' %in% estaciones.red && '4100' %in% estaciones.red) crosswalk['4004'] <- '4100'
conteos[, estacion := ifelse(codigo %in% names(crosswalk), crosswalk[codigo], codigo)]
conteos[, en.gtfs := estacion %in% estaciones.red]

# ------------------------------------- AGREGADOS ---------------------------------------------

n.dias <- uniqueN(conteos$fecha)

diario <- conteos[, .(entradas = sum(entradas), salidas = sum(salidas)), by = fecha]

por.estacion <- conteos[!codigo %in% excluir,
                        .(entradas = sum(entradas) / n.dias, salidas = sum(salidas) / n.dias,
                          en.gtfs = en.gtfs[1]),
                        by = .(estacion)]
por.estacion[oferta$estaciones, on = 'estacion', nombre := i.nombre]
por.estacion[, razon := salidas / entradas]

por.hora <- conteos[, .(entradas = sum(entradas) / n.dias, salidas = sum(salidas) / n.dias), by = hora][order(hora)]

no.cruzadas <- conteos[en.gtfs == FALSE, .(entradas = sum(entradas) / n.dias, salidas = sum(salidas) / n.dias,
                                   excluida = codigo[1] %in% excluir),
                       by = .(codigo, nombre)][order(-entradas)]

# ------------------------------------- RESULTADOS ---------------------------------------------

resultado('Días hábiles leídos', n.dias)
resultado('Entradas diarias: media | mín | máx', round(c(mean(diario$entradas), min(diario$entradas), max(diario$entradas))))
resultado('Salidas diarias: media | mín | máx', round(c(mean(diario$salidas), min(diario$salidas), max(diario$salidas))))
resultado('Razón salidas / entradas (red)', round(sum(diario$salidas) / sum(diario$entradas), 3))
resultado('Códigos de estación distintos en los conteos', uniqueN(conteos$codigo))
resultado('Estaciones troncales cruzadas con el GTFS', sum(por.estacion$en.gtfs, na.rm = TRUE))
resultado('Estaciones de la red troncal sin conteos', length(setdiff(estaciones.red, por.estacion$estacion)))
resultado('Razón salidas / entradas sin TransMiCable ni bicicleteros',
          round(conteos[!codigo %in% excluir, sum(salidas) / sum(entradas)], 3))
resultado('Entradas que quedan sin cruzar (% del total)',
          round(100 * sum(no.cruzadas[excluida == FALSE]$entradas) / mean(diario$entradas), 2))
resultado('Hora pico de entradas (hora | entradas medias)', por.hora[which.max(entradas), c(hora, round(entradas))])
resultado('Hora pico de salidas (hora | salidas medias)', por.hora[which.max(salidas), c(hora, round(salidas))])
resultado('Participación de 6:00-7:59 en entradas diarias (%)',
          round(100 * por.hora[hora %in% 6:7, sum(entradas)] / sum(por.hora$entradas), 1))
resultado('Razón salidas/entradas por estación: p10 | mediana | p90',
          round(quantile(por.estacion[en.gtfs == TRUE]$razon, c(.1, .5, .9), na.rm = TRUE), 2))

cat('\nLas 10 estaciones con más entradas diarias\n')
print(por.estacion[en.gtfs == TRUE][order(-entradas)][1:10, .(nombre, entradas = round(entradas), salidas = round(salidas), razon = round(razon, 2))])

cat('\nEstaciones con razón salidas/entradas más extrema (más de 2.000 entradas diarias)\n')
extremas <- por.estacion[en.gtfs == TRUE & entradas > 2000][order(razon)]
print(rbind(head(extremas, 5), tail(extremas, 5))[, .(nombre, entradas = round(entradas), salidas = round(salidas), razon = round(razon, 2))])

cat('\nCódigos sin cruzar con el GTFS (los 15 con más entradas)\n')
print(head(no.cruzadas[, .(codigo, nombre, entradas = round(entradas), salidas = round(salidas), excluida)], 15))

# ------------------------------------- GUARDAR ---------------------------------------------

fwrite(por.estacion, file.path(dir.resultados, 'demanda_estaciones.csv'))
fwrite(por.hora,     file.path(dir.resultados, 'demanda_por_hora.csv'))
fwrite(no.cruzadas,  file.path(dir.resultados, 'demanda_no_cruzadas.csv'))

pdf(file.path(dir.figuras, 'demanda_por_hora.pdf'), width = 7, height = 3.5)
par(mar = c(4, 4.5, 1, 1))
plot(por.hora$hora, por.hora$entradas / 1000, type = 'l', lwd = 2, las = 1,
     xlab = 'Hora', ylab = 'Miles de pasajeros', ylim = c(0, max(por.hora[, .(entradas, salidas)]) / 1000))
lines(por.hora$hora, por.hora$salidas / 1000, lwd = 2, lty = 2)
legend('topright', c('Entradas', 'Salidas'), lwd = 2, lty = c(1, 2), bty = 'n')
dev.off()

cat('\nListo. Copia todo lo impreso desde la línea "==== CONTEOS DE ENTRADAS Y SALIDAS ====".\n')
