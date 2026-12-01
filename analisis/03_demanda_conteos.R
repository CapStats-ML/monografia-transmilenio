# Entradas y salidas por estación en los días hábiles de septiembre de 2026.
# Los archivos de TMSA vienen por torniquete y cada 15 minutos; se agregan por estación y hora.

source('analisis/00_configuracion.R')

oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
red    <- unique(c(oferta$tramos$desde, oferta$tramos$hacia))

fechas <- seq(as.Date('2026-09-01'), as.Date('2026-09-30'), by = 'day')
fechas <- fechas[!format(fechas, '%u') %in% c('6', '7')]   # septiembre no tiene festivos

leer.dia <- function(fecha) {
  zip <- tryCatch(descargar(salidas.url(fecha), file.path(dir.datos, 'salidas', basename(salidas.url(fecha)))),
                  error = function(e) NULL)
  if (is.null(zip)) return(NULL)
  x <- as.data.table(read.csv(unz(zip, unzip(zip, list = TRUE)$Name[1]), colClasses = 'character'))
  x[, codigo := as.character(as.numeric(sub('^\\((\\d+)\\).*$', '\\1', Estacion)))]   # '(10000)Portal...' -> '10000'
  x[, .(entradas = sum(as.numeric(Entradas_E)), salidas = sum(as.numeric(Salidas_S))),
    by = .(fecha = Fecha_Transaccion, codigo, nombre = trimws(sub('^\\(\\d+\\)', '', Estacion)),
           linea = trimws(sub('^\\(\\d+\\)', '', Linea)),
           hora = as.integer(substr(Tiempo, 1, 2)),
           cuarto = 60L * as.integer(substr(Tiempo, 1, 2)) + as.integer(substr(Tiempo, 4, 5)))]   # minuto del día
}

conteos <- rbindlist(lapply(fechas, leer.dia))

# Códigos de TMSA que corresponden a otra estación del GTFS: plataformas y accesos temporales,
# corredor Av. Cali Sur y corrales de alimentadores (por donde entran y salen pasajeros troncales)
equiv <- c('12003' = '7111',  '3011' = '90007', '57503' = '7503',  '59503' = '7503',
           '9000'  = '90004', '9005' = '90008', '9125'  = '9119',  '9126'  = '9118',
           '9127'  = '9121',  '9128' = '9110',  '9129'  = '9113',  '9130'  = '9116',
           '15001' = '90009', '15002' = '90010', '15003' = '90011',
           '50008' = '6000',  '50003' = '9001',  '50002' = '9100')
if (!'4100' %in% red) equiv['4100'] <- '4004'     # Granja - Carrera 77 tiene dos códigos
excluir <- c('2305', '40000', '40001', '40002', '40003', '40004')   # TransMiCable y bicicleteros

conteos[, estacion := ifelse(codigo %in% names(equiv), equiv[codigo], codigo)]
conteos[, en.red := estacion %in% red]

n.dias  <- uniqueN(conteos$fecha)
diario  <- conteos[, .(entradas = sum(entradas), salidas = sum(salidas)), by = fecha]
por.hora <- conteos[, .(entradas = sum(entradas) / n.dias, salidas = sum(salidas) / n.dias), by = hora][order(hora)]

por.estacion <- conteos[!codigo %in% excluir & en.red == TRUE,
                        .(entradas = sum(entradas) / n.dias, salidas = sum(salidas) / n.dias), by = estacion]
por.estacion[oferta$estaciones, on = 'estacion', nombre := i.nombre]
por.estacion[, razon := salidas / entradas]

# Por estación y hora, para contrastar con los aforos de la EODI (06_diagnostico_od.R)
estacion.hora <- conteos[!codigo %in% excluir & en.red == TRUE,
                         .(entradas = sum(entradas) / n.dias, salidas = sum(salidas) / n.dias), by = .(estacion, hora)]

# Por día y cuarto de hora, y la zona troncal de cada estación según TMSA, para el modelo OD (07_insumos_od.R).
# La zona es la de más entradas, porque los códigos que se agregan a otra estación pueden traer otra
dia.cuarto <- conteos[!codigo %in% excluir & en.red == TRUE,
                      .(entradas = sum(entradas), salidas = sum(salidas)), by = .(fecha, estacion, cuarto)]
zona <- conteos[!codigo %in% excluir & en.red == TRUE, .(entradas = sum(entradas)), by = .(estacion, linea)][
  order(-entradas)][!duplicated(estacion), .(estacion, linea)]

sin.cruce <- conteos[en.red == FALSE & !codigo %in% excluir, .(entradas = sum(entradas) / n.dias), by = .(codigo, nombre)]

res <- resumen(
  'Días hábiles'                             = n.dias,
  'Entradas diarias (media | mín. | máx.)'   = round(c(mean(diario$entradas), range(diario$entradas))),
  'Salidas diarias (media | mín. | máx.)'    = round(c(mean(diario$salidas), range(diario$salidas))),
  'Salidas por entrada'                      = round(sum(diario$salidas) / sum(diario$entradas), 3),
  'Estaciones de la red con conteos'         = nrow(por.estacion),
  'Estaciones de la red sin conteos'         = length(setdiff(red, por.estacion$estacion)),
  'Entradas sin cruzar (%)'                  = round(100 * sum(sin.cruce$entradas) / mean(diario$entradas), 2),
  'Hora pico de entradas'                    = por.hora[which.max(entradas), c(hora, round(entradas))],
  'Hora pico de salidas'                     = por.hora[which.max(salidas), c(hora, round(salidas))],
  'Entradas entre 6:00 y 7:59 (%)'           = round(100 * por.hora[hora %in% 6:7, sum(entradas)] / sum(por.hora$entradas), 1),
  'Salidas por entrada por estación (p10 | p50 | p90)' = round(quantile(por.estacion$razon, c(.1, .5, .9)), 2)
)
print(res)
print(por.estacion[order(-entradas)][1:10])

fwrite(res,          file.path(dir.resultados, 'demanda_resumen.csv'))
fwrite(por.estacion, file.path(dir.resultados, 'demanda_estaciones.csv'))
fwrite(por.hora,     file.path(dir.resultados, 'demanda_por_hora.csv'))
fwrite(estacion.hora, file.path(dir.resultados, 'demanda_estacion_hora.csv'))
fwrite(dia.cuarto,    file.path(dir.resultados, 'demanda_dia_cuarto.csv'))
fwrite(zona,          file.path(dir.resultados, 'estacion_zona.csv'))

pdf(file.path(dir.figuras, 'demanda_por_hora.pdf'), width = 7, height = 3.5)
par(mar = c(4, 4.5, 1, 1))
# Ventanas del análisis: entradas de 4:00 a 8:59 para el modelo OD y punta de 6:00 a 7:59 para la
# asignación y los contrafactuales. Cada punto es la hora que empieza en él.
matplot(por.hora$hora, por.hora[, .(entradas, salidas)] / 1000, type = 'n', las = 1,
        xlab = 'Hora', ylab = 'Miles de pasajeros')
usr <- par('usr')
rect(3.5, usr[3], 8.5, usr[4], col = '#C6DBEF', border = NA)   # azul claro: ventana del modelo OD
rect(5.5, usr[3], 7.5, usr[4], col = '#6BAED6', border = NA)   # azul medio: punta
matlines(por.hora$hora, por.hora[, .(entradas, salidas)] / 1000, lty = 1:2, lwd = 2, col = 'black')
box()
legend(8.6, usr[4], c('Entradas', 'Salidas', 'Modelo OD (4:00-9:00)', 'Punta (6:00-8:00)'),
       lty = c(1, 2, NA, NA), lwd = c(2, 2, NA, NA), pch = c(NA, NA, 22, 22), pt.cex = 2,
       col = c('black', 'black', 'grey40', 'grey40'), pt.bg = c(NA, NA, '#C6DBEF', '#6BAED6'), bty = 'n', cex = 0.75)
dev.off()
