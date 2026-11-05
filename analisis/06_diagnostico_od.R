# Diagnóstico de las fuentes antes de ajustar el modelo OD (propuestas/2026-10-18_modelo_od.md).
#  V1: de qué depende el factor de expansión de la EODI (fexp_sin DC)
#  V2: dónde se interceptó al encuestado (acceso o plataforma)
#  V3: niveles de la EODI (aforo y suma de factores, 2023) contra las entradas de 2026
#  V4: contraste preliminar de la simetría AM/PM (decisión D3)
# Requiere haber corrido 03 y 04 (exportan demanda_estacion_hora.csv y eodi_brt.csv con las columnas de abajo).

source('analisis/00_configuracion.R')
library(readxl)

eodi <- fread(file.path(dir.resultados, 'eodi_brt.csv'), encoding = 'UTF-8',
              colClasses = list(character = c('id_estacion', 'abordaje', 'salida', 'transbordo')))
eodi[, grupo.edad := cut(as.numeric(edad), c(0, 17, 25, 35, 45, 55, 65, Inf))]
eodi[, sexo.edad  := paste(sexo, grupo.edad)]

aforos <- as.data.table(read_excel(file.path(encuesta.dir, 'EODI', '03_Aforos',
                                             'a. Base de datos aforos hora de maxima demanda.xlsx'), sheet = 'BD'))
setnames(aforos, gsub(' ', '_', normalizar(names(aforos))))
aforos <- aforos[tipologia == 'BRT', .(id_estacion = id, localizacion, periodo, sentido, aforo = as.numeric(volumen))]

conteo <- fread(file.path(dir.resultados, 'demanda_estacion_hora.csv'), colClasses = list(character = 'estacion'))

# V1. Estructura del factor de expansión -----------------------------------------------------

# Unidad de la expansión: punto de encuesta (id_estacion) × periodo, que es la unidad del aforo
puntos <- eodi[, .(n = .N, valores = uniqueN(fexp), fexp = sum(fexp), fexp.min = min(fexp), fexp.max = max(fexp)),
               by = .(id_estacion, periodo)]
puntos[aforos, on = .(id_estacion, periodo), aforo := i.aforo]
puntos[, `:=`(cociente = fexp / aforo, aforo.por.encuesta = aforo / n)]

# Si fexp varía dentro del punto, ¿qué variable lo vuelve constante?
varian <- puntos[valores > 1, .(id_estacion, periodo)]
candidatas <- c('sentido', 'tipo_vehiculo_servicio', 'utilizo_otro_medio', 'hara_transferencia',
                'sexo', 'grupo.edad', 'sexo.edad', 'estrato')
explica <- rbindlist(lapply(candidatas, function(v) {
  x <- eodi[varian, on = .(id_estacion, periodo)][, .(k = uniqueN(fexp)), by = c('id_estacion', 'periodo', v)]
  x <- x[, .(constante = all(k == 1), celdas = .N), by = .(id_estacion, periodo)]
  data.table(variable = v, puntos.explicados = sum(x$constante), de = nrow(x), celdas.mediana = median(x$celdas))
}))[order(-puntos.explicados)]

v1 <- resumen(
  'Puntos × periodo con encuestas BRT'                 = nrow(puntos),
  'Con fexp constante | variable'                      = c(sum(puntos$valores == 1), sum(puntos$valores > 1)),
  'Puntos con aforo BRT (AM | PM)'                     = c(sum(aforos$periodo == 'AM'), sum(aforos$periodo == 'PM')),
  'Sentidos en el aforo BRT'                           = paste(unique(aforos$sentido), collapse = ', '),
  'Suma de fexp / aforo HMD (p10 | p50 | p90)'         = round(quantile(puntos$cociente, c(.1, .5, .9), na.rm = TRUE), 3),
  'Suma de fexp / aforo HMD, fexp constante (p50)'     = round(median(puntos[valores == 1]$cociente, na.rm = TRUE), 3),
  'Suma de fexp / aforo HMD, fexp variable (p50)'      = round(median(puntos[valores > 1]$cociente, na.rm = TRUE), 3),
  'fexp constante: fexp = aforo / n (% de puntos)'     = round(100 * puntos[valores == 1 & !is.na(aforo),
                                                                 mean(abs(fexp.min - aforo.por.encuesta) < 0.01)], 1)
)
print(v1)
print(explica)
# Tres puntos con fexp variable, para ver la forma de la variación
for (k in head(seq_len(nrow(varian)), 3)) {
  print(eodi[varian[k], on = .(id_estacion, periodo)][, .N, by = .(id_estacion, periodo, fexp = round(fexp, 3))][order(fexp)])
}

# V2. Lugar de la interceptación -------------------------------------------------------------

v2 <- list(sentido  = eodi[, .N, by = sentido][order(-N)],
           vehiculo = eodi[, .N, by = tipo_vehiculo_servicio][order(-N)],
           antes    = eodi[, .N, by = utilizo_otro_medio][order(-N)])
print(v2)

# V3. Niveles por estación: EODI 2023 contra entradas de 2026 ----------------------------------

# Franjas de la EODI: AM 5:30-8:30 y PM 16:00-19:00. Con conteos por hora, las horas 5 y 8 cuentan a la mitad
peso <- rbind(data.table(periodo = 'AM', hora = 5:8, w = c(.5, 1, 1, .5)),
              data.table(periodo = 'PM', hora = 16:18, w = 1))
c26 <- conteo[peso, on = 'hora', allow.cartesian = TRUE, nomatch = 0][
  , .(entradas.franja = sum(w * entradas), entradas.max = max(entradas[w == 1]), salidas.franja = sum(w * salidas)),
  by = .(estacion, periodo)]

# Estación del GTFS de cada punto, tomada del cruce por coordenadas de 04
punto.estacion <- unique(eodi[!is.na(abordaje), .(id_estacion, estacion = abordaje)])[!duplicated(id_estacion)]

v3 <- merge(punto.estacion[aforos, on = 'id_estacion', nomatch = 0][, .(aforo = sum(aforo), puntos = .N), by = .(estacion, periodo)],
            punto.estacion[puntos, on = 'id_estacion', nomatch = 0][, .(n = sum(n), fexp = sum(fexp)), by = .(estacion, periodo)],
            by = c('estacion', 'periodo'), all = TRUE)
v3 <- c26[v3, on = .(estacion, periodo)]
v3[, `:=`(aforo.vs.max = aforo / entradas.max, fexp.vs.franja = fexp / entradas.franja,
          corredor = substr(estacion, 1, nchar(estacion) - 3))]   # prefijo del código TMSA, aproximación al corredor
nombres <- fread(file.path(dir.resultados, 'red_estaciones.csv'), colClasses = list(character = 'estacion'), encoding = 'UTF-8')
v3[nombres, on = 'estacion', nombre := i.nombre]

cuantiles <- function(x) round(quantile(x, c(.1, .25, .5, .75, .9), na.rm = TRUE), 2)
v3.res <- resumen(
  'Puntos de aforo sin estación del GTFS'                    = length(setdiff(aforos$id_estacion, punto.estacion$id_estacion)),
  'Estaciones × periodo con EODI | cerradas en 2026'         = c(nrow(v3), sum(is.na(v3$entradas.franja))),
  'Aforo HMD 2023 / entradas hora máx. 2026, AM (p10…p90)'   = cuantiles(v3[periodo == 'AM']$aforo.vs.max),
  'Aforo HMD 2023 / entradas hora máx. 2026, PM (p10…p90)'   = cuantiles(v3[periodo == 'PM']$aforo.vs.max),
  'Suma fexp 2023 / entradas franja 2026, AM (p10…p90)'      = cuantiles(v3[periodo == 'AM']$fexp.vs.franja),
  'Suma fexp 2023 / entradas franja 2026, PM (p10…p90)'      = cuantiles(v3[periodo == 'PM']$fexp.vs.franja),
  'Referencia 1/(1 − evasión) con evasión 13 % | 18 %'       = round(1 / (1 - c(.13, .18)), 2)
)
print(v3.res)
print(v3[!is.na(aforo.vs.max), .(estaciones = .N, aforo.vs.max = round(median(aforo.vs.max), 2),
                                  fexp.vs.franja = round(median(fexp.vs.franja), 2)), by = .(periodo, corredor)][order(periodo, corredor)])

# V4. Simetría AM/PM (D3), contraste preliminar con flujos expandidos ---------------------------

# Bajo simetría, lo que sale de i hacia j en la AM regresa de j hacia i en la PM: F_PM(j→i) ≈ γ·F_AM(i→j).
# Solo se puede comparar el par cuando i se encuestó en la AM y j en la PM.
red <- unique(c(readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))$tramos[, c(desde, hacia)]))
od  <- eodi[abordaje %in% red & salida %in% red & abordaje != salida, .(flujo = sum(fexp), n = .N),
            by = .(periodo, i = abordaje, j = salida)]
am <- od[periodo == 'AM']; pm <- od[periodo == 'PM']
enc.am <- unique(am$i); enc.pm <- unique(pm$i)

par.comp <- CJ(i = enc.am, j = enc.pm)[i != j]
par.comp[am, on = .(i, j), `:=`(f.am = i.flujo, n.am = i.n)]
par.comp[pm, on = c(i = 'j', j = 'i'), `:=`(f.pm = i.flujo, n.pm = i.n)]
par.comp[is.na(f.am), `:=`(f.am = 0, n.am = 0)]; par.comp[is.na(f.pm), `:=`(f.pm = 0, n.pm = 0)]
ambos <- par.comp[f.am > 0 & f.pm > 0]

v4 <- resumen(
  'Estaciones encuestadas AM | PM | ambas'                    = c(length(enc.am), length(enc.pm), length(intersect(enc.am, enc.pm))),
  'Pares comparables | con flujo en AM o PM | en ambos'       = c(nrow(par.comp), nrow(par.comp[f.am > 0 | f.pm > 0]), nrow(ambos)),
  'γ = Σ F_PM(j→i) / Σ F_AM(i→j), pares comparables'          = round(sum(par.comp$f.pm) / sum(par.comp$f.am), 3),
  'Correlación de log F en pares con flujo en ambos'          = round(cor(log(ambos$f.am), log(ambos$f.pm)), 3),
  'Correlación de Spearman, pares con flujo en ambos'         = round(cor(ambos$f.am, ambos$f.pm, method = 'spearman'), 3),
  'Pares con flujo solo en AM | solo en PM'                   = c(nrow(par.comp[f.am > 0 & f.pm == 0]), nrow(par.comp[f.am == 0 & f.pm > 0]))
)
print(v4)

fwrite(rbind(v1, v3.res, v4), file.path(dir.resultados, 'diagnostico_od_resumen.csv'))
fwrite(explica,  file.path(dir.resultados, 'diagnostico_od_fexp.csv'))
fwrite(puntos,   file.path(dir.resultados, 'diagnostico_od_puntos.csv'))
fwrite(v3,       file.path(dir.resultados, 'diagnostico_od_niveles.csv'))
fwrite(par.comp, file.path(dir.resultados, 'diagnostico_od_simetria.csv'))

pdf(file.path(dir.figuras, 'diagnostico_od_simetria.pdf'), width = 5, height = 5)
par(mar = c(4.5, 4.5, 1, 1))
plot(ambos$f.am, ambos$f.pm, log = 'xy', pch = 16, cex = .6, col = rgb(0, 0, 0, .4), las = 1,
     xlab = 'Flujo expandido AM, de i a j', ylab = 'Flujo expandido PM, de j a i')
abline(0, 1, lty = 2)
dev.off()
