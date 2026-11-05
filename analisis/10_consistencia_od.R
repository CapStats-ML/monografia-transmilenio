# Consistencia entre la EODI 2023 y las salidas de 2026, punta AM (sin Stan).
# El primer ajuste real (09, variante b) infló la evasión de unas pocas estaciones del centro hasta
# e ≈ 1. Así creó orígenes ficticios para producir salidas que la encuesta no explica. Aquí se mide
# ese conflicto directamente:
#  1. Se toman los orígenes encuestados: sus entradas medias, corregidas por la evasión de referencia,
#     y su distribución de destinos según la encuesta (proporciones sin ponderar, como en el modelo).
#  2. Se calculan las salidas que producirían en cada estación dentro de la ventana (núcleo F), con
#     kappa = 1, que es el caso más favorable.
#  3. El resto de las salidas observadas tiene que venir de los orígenes sin encuesta. Se compara lo
#     que falta con lo que esos orígenes pueden aportar, por estación y por zona.
#  4. Las cifras del cuadro de consistencia del cap. 4 (EODI, MOD y salidas de 2026), con su
#     referencia de muestreo; guarda consistencia_fuentes.csv.
# Requiere 07 y, para la referencia de la cobertura, la matriz del 09.

source('analisis/00_configuracion.R')

e0    <- 0.15
kappa <- 1

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
est <- ins$estaciones
n <- nrow(est)
enc <- rowSums(ins$y) > 0
m <- colMeans(ins$N, na.rm = TRUE)            # entradas registradas medias
X <- colMeans(ins$X, na.rm = TRUE)            # salidas medias en la ventana
mu <- m / (1 - e0)
P.enc <- ins$y[enc, ] / rowSums(ins$y[enc, ])

# Salidas esperadas en j por los viajes de los orígenes encuestados
X.enc <- kappa * colSums(mu[enc] * P.enc * ins$F[enc, ])
# Lo máximo que pueden aportar los orígenes sin encuesta: todas sus entradas, cada una con la mayor
# fracción F que tenga hacia algún destino
oferta.sin <- kappa * sum(mu[!enc] * apply(ins$F[!enc, ], 1, max))

cat(sprintf('Orígenes encuestados: %d de %d, con el %.1f %% de las entradas\n',
            sum(enc), n, 100 * sum(m[enc]) / sum(m)))
cat(sprintf('Salidas observadas en la ventana: %.0f\n', sum(X)))
cat(sprintf('Salidas que producen los encuestados (kappa = %.2f, e0 = %.2f): %.0f (%.1f %%)\n',
            kappa, e0, sum(X.enc), 100 * sum(X.enc) / sum(X)))
cat(sprintf('Faltante total: %.0f; oferta máxima de los orígenes sin encuesta: %.0f\n',
            sum(X) - sum(X.enc), oferta.sin))

# Por estación ------------------------------------------------------------------------------------

t <- data.table(estacion = est$estacion, nombre = est$nombre, zona = est$zona, encuestada = enc,
                entradas = round(m), salidas = round(X), salidas_enc = round(X.enc))
t[, faltante := salidas - salidas_enc]
t[, cubierto := round(salidas_enc / salidas, 2)]
cat('\nFracción de las salidas de cada estación que explican los orígenes encuestados\n')
print(summary(t$cubierto))
cat('\nEstaciones con más salidas sin explicar\n')
print(t[order(-faltante)][1:20, .(nombre, zona, encuestada, entradas, salidas, salidas_enc, faltante, cubierto)])
cat('\nEstaciones donde la encuesta predice más salidas que las observadas (cubierto > 1,2)\n')
print(t[cubierto > 1.2][order(-cubierto), .(nombre, zona, entradas, salidas, salidas_enc, cubierto)])

# Por zona ----------------------------------------------------------------------------------------
# faltante_neto: salidas observadas menos las de los encuestados; entradas_sin: lo que podrían
# aportar los orígenes sin encuesta de la zona (sus viajes también pueden ir a otras zonas)

z <- t[, .(estaciones = .N, encuestadas = sum(encuestada), entradas = sum(entradas),
           entradas_sin = sum(entradas[!encuestada]), salidas = sum(salidas),
           salidas_enc = sum(salidas_enc)), by = zona]
z[, `:=`(faltante = salidas - salidas_enc, cubierto = round(salidas_enc / salidas, 2))]
cat('\nPor zona\n')
print(z[order(cubierto)])

# Destinos de la encuesta frente a salidas: ¿la encuesta reparte los destinos como las salidas?
# Cuota de cada zona en los destinos de la encuesta (expandida por las entradas de cada origen) y en
# las salidas observadas
cuota <- data.table(zona = est$zona, enc = X.enc / sum(X.enc), obs = X / sum(X))[
  , .(cuota_encuesta = round(100 * sum(enc), 1), cuota_salidas = round(100 * sum(obs), 1)), by = zona]
cat('\nCuota de cada zona (%) en los destinos según la encuesta y en las salidas observadas\n')
print(cuota[order(cuota_salidas - cuota_encuesta)])

fwrite(t, file.path(dir.resultados, 'consistencia_od_estaciones.csv'))
fwrite(z, file.path(dir.resultados, 'consistencia_od_zonas.csv'))

# Consistencia entre las fuentes de destinos (cap. 4, cuadro de consistencia) ------------------------
# Variación total (VT) entre filas de destinos, mediana entre orígenes, salvo la estabilidad de la MOD
# (media ponderada por viajes). La referencia es lo que daría solo el muestreo: para la EODI frente a la
# MOD, filas multinomiales con el tamaño de la EODI sacadas de la MOD; para la cobertura, la misma
# cuenta cuando la verdad es la P ajustada (09, variante b) y cada fuente es una muestra multinomial de
# ella con sus tamaños. Cobertura: salidas que implica la fuente con las entradas de 2026 y el núcleo F,
# sobre las observadas, normalizadas a uno en el total; se resume con la desviación estándar de su
# logaritmo entre las estaciones con más de 200 salidas (sin las que la fuente deja en cero).

set.seed(20261106)
B <- 200
vt <- function(a, b) 0.5 * sum(abs(a / sum(a) - b / sum(b)))
vt.filas <- function(A, Bm) vapply(seq_len(nrow(A)), function(k) vt(A[k, ], Bm[k, ]), numeric(1))
por.zona <- function(Y) t(rowsum(t(Y), est$zona))
y1 <- ins$y; y2 <- ins$y.mod
comun <- which(rowSums(y1) > 0 & rowSums(y2) > 0)

# 1. Estabilidad de la MOD entre semestres, en la misma ventana y sin reasignar estaciones
leer.mod <- function(sem) {
  m <- fread(file.path(dir.datos, 'tmsa_2026-ER-59281', 'mod', sem, '05-B MOD_ETAPAS_TRONCALDUAL_1HR_FH_DLN.csv'))
  m <- m[grepl('^E', Origen) & grepl('^E', Destino) & Origen != Destino]
  horas <- sprintf('%02dh%02d', seq(ins$ventana[1], ins$ventana[2] - 60, 60) %/% 60, seq(ins$ventana[1], ins$ventana[2] - 60, 60) %% 60)
  m[, .(v = rowSums(.SD) / 5), by = .(Origen, Destino), .SDcols = horas][, .(v = sum(v)), by = .(Origen, Destino)]
}
m1 <- leer.mod('I_2023'); m2 <- leer.mod('II_2023')
ambos <- merge(m1, m2, by = c('Origen', 'Destino'), all = TRUE, suffixes = c('.1', '.2'))
ambos[is.na(v.1), v.1 := 0]; ambos[is.na(v.2), v.2 := 0]
estab <- ambos[, .(vt = 0.5 * sum(abs(v.1 / sum(v.1) - v.2 / sum(v.2))), viajes = sum(v.2)), by = Origen][
  is.finite(vt)]
vt.semestres <- estab[, sum(vt * viajes) / sum(viajes)]

# 2 y 3. EODI frente a MOD, por estación y por zona de destino, en los mismos orígenes
ref.muestreo <- function(agr) median(replicate(B, {
  sim <- t(vapply(comun, function(k) as.numeric(rmultinom(1, sum(y1[k, ]), y2[k, ])), numeric(n)))
  median(vt.filas(agr(sim), agr(y2[comun, ])))
}))
identidad <- function(Y) Y
eodi.mod <- c(estacion = median(vt.filas(y1[comun, ], y2[comun, ])), estacion_ref = ref.muestreo(identidad),
              zona = median(vt.filas(por.zona(y1[comun, ]), por.zona(y2[comun, ]))), zona_ref = ref.muestreo(por.zona))

# 4. Cobertura de las salidas de 2026
cobertura <- function(P, filas, salidas) {
  imp <- colSums(m[filas] * P[filas, , drop = FALSE] * ins$F[filas, , drop = FALSE])
  r <- (imp / sum(imp)) / (salidas / sum(salidas))
  usar <- salidas > 200 & imp > 0
  c(sd_log = sd(log(r[usar])), ceros = sum(salidas > 200 & imp == 0),
    caracas = sum(imp[est$zona == 'Zona A Caracas']) / sum(imp) / (sum(salidas[est$zona == 'Zona A Caracas']) / sum(salidas)))
}
filas.p <- function(Y) Y / pmax(rowSums(Y), 1)
mat <- fread(file.path(dir.resultados, 'od_am_v2_matriz.csv'), colClasses = list(character = c('origen', 'destino')))
P.aj <- matrix(0, n, n, dimnames = list(est$estacion, est$estacion))
P.aj[cbind(mat$origen, mat$destino)] <- mat$p
X.aj <- colSums(m * P.aj * ins$F)   # salidas que implica la P ajustada, con todas las estaciones
ref.cobertura <- function(filas, tam) rowMeans(replicate(B, {
  sim <- matrix(0, n, n); for (k in filas) sim[k, ] <- rmultinom(1, tam[k], P.aj[k, ])
  cobertura(filas.p(sim), filas, X.aj)
}))
enc2 <- which(rowSums(y2) > 0)
cob <- rbind(eodi_encuestados = c(cobertura(filas.p(y1), comun, X), ref = ref.cobertura(comun, rowSums(y1))),
             mod_encuestados  = c(cobertura(filas.p(y2), comun, X), ref = ref.cobertura(comun, rowSums(y2))),
             mod_todos        = c(cobertura(filas.p(y2), enc2, X), ref = ref.cobertura(enc2, rowSums(y2))))

# Otras cifras del texto: tiempo medio en vehículo, viajes cortos y destinos en que más difieren
tiempo <- function(Y) sum(Y * ins$c.min[comun, ]) / sum(Y)
cortos <- function(Y) { cm <- ins$c.min[comun, ]; c(menos5 = sum(Y[cm < 5]), de5a15 = sum(Y[cm >= 5 & cm < 15])) / sum(Y) }
dif <- data.table(nombre = est$nombre, eodi = colSums(y1[comun, ]) / sum(y1[comun, ]),
                  mod = colSums(y2[comun, ]) / sum(y2[comun, ]))[, d := eodi - mod]

cat(sprintf('\nOrígenes con las dos fuentes: %d\n', length(comun)))
cat(sprintf('MOD 2023-I frente a 2023-II: VT ponderada %.3f (mediana %.3f)\n', vt.semestres, median(estab$vt)))
cat('EODI frente a MOD (observada y referencia de muestreo):\n'); print(round(eodi.mod, 3))
cat('Cobertura de las salidas de 2026 (sd del log; ceros; cociente de la zona Caracas):\n'); print(round(cob, 3))
cat(sprintf('Tiempo medio en vehículo: EODI %.1f, MOD %.1f min\n', tiempo(y1[comun, ]), tiempo(y2[comun, ])))
cat('Viajes de menos de 5 y de 5 a 15 min:\n'); print(round(rbind(eodi = cortos(y1[comun, ]), mod = cortos(y2[comun, ])), 3))
cat('Destinos con más peso en la EODI y en la MOD (diferencia de cuotas):\n')
print(rbind(dif[order(-d)][1:5], dif[order(d)][1:5]), digits = 2)
fwrite(data.table(cifra = c('vt_semestres', names(eodi.mod), paste(rep(rownames(cob), ncol(cob)), rep(colnames(cob), each = nrow(cob)), sep = '_')),
                  valor = c(vt.semestres, eodi.mod, as.vector(cob))),
       file.path(dir.resultados, 'consistencia_fuentes.csv'))
