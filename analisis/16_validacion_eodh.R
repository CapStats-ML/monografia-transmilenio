# Validación externa con la EODH y líneas base (plan del 5 nov 2026, A2 y A3; director, 3 nov). La EODH
# no entra al ajuste. Se toman sus etapas en TransMilenio con abordaje y bajada en la red de 2026 cuyo
# viaje llega al destino dentro de la ventana de salida de los conteos (6:15-9:15), con los destinos
# cerrados reasignados como en el 07 (D4) y sin las subidas en estaciones cerradas. Se comparan cinco
# distribuciones de destinos:
#  - el modelo, variantes (b) y (a): media posterior de p, del 09;
#  - independencia: p_ij proporcional a las salidas de j (lo que da tomogravity con solo totales);
#  - IPF sembrado con la EODI o con la MOD, con las entradas y salidas de 2026 como márgenes. La semilla
#    de cada fila es su distribución en la fuente más 1e-4 por celda; las filas sin la fuente, uniformes.
# Medidas, sobre las etapas de la EODH sin ponderar (como la EODI en el modelo):
#  - puntaje logarítmico medio por etapa, log p_ij del destino observado (p truncada en 1e-4);
#  - variación total (VT) de la matriz entre zonas de origen y de destino, y mediana, entre estaciones
#    de origen con al menos 20 etapas, de la VT entre zonas de destino. Cada una con su referencia: la
#    que se obtendría si la distribución comparada fuera la verdadera (muestras multinomiales con los
#    tamaños de la EODH);
#  - cobertura de las salidas de 2026: sd del log, como en el 10.
# Guarda od_am_validacion_eodh.csv. Requiere 04, 07 y 09 (las dos variantes).

source('analisis/00_configuracion.R')

set.seed(20261107)
B <- 200
piso <- 1e-4

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
est <- ins$estaciones; red <- est$estacion; n <- length(red)
m <- colMeans(ins$N, na.rm = TRUE); X <- colMeans(ins$X, na.rm = TRUE)

# Etapas de la EODH en la punta de la mañana ------------------------------------------------------

etapas <- fread(file.path(dir.resultados, 'eodh_etapas_tm.csv'), colClasses = list(character = c('abordaje', 'bajada')),
                encoding = 'UTF-8')
viajes <- fread(file.path(encuesta.dir, 'EODH', '04_Base de datos sin procesar', 'e. Modulo_viajes.csv'), sep = ';',
                encoding = 'Latin-1', colClasses = 'character', select = c('KEY', 'd28'))
minutos <- function(h) {   # "8:00:00 a. m." -> minutos del día
  p <- regmatches(h, regexec('^(\\d+):(\\d+)', h))
  hh <- as.integer(vapply(p, `[`, '', 2)) %% 12 + 12 * grepl('p', h)
  60 * hh + as.integer(vapply(p, `[`, '', 3))
}
viajes[, llegada := minutos(d28)]
etapas[viajes, on = c(PARENT_KEY = 'KEY'), llegada := i.llegada]

# D4, como en el 07: un destino cerrado en 2026 pasa a la estación abierta más cercana de su bloque
todas <- as.data.table(leer.gtfs('stops.txt'))[location_type == '1',
  .(estacion = stop_id, lat = as.numeric(stop_lat), lon = as.numeric(stop_lon))]
bloque <- function(e) { k <- as.integer(e); ifelse(k >= 10000, k %/% 1000, k %/% 100) }
cerradas <- todas[estacion %in% setdiff(etapas$bajada, red)]
cerradas[, destino := vapply(seq_len(.N), function(k) {
  d <- haversine(lat[k], lon[k], est$lat, est$lon)
  mismo <- bloque(est$estacion) == bloque(estacion[k])
  if (any(mismo)) d[!mismo] <- Inf
  est$estacion[which.min(d)]
}, character(1))]
etapas[, j := fifelse(bajada %in% cerradas$estacion, cerradas$destino[match(bajada, cerradas$estacion)], bajada)]

am <- etapas[abordaje %in% red & j %in% red & abordaje != j & llegada >= ins$salida[1] & llegada < ins$salida[2]]
cat(sprintf('Etapas de la EODH con OD en la red: %d; en la punta de la mañana: %d, de %d orígenes\n',
            etapas[abordaje %in% red & j %in% red & abordaje != j, .N], nrow(am), uniqueN(am$abordaje)))
H <- matrix(0, n, n, dimnames = list(red, red))
cuenta <- am[, .N, by = .(abordaje, j)]
H[cbind(match(cuenta$abordaje, red), match(cuenta$j, red))] <- cuenta$N
nh <- rowSums(H)

# Distribuciones de destinos que se comparan ------------------------------------------------------

desde.matriz <- function(variante) {
  mat <- fread(file.path(dir.resultados, sprintf('od_am_v%d_matriz.csv', variante)), colClasses = list(character = c('origen', 'destino')))
  P <- matrix(0, n, n, dimnames = list(red, red)); P[cbind(mat$origen, mat$destino)] <- mat$p; P
}
filas <- function(L) L / rowSums(L)
sin.diag <- function(L) { diag(L) <- 0; L }
ipf <- function(S, fil, col, iter = 1000) {
  for (k in seq_len(iter)) {
    S <- S * (fil / rowSums(S))
    S <- sweep(S, 2, col / colSums(S), '*')
  }
  S
}
semilla <- function(Y) {
  S <- matrix(1 / (n - 1), n, n)
  con <- rowSums(Y) > 0
  S[con, ] <- Y[con, ] / rowSums(Y[con, ]) + piso
  sin.diag(S)
}
col <- X / sum(X) * sum(m)
P <- list(`Modelo (b)` = desde.matriz(2), `Modelo (a)` = desde.matriz(1),
          `Independencia` = filas(sin.diag(matrix(X, n, n, byrow = TRUE))),
          `IPF con la EODI` = filas(ipf(semilla(ins$y), m, col)),
          `IPF con la MOD` = filas(ipf(semilla(ins$y.mod), m, col)))

# Medidas -----------------------------------------------------------------------------------------

zd <- est$zona
a.zonas <- function(E) rowsum(t(rowsum(t(E), zd)), zd)          # zona de origen x zona de destino
vt <- function(a, b) 0.5 * sum(abs(a / sum(a) - b / sum(b)))
grandes <- which(nh >= 20)
medidas <- function(Hm, Pm) {
  E <- nh * Pm
  c(vt_zonas = vt(a.zonas(Hm), a.zonas(E)),
    vt_estacion = median(vapply(grandes, function(i) vt(rowsum(Hm[i, ], zd), rowsum(E[i, ], zd)), numeric(1))))
}
simular <- function(Pm) {
  S <- matrix(0, n, n); for (i in which(nh > 0)) S[i, ] <- rmultinom(1, nh[i], Pm[i, ]); S
}
cobertura <- function(Pm) {
  imp <- colSums(m * Pm * ins$F); r <- (imp / sum(imp)) / (X / sum(X))
  sd(log(r[X > 200 & imp > 0]))
}
tabla <- rbindlist(lapply(names(P), function(k) {
  Pm <- P[[k]]
  obs <- medidas(H, Pm)
  ref <- rowMeans(replicate(B, medidas(simular(Pm), Pm)))
  data.table(distribucion = k, log_score = sum(H * log(pmax(Pm, piso))) / sum(H),
             vt_zonas = obs[['vt_zonas']], vt_zonas_ref = ref[['vt_zonas']],
             vt_estacion = obs[['vt_estacion']], vt_estacion_ref = ref[['vt_estacion']],
             cobertura_sd_log = cobertura(Pm))
}))
tabla[, log_score_dif := log_score - log_score[distribucion == 'Modelo (b)']]
cat(sprintf('Orígenes con al menos 20 etapas: %d\n', length(grandes)))
print(tabla, digits = 3)
fwrite(tabla, file.path(dir.resultados, 'od_am_validacion_eodh.csv'))

# Error estándar de la diferencia de puntajes frente al modelo (b), por etapa
ls.etapa <- function(Pm) log(pmax(Pm[cbind(match(am$abordaje, red), match(am$j, red))], piso))
base <- ls.etapa(P[['Modelo (b)']])
cat('\nDiferencia de puntaje logarítmico total frente al modelo (b) y su error estándar\n')
print(rbindlist(lapply(names(P)[-1], function(k) {
  d <- ls.etapa(P[[k]]) - base
  data.table(distribucion = k, diferencia = sum(d), ee = sqrt(length(d)) * sd(d))
})), digits = 4)
