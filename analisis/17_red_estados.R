# Red de estados estación-ruta, punta AM (cap. 2, red de estados; cap. 5, §5.1; plan del 5 nov, B).
# Capas: cada route_id del GTFS (un solo sentido) es una capa; sus vértices (r, v) son estar a bordo de
# r en la estación v. Cada estación tiene además tres vértices: O (entrada), D (salida) y A (andén de
# transbordo). Aristas:
#  - recorrido (r, v) -> (r, v'): tiempo mediano del tramo en los viajes de r en la punta;
#  - abordaje O_v -> (r, v) y transbordo A_v -> (r, v): con la frecuencia de r en v en la punta;
#  - descenso (r, v) -> A_v y llegada (r, v) -> D_v, sin costo.
# La penalidad se cobra al reabordar desde A, así que no se cobra en el destino final. La espera no va
# en las aristas: la asignación por estrategias óptimas la calcula con las frecuencias de las líneas
# que se esperan juntas. Para verificar la red se usa el camino mínimo con costo generalizado
#   tiempo a bordo + beta_espera * eta / frecuencia + penalidad por transbordo,
# con eta = 1/2 (llegadas regulares de buses y pasajeros). Verificación:
#  - el tiempo a bordo del camino no baja del espacio L con el tramo más rápido de cualquier ruta (cota
#    exacta), y se compara con el espacio L del 07, que usa la mediana de cada tramo entre rutas;
#  - el porcentaje de viajes con transbordo, en los pares de la EODI de la mañana, frente al declarado,
#    con sensibilidad a la penalidad y al peso de la espera.
# Guarda red_estados.rds (vértices, aristas y parámetros), red_estados_resumen.csv y
# red_estados_transbordos.csv. Requiere 02, 04, 07 y 09 (matriz de la variante b, para pesar por lambda).

source('analisis/00_configuracion.R')

ventana     <- c(6, 8) * 3600   # las dos horas con más salidas, como el intervalo de la punta del 02
beta.espera <- 1.5              # peso de la espera en tiempo a bordo; Wardman (2004): 1,59 en bus urbano
eta         <- 0.5              # espera media = eta * intervalo
penalidad   <- 10               # minutos por transbordo; García-Martínez et al. (2018): 15 a 18 en Madrid; sensibilidad de 0 a 20

ins    <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
red <- ins$estaciones$estacion; n <- length(red)

# Paradas y tramos de cada ruta en la punta ---------------------------------------------------------

st <- oferta$st[trip_id %in% oferta$viajes[habil == TRUE]$trip_id & estacion %in% red]
setorder(st, trip_id, stop_sequence)
st <- st[st[, .I[estacion != shift(estacion, fill = '')], by = trip_id]$V1]   # dos vagones seguidos: una parada
st[, `:=`(sig = shift(estacion, type = 'lead'), t.sig = shift(t, type = 'lead')), by = trip_id]
punta <- st[t >= ventana[1] & t < ventana[2]]

paradas <- punta[, .(frecuencia = .N / diff(ventana) * 60), by = .(route_id, estacion)]   # buses por minuto
tramos  <- punta[!is.na(sig), .(tiempo = pmax(median(t.sig - t) / 60, 0.5)), by = .(route_id, desde = estacion, hacia = sig)]

# Vértices y aristas ---------------------------------------------------------------------------------

vr <- function(r, v) paste('R', r, v, sep = ':')
aristas <- rbind(
  tramos[, .(desde = vr(route_id, desde), hacia = vr(route_id, hacia), tipo = 'recorrido', route_id, tiempo, frecuencia = NA_real_)],
  paradas[, .(desde = paste0('O:', estacion), hacia = vr(route_id, estacion), tipo = 'abordaje', route_id, tiempo = 0, frecuencia)],
  paradas[, .(desde = paste0('A:', estacion), hacia = vr(route_id, estacion), tipo = 'transbordo', route_id, tiempo = 0, frecuencia)],
  paradas[, .(desde = vr(route_id, estacion), hacia = paste0('A:', estacion), tipo = 'descenso', route_id, tiempo = 0, frecuencia = NA_real_)],
  paradas[, .(desde = vr(route_id, estacion), hacia = paste0('D:', estacion), tipo = 'llegada', route_id, tiempo = 0, frecuencia = NA_real_)])
vertices <- data.table(nombre = unique(c(paste0(rep(c('O:', 'D:', 'A:'), each = n), red), aristas$desde, aristas$hacia)))
vertices[, tipo := c(O = 'entrada', D = 'salida', A = 'andén', R = 'a bordo')[substr(nombre, 1, 1)]]

costo <- function(a, beta.espera, penalidad)
  a$tiempo + fifelse(a$tipo %in% c('abordaje', 'transbordo'), beta.espera * eta / a$frecuencia, 0) +
  fifelse(a$tipo == 'transbordo', penalidad, 0)
g <- graph_from_data_frame(aristas[, .(desde, hacia)], directed = TRUE, vertices = vertices[, .(nombre)])

# Caminos mínimos de cada entrada a cada salida: costo, tiempo a bordo, espera y transbordos
caminos <- function(beta.espera, penalidad) {
  w <- costo(aristas, beta.espera, penalidad)
  rbindlist(lapply(seq_len(n), function(i) {
    sp <- suppressWarnings(shortest_paths(g, from = paste0('O:', red[i]), to = paste0('D:', red), weights = w, output = 'epath'))$epath
    rbindlist(lapply(seq_len(n), function(j) {
      e <- as.integer(sp[[j]])
      data.table(i = i, j = j, costo = if (length(e)) sum(w[e]) else Inf, a.bordo = sum(aristas$tiempo[e]),
                 espera = sum((w - aristas$tiempo - fifelse(aristas$tipo == 'transbordo', penalidad, 0))[e]),
                 transbordos = sum(aristas$tipo[e] == 'transbordo'),
                 estacion.t = if (any(aristas$tipo[e] == 'transbordo')) sub('^A:', '', aristas$desde[e][aristas$tipo[e] == 'transbordo'][1]) else NA_character_)
    }))
  }))[i != j]
}
base <- caminos(beta.espera, penalidad)
# Espacio L: el del 07 (mediana de cada tramo entre las rutas que lo recorren) y uno con el tramo más
# rápido de cualquier ruta en la punta, que es la cota inferior exacta del tiempo a bordo
gl <- graph_from_data_frame(tramos[, .(tiempo = min(tiempo)), by = .(desde, hacia)], directed = TRUE, vertices = data.frame(red))
L.min <- distances(gl, v = red, to = red, mode = 'out', weights = E(gl)$tiempo)
base[, `:=`(L = ins$c.min[cbind(i, j)], L.min = L.min[cbind(i, j)])]

# Pesos: lambda de la variante (b) y los pares de la EODI de la mañana con su transbordo declarado
mat <- fread(file.path(dir.resultados, 'od_am_v2_matriz.csv'), colClasses = list(character = c('origen', 'destino')))
base[, lambda := mat$lambda[match(paste(red[i], red[j]), paste(mat$origen, mat$destino))]]
eodi <- fread(file.path(dir.resultados, 'eodi_brt.csv'), encoding = 'UTF-8',
              colClasses = list(character = c('id_estacion', 'abordaje', 'salida', 'transbordo')))[
  periodo == 'AM' & abordaje %in% red & salida %in% red & abordaje != salida]
eodi[, `:=`(i = match(abordaje, red), j = match(salida, red), declara = transbordo %in% red)]

# Resumen ------------------------------------------------------------------------------------------

alcanzables <- base[is.finite(costo)]
resumen <- data.table(
  cifra = c('rutas_punta', 'vertices', 'vertices_a_bordo', 'aristas_recorrido', 'aristas_abordaje',
            'pares', 'pares_sin_camino', 'costo_medio', 'a_bordo_medio', 'L_medio',
            'pares_a_bordo_mayor_L', 'pares_a_bordo_menor_L', 'pares_a_bordo_menor_Lmin', 'pares_a_bordo_mayor_Lmin',
            'L_min_medio', 'a_bordo_sobre_L_lambda', 'a_bordo_sobre_Lmin_lambda', 'transbordos_lambda', 'con_transbordo_lambda',
            'eodi_encuestas', 'eodi_declara_transbordo', 'eodi_predicho_transbordo'),
  valor = c(uniqueN(paradas$route_id), nrow(vertices), sum(vertices$tipo == 'a bordo'), sum(aristas$tipo == 'recorrido'),
            sum(aristas$tipo == 'abordaje'), nrow(base), sum(!is.finite(base$costo)),
            mean(alcanzables$costo), mean(alcanzables$a.bordo), mean(alcanzables$L),
            mean(alcanzables$a.bordo > alcanzables$L + 0.5), mean(alcanzables$a.bordo < alcanzables$L - 0.5),
            sum(alcanzables$a.bordo < alcanzables$L.min - 1e-6), mean(alcanzables$a.bordo > alcanzables$L.min + 0.5),
            mean(alcanzables$L.min), alcanzables[, sum(lambda * a.bordo) / sum(lambda * L)],
            alcanzables[, sum(lambda * a.bordo) / sum(lambda * L.min)],
            alcanzables[, sum(lambda * transbordos) / sum(lambda)], alcanzables[, sum(lambda * (transbordos > 0)) / sum(lambda)],
            nrow(eodi), mean(eodi$declara),
            mean(base$transbordos[match(paste(eodi$i, eodi$j), paste(base$i, base$j))] > 0)))
print(resumen, digits = 4)

# Cota estructural: pares de la EODI sin ninguna ruta que pase por i y después por j en la punta. La
# EODI es de 2023 y la red de 2026; el 22 repite el cálculo con el GTFS de octubre de 2023 y muestra
# que el cambio de la oferta no explica la diferencia
pr <- punta[, .(route_id, trip_id, estacion)][, k := seq_len(.N), by = trip_id]
pr <- merge(pr, pr, by = c('route_id', 'trip_id'), allow.cartesian = TRUE)[k.x < k.y]
directos <- unique(pr[, paste(estacion.x, estacion.y)])
eodi[, directa := paste(abordaje, salida) %in% directos]
k <- match(paste(eodi$i, eodi$j), paste(base$i, base$j))
eodi[, `:=`(predicho = base$transbordos[k] > 0, estacion.p = base$estacion.t[k])]
cat(sprintf('\nEODI AM: sin ruta directa en 2026 %.3f; declaran transbordo %.3f (sin directa %.3f, con directa %.3f)\n',
            mean(!eodi$directa), mean(eodi$declara), eodi[directa == FALSE, mean(declara)], eodi[directa == TRUE, mean(declara)]))
cat(sprintf('Cuando la red y el encuestado transbordan, misma estación: %.3f\n',
            eodi[declara & predicho, mean(transbordo == estacion.p)]))
cat('Estaciones sin llegadas en la punta (sin servicio hacia ellas):',
    ins$estaciones[estacion %in% setdiff(red, punta$sig)]$nombre, '\n')
resumen <- rbind(resumen, data.table(cifra = c('eodi_sin_directa', 'eodi_declara_sin_directa', 'eodi_declara_con_directa', 'eodi_misma_estacion'),
  valor = c(mean(!eodi$directa), eodi[directa == FALSE, mean(declara)], eodi[directa == TRUE, mean(declara)],
            eodi[declara & predicho, mean(transbordo == estacion.p)])))

cat('\nEstaciones de transbordo: declaradas en la EODI y predichas en los mismos pares (%)\n')
pred <- base[eodi[, .(i, j)], on = c('i', 'j')][!is.na(estacion.t), .N, by = estacion.t]
decl <- eodi[declara == TRUE, .N, by = .(estacion.t = transbordo)]
comp <- merge(decl[, .(estacion.t, declaradas = round(100 * N / sum(N), 1))],
              pred[, .(estacion.t, predichas = round(100 * N / sum(N), 1))], by = 'estacion.t', all = TRUE)
comp[ins$estaciones, on = c(estacion.t = 'estacion'), nombre := i.nombre]
print(comp[order(-declaradas)][1:12, .(nombre, declaradas, predichas)])

# Sensibilidad: porcentaje de encuestas de la EODI con transbordo según la penalidad y la espera
sens <- rbindlist(lapply(c(1, 1.5, 2), function(be) rbindlist(lapply(c(0, 5, 10, 15, 20), function(pe) {
  cm <- if (be == beta.espera && pe == penalidad) base else caminos(be, pe)
  k <- match(paste(eodi$i, eodi$j), paste(cm$i, cm$j))
  data.table(beta_espera = be, penalidad = pe, con_transbordo = mean(cm$transbordos[k] > 0),
             transbordos_medios = mean(cm$transbordos[k]))
}))))
sens[, declarado := mean(eodi$declara)]
cat('\nSensibilidad del porcentaje con transbordo\n'); print(sens, digits = 3)

saveRDS(list(vertices = vertices, aristas = aristas, estaciones = red,
             parametros = list(ventana = ventana, beta.espera = beta.espera, eta = eta, penalidad = penalidad)),
        file.path(dir.resultados, 'red_estados.rds'))
fwrite(resumen, file.path(dir.resultados, 'red_estados_resumen.csv'))
fwrite(sens, file.path(dir.resultados, 'red_estados_transbordos.csv'))
