# Descriptivo de la red troncal en espacio L (estaciones y tramos entre paradas consecutivas).
# Conectividad fuerte y débil por separado; transitividad, asortatividad y núcleo sobre el grafo
# no dirigido subyacente.

source('analisis/00_configuracion.R')

oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))
vert   <- oferta$estaciones[estacion %in% c(oferta$tramos$desde, oferta$tramos$hacia), .(estacion, nombre, lat, lon)]

g    <- graph_from_data_frame(oferta$tramos[, .(desde, hacia, viajes, rutas, km)], directed = TRUE, vertices = vert)
g.nd <- if (exists('as_undirected')) as_undirected(g, mode = 'collapse') else as.undirected(g, mode = 'collapse')

k <- degree(g.nd)

# Viajes de día hábil que paran en cada estación, contados una vez (la suma de los viajes de los
# tramos de entrada y de salida contaba casi dos veces cada viaje que pasa)
pasan <- oferta$st[trip_id %in% oferta$viajes[habil == TRUE, trip_id] & !is.na(estacion),
                   .(viajes = uniqueN(trip_id)), by = estacion]
estaciones <- data.table(estacion = V(g)$name, nombre = V(g)$nombre, grado = k,
                         viajes = pasan$viajes[match(V(g)$name, as.character(pasan$estacion))],
                         intermediacion = betweenness(g, directed = TRUE, weights = NA, normalized = TRUE),
                         nucleo = coreness(g.nd))

res <- resumen(
  'Estaciones'                         = vcount(g),
  'Tramos dirigidos | no dirigidos'    = c(ecount(g), ecount(g.nd)),
  'Densidad'                           = round(edge_density(g), 4),
  'Reciprocidad'                       = round(reciprocity(g), 3),
  'Componentes fuertes | débiles'      = c(components(g, 'strong')$no, components(g, 'weak')$no),
  'Diámetro (saltos)'                  = diameter(g, directed = TRUE, weights = NA),
  'Distancia media (saltos)'           = round(mean_distance(g, directed = TRUE, weights = NA), 2),
  'Grado (media | mediana | máx.)'     = c(round(mean(k), 2), median(k), max(k)),
  'kappa = <k^2>/<k>'                  = round(mean(k^2) / mean(k), 2),
  'Transitividad'                      = round(transitivity(g.nd, type = 'global'), 3),
  'Asortatividad por grado'            = round(assortativity_degree(g.nd, directed = FALSE), 3),
  'Conectividad de vértices | aristas' = c(vertex_connectivity(g.nd), edge_connectivity(g.nd)),
  'Puntos de articulación'             = length(articulation_points(g.nd)),
  'Núcleo máximo | estaciones en él'   = c(max(estaciones$nucleo), sum(estaciones$nucleo == max(estaciones$nucleo)))
)
print(res)
print(estaciones[order(-intermediacion)][1:10])
print(estaciones[order(-viajes)][1:10])
print(round(cor(estaciones[, .(grado, viajes, intermediacion)], method = 'spearman'), 2))

fwrite(res,        file.path(dir.resultados, 'red_resumen.csv'))
fwrite(estaciones, file.path(dir.resultados, 'red_estaciones.csv'))
saveRDS(g, file.path(dir.resultados, 'red_troncal_L.rds'))

pdf(file.path(dir.figuras, 'grado.pdf'), width = 7, height = 3.5)
par(mfrow = c(1, 2), mar = c(4, 4.5, 1, 1))
barplot(table(k), col = 'grey40', border = NA, las = 1, xlab = 'Grado', ylab = 'Estaciones')
kk <- sort(unique(k))
plot(kk, sapply(kk, function(x) mean(k >= x)), log = 'y', pch = 19, las = 1, xlab = 'Grado k', ylab = expression(P(K >= k)))   # plotmath: el pdf() no tiene el carácter ≥
dev.off()
