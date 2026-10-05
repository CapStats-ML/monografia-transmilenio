# ------------------- CARACTERIZACIÓN DE LA RED TRONCAL (CAPÍTULO 4, SECCIÓN 4.4) ------------------
# Descriptivo de la red en espacio L (estaciones y tramos entre paradas consecutivas), construida
# viaje por viaje en 02_gtfs_oferta.R. En un grafo dirigido se reporta por separado la conectividad
# fuerte y débil, y la transitividad se calcula sobre el grafo no dirigido subyacente.
#
# Requiere haber corrido 02_gtfs_oferta.R.
# Salidas: analisis/resultados/red_estaciones.csv, red_resumen.csv y monografia/figuras/grado.pdf

source('analisis/00_configuracion.R')

encabezado('CARACTERIZACIÓN DE LA RED TRONCAL')

oferta <- readRDS(file.path(dir.resultados, 'oferta_troncal.rds'))

# ------------------------------------- GRAFO ---------------------------------------------

g <- graph_from_data_frame(oferta$tramos[, .(desde, hacia, viajes, rutas, km)],
                           directed = TRUE,
                           vertices = oferta$estaciones[estacion %in% c(oferta$tramos$desde, oferta$tramos$hacia),
                                                        .(estacion, nombre, lat, lon)])

# grafo no dirigido subyacente (la función cambió de nombre en igraph 2.1)
g.nd <- if (exists('as_undirected')) as_undirected(g, mode = 'collapse') else as.undirected(g, mode = 'collapse')

# ------------------------------------- MEDIDAS ---------------------------------------------

grado.in   <- degree(g, mode = 'in')
grado.out  <- degree(g, mode = 'out')
grado.nd   <- degree(g.nd)
fuerza     <- strength(g, mode = 'all', weights = E(g)$viajes)        # viajes diarios que pasan
interm     <- betweenness(g, directed = TRUE, weights = NA, normalized = TRUE)
nucleo     <- coreness(g.nd)

fuerte <- components(g, mode = 'strong')
debil  <- components(g, mode = 'weak')

k  <- grado.nd
kappa <- mean(k^2) / mean(k)

estaciones <- data.table(estacion = V(g)$name, nombre = V(g)$nombre,
                         grado.entrada = grado.in, grado.salida = grado.out, grado.nd = grado.nd,
                         viajes.diarios = fuerza, intermediacion = interm, k.core = nucleo)

# ------------------------------------- RESULTADOS ---------------------------------------------

resultado('Estaciones (vértices)', vcount(g))
resultado('Tramos dirigidos | aristas no dirigidas', c(ecount(g), ecount(g.nd)))
resultado('Densidad (dirigida)', round(edge_density(g), 4))
resultado('Reciprocidad', round(reciprocity(g), 3))
resultado('Componentes fuertes: número | tamaño de la mayor', c(fuerte$no, max(fuerte$csize)))
resultado('Componentes débiles: número | tamaño de la mayor', c(debil$no, max(debil$csize)))
resultado('Diámetro (saltos, dirigido)', diameter(g, directed = TRUE, unconnected = TRUE, weights = NA))
resultado('Distancia media (saltos, dirigido)', round(mean_distance(g, directed = TRUE, unconnected = TRUE, weights = NA), 2))
resultado('Grado no dirigido: media | mediana | máximo', c(round(mean(k), 2), median(k), max(k)))
resultado('Grado de entrada | salida: máximos', c(max(grado.in), max(grado.out)))
resultado('kappa = <k^2>/<k> (no dirigido)', round(kappa, 2))
resultado('f_c de Molloy-Reed = 1 - 1/(kappa - 1)', round(1 - 1 / (kappa - 1), 3))
resultado('Transitividad global (no dirigido)', round(transitivity(g.nd, type = 'global'), 3))
resultado('Asortatividad por grado (no dirigido)', round(assortativity_degree(g.nd, directed = FALSE), 3))
resultado('Conectividad de vértices | de aristas (no dirigido)', c(vertex_connectivity(g.nd), edge_connectivity(g.nd)))
resultado('Puntos de articulación', length(articulation_points(g.nd)))
resultado('k-core: máximo | estaciones en el núcleo máximo', c(max(nucleo), sum(nucleo == max(nucleo))))
resultado('Distribución de grado (grado:estaciones)', paste(names(table(k)), table(k), sep = ':'))

cat('\nLas 10 estaciones con mayor intermediación\n')
print(estaciones[order(-intermediacion)][1:10, .(nombre, intermediacion = round(intermediacion, 3), grado.nd, viajes.diarios)])

cat('\nLas 10 estaciones con más viajes programados pasando por ellas (día hábil)\n')
print(estaciones[order(-viajes.diarios)][1:10, .(nombre, viajes.diarios, grado.nd, intermediacion = round(intermediacion, 3))])

cat('\nCorrelación de Spearman entre grado, viajes e intermediación\n')
print(round(cor(estaciones[, .(grado.nd, viajes.diarios, intermediacion)], method = 'spearman'), 2))

# ------------------------------------- GUARDAR ---------------------------------------------

fwrite(estaciones, file.path(dir.resultados, 'red_estaciones.csv'))
saveRDS(g, file.path(dir.resultados, 'red_troncal_L.rds'))

pdf(file.path(dir.figuras, 'grado.pdf'), width = 7, height = 3.5)
par(mfrow = c(1, 2), mar = c(4, 4.5, 1, 1))
barplot(table(k), col = 'grey40', border = NA, las = 1, xlab = 'Grado (no dirigido)', ylab = 'Estaciones')
ccdf <- sapply(sort(unique(k)), function(x) mean(k >= x))
plot(sort(unique(k)), ccdf, log = 'y', pch = 19, las = 1,
     xlab = 'Grado k', ylab = 'P(K ≥ k)')
dev.off()

cat('\nListo. Copia todo lo impreso desde la línea "==== CARACTERIZACIÓN DE LA RED TRONCAL ====".\n')
