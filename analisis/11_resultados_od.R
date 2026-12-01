# Resultados del ajuste OD para el cap. 6 (§6.2): figura de la impedancia y cifras del texto.
# Lee las cadenas del 09 (variante b) y la matriz posterior que guardó. Guarda:
#  - monografia/figuras/od_impedancia.pdf: impedancia posterior (media e IC 90 %) con la
#    distribución del tiempo mínimo en vehículo c_ij de los viajes según lambda (el costo del
#    modelo OD, no el costo generalizado de la asignación)
#  - od_am_v2_cifras.csv: las cifras que cita el texto
# Requiere 07 y 09.

source('analisis/00_configuracion.R')

variante <- 2L
ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
est <- ins$estaciones
archivos <- list.files(file.path(dir.resultados, 'cadenas', sprintf('real_v%d', variante)),
                       pattern = '\\.csv$', full.names = TRUE)
d <- as.data.table(posterior::as_draws_df(
  cmdstanr::read_cmdstan_csv(archivos, variables = c('a_imp', 'b_imp', 'e', 'mu'))$post_warmup_draws))

matriz <- fread(file.path(dir.resultados, sprintf('od_am_v%d_matriz.csv', variante)))
matriz[, costo := ins$c.min[cbind(match(origen, est$estacion), match(destino, est$estacion))]]
nombre <- setNames(est$nombre, est$estacion)

# Impedancia relativa: c^a exp(-b c), normalizada a su máximo en cada extracción
cc <- seq(1, 90, by = 0.5)
H <- sapply(seq_len(nrow(d)), function(r) {
  f <- d$a_imp[r] * log(cc) - d$b_imp[r] * cc / 60
  exp(f - max(f))
})
banda <- apply(H, 1, quantile, c(.05, .5, .95))

# Con idioma <- 'en' antes del source() guarda la versión en inglés en articulo/plots/
en <- get0('idioma', ifnotfound = 'es') == 'en'
if (en) dir.create('articulo/plots', recursive = TRUE, showWarnings = FALSE)
pdf(if (en) 'articulo/plots/od_impedancia.pdf' else 'monografia/figuras/od_impedancia.pdf', width = 6.5, height = 3.6)
par(mar = c(4, 4.2, 1, 4.2))
hist(matriz[, rep(costo, round(lambda))], breaks = seq(0, 120, 5), xlim = c(0, 90), freq = FALSE,
     col = 'grey90', border = 'grey70', main = '', axes = FALSE, xlab = '', ylab = '')
axis(4); mtext(if (en) 'Density of trips' else 'Densidad de los viajes', side = 4, line = 2.8)
par(new = TRUE)
plot(cc, banda[2, ], type = 'n', ylim = c(0, 1), xlim = c(0, 90),
     xlab = if (en) expression('Minimum in-vehicle time ' * c[ij] * ' (minutes)') else expression('Tiempo mínimo en vehículo ' * c[ij] * ' (minutos)'),
     ylab = if (en) 'Relative impedance' else 'Impedancia relativa')
polygon(c(cc, rev(cc)), c(banda[1, ], rev(banda[3, ])), col = adjustcolor('steelblue', 0.3), border = NA)
lines(cc, banda[2, ], col = 'steelblue4', lwd = 2)
dev.off()

# Cifras ------------------------------------------------------------------------------------------

total <- rowSums(d[, sprintf('mu[%d]', seq_len(nrow(est))), with = FALSE])
pico <- 60 * d$a_imp / d$b_imp
enc  <- which(rowSums(ins$y) > 0); enc2 <- which(rowSums(ins$y.mod) > 0)
matriz[, fuente := fifelse(match(origen, est$estacion) %in% enc, 'EODI y MOD',
                   fifelse(match(origen, est$estacion) %in% enc2, 'solo MOD', 'ninguna'))]
matriz[, ancho := (lambda_q95 - lambda_q05) / lambda]

cifras <- rbind(
  data.table(cifra = c('pico_min_media', 'pico_min_q05', 'pico_min_q95'), valor = c(mean(pico), quantile(pico, c(.05, .95)))),
  data.table(cifra = c('viajes_media', 'viajes_q05', 'viajes_q95'), valor = c(mean(total), quantile(total, c(.05, .95)))),
  data.table(cifra = 'costo_medio_viaje', valor = matriz[, sum(lambda * costo) / sum(lambda)]),
  data.table(cifra = 'costo_mediano_viaje', valor = matriz[, { o <- order(costo); costo[o][which(cumsum(lambda[o]) >= sum(lambda) / 2)[1]] }]),
  matriz[lambda >= 50, .(cifra = paste0('ancho_ic_relativo_mediano_', fuente), valor = median(ancho)), by = fuente][, .(cifra, valor)],
  data.table(cifra = 'pares_lambda_50', valor = matriz[, sum(lambda >= 50)]),
  data.table(cifra = 'fraccion_viajes_pares_50', valor = matriz[, sum(lambda[lambda >= 50]) / sum(lambda)]))
print(cifras, digits = 4)
fwrite(cifras, file.path(dir.resultados, sprintf('od_am_v%d_cifras.csv', variante)))

cat('\nLos diez pares con más viajes\n')
print(matriz[order(-lambda)][1:10, .(origen = nombre[as.character(origen)], destino = nombre[as.character(destino)],
                                     lambda = round(lambda), q05 = round(lambda_q05), q95 = round(lambda_q95),
                                     costo = round(costo))])
