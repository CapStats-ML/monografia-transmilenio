# Ajuste del modelo OD bayesiano a los datos reales, punta AM (propuesta §2; cap. 5, §5.2).
# Usa od_am_mod.stan: dos fuentes de destinos, la EODI y la MOD de TMSA, cada una por sus grupos de
# destino y con Dirichlet-multinomial, y evasión global con previa del índice de TMSA. Los intentos
# anteriores (od_am_rapido y od_am_agrupado, solo con la EODI) fabricaron orígenes subiendo la
# evasión por estación o por zona (bitácora, 27 oct). Valores iniciales cerca de los datos, como en
# el 08 (sin ellos las cadenas caen en la cresta e -> 1, kappa -> 0). Guarda:
#  - las cadenas en resultados/cadenas/real_v<variante>/
#  - od_am_v<variante>_resumen.csv: escalares con R̂ y ESS, y peores R̂/ESS por grupo de vectores
#  - od_am_v<variante>_matriz.csv: p_ij y lambda_ij = mu_i p_ij (media e IC 90 %) por par de estaciones
#  - od_am_v<variante>_ajuste.csv: chequeo predictivo por estación (entradas, salidas, EODI, MOD)
#  - od_am_v<variante>_loo.rds: PSIS-LOO por estación, de la EODI y de la MOD, para comparar las variantes
#  - trazas_od_am_v<variante>.pdf
# Requiere 07 y cmdstanr.

source('analisis/00_configuracion.R')
library(cmdstanr)

# Variante, evasión de referencia e iteraciones se pueden fijar en la sesión antes del source(), p. ej.
# variante <- 1L; source('analisis/09_ajuste_od.R'). Si no, toman los valores de abajo.
variante <- get0('variante', ifnotfound = 2L)   # 1 gravedad pura, 2 eps por par de zonas, 3 eps por
                                                # par de estaciones; la 2 es la principal (director, 3 nov)
e0       <- get0('e0', ifnotfound = 0.18) # evasión de referencia: índice troncal 2026-I de TMSA (17,97 %,
                                          # radicado 2026-ER-59281); fija el nivel de mu (§5.2.6, punto 3)
e.sd     <- 0.03 # desviación de su previa: cubre los semestres 2025-I a 2026-I (13,9 % a 18,0 %) y que
                 # el índice es de todo el día, no de la punta AM
iter     <- get0('iter', ifnotfound = c(calentamiento = 1000, muestreo = 4000))
                 # con 8000 (28 oct) el ESS mínimo de beta fue 2706; con 4000 queda por encima de 1000
sufijo   <- if (e0 == 0.18) '' else sprintf('_e%02.0f', 100 * e0)   # el análisis de sensibilidad no pisa
set.seed(20261027)

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
n <- nrow(ins$estaciones); D <- nrow(ins$N)
zonas <- factor(ins$estaciones$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g <- log(ins$c.min); diag(g) <- 0   # impedancia gamma: a log c - b c, con c en horas en el segundo término
h <- ins$c.min / 60; diag(h) <- 0

obsN <- which(!is.na(ins$N), arr.ind = TRUE)   # columnas: día, estación
obsX <- which(!is.na(ins$X), arr.ind = TRUE)
enc  <- which(rowSums(ins$y) > 0)
m.obs <- colMeans(ins$N, na.rm = TRUE)          # entradas registradas medias por estación
grupo <- ins$estaciones$grupo; K <- max(grupo)
agrupar <- function(Y) t(rowsum(t(Y), grupo))   # encuesta por grupo de destino
y.g <- agrupar(ins$y[enc, , drop = FALSE])
enc2 <- which(rowSums(ins$y.mod) > 0)               # orígenes con viajes en la MOD
grupo2 <- ins$estaciones$grupo.mod; K2 <- max(grupo2)
agrupar2 <- function(Y) t(rowsum(t(Y), grupo2))
y2.g <- agrupar2(ins$y.mod[enc2, , drop = FALSE])

datos <- list(n = n, D = D, Z = Z, zona = zona, g = g, h = h, F = ins$F,
              KN = nrow(obsN), iN = obsN[, 2], dN = obsN[, 1], N = ins$N[obsN],
              KX = nrow(obsX), jX = obsX[, 2], dX = obsX[, 1], X = ins$X[obsX],
              K = K, grupo = grupo, S = length(enc), fila = enc, y = y.g,
              K2 = K2, grupo2 = grupo2, S2 = length(enc2), fila2 = enc2, y2 = y2.g,
              log_m0 = log(m.obs), e0 = e0, e_sd = e.sd, variante = variante)

# Ajuste ------------------------------------------------------------------------------------------

iniciales <- function()
  list(log_m = log(m.obs) + rnorm(n, 0, 0.05), e = e0, kappa = runif(1, 0.7, 0.95),
       a_imp = runif(1, 0, 1), b_imp = runif(1, 1, 3),
       alpha_enc = 300, alpha_mod = 300,
       sigma_beta = 1, phi_N = 100, phi_X = 100, sigma_dia = 0.05, dia_raw = rnorm(D, 0, 0.1))

dir.cadenas <- file.path(dir.resultados, 'cadenas', sprintf('real_v%d%s', variante, sufijo))
dir.create(dir.cadenas, recursive = TRUE, showWarnings = FALSE)
modelo <- cmdstan_model('analisis/stan/od_am_mod.stan')
ajuste <- modelo$sample(data = datos, chains = 4, parallel_chains = 4,
                        iter_warmup = iter[['calentamiento']], iter_sampling = iter[['muestreo']],
                        init = iniciales, seed = 1, refresh = 250, output_dir = dir.cadenas)
salida <- function(nombre) file.path(dir.resultados, sub('(\\.[a-z]+)$', paste0(sufijo, '\\1'), sprintf(nombre, variante)))

# Convergencia ------------------------------------------------------------------------------------

escalares <- c('lp__', 'a_imp', 'b_imp', 'sigma_beta', if (variante >= 2) 'sigma_z[1]', if (variante == 3) 'sigma_p[1]',
               'e', 'kappa', 'alpha_enc', 'alpha_mod', 'sigma_dia', 'phi_N', 'phi_X')
vectores  <- c('mu', 'beta', if (variante >= 2) 'epsz', if (variante == 3) 'epsp')

# Las direcciones que no cambian p (anexo B, proposición de las 26 direcciones; en la variante 1 solo
# la media de las beta) las fija solo la previa y mezclan lento. La convergencia de beta y epsz se mide
# en su parte identificada, con la misma regla en las dos variantes: epsz doblemente centrada (sin las
# medias por zona de origen ni por zona de destino) y beta más la media de su columna de epsz, centrada.
# Así, beta_c y epsz_c dan el mismo eta salvo una constante por fila.
identificadas <- function(dr) {
  a <- unclass(posterior::as_draws_array(dr)); nd <- prod(dim(a)[1:2])
  plano <- function(v) matrix(a[, , grep(sprintf('^%s\\[', v), dimnames(a)[[3]])], nd)
  b <- plano('beta'); salida.v <- NULL
  if (variante >= 2) {
    G  <- array(plano('epsz'), c(nd, Z, Z))   # [extracción, zona destino, zona origen]
    cz <- apply(G, 1:2, mean); rz <- apply(G, c(1, 3), mean); gz <- apply(G, 1, mean)
    for (k in seq_len(Z)) G[, , k] <- G[, , k] - cz - rz[, k] + gz
    b <- b + cz[, zona]
    salida.v <- matrix(G, nd, dimnames = list(NULL, sprintf('epsz_c[%d]', seq_len(Z * Z))))
  }
  b <- b - rowMeans(b); colnames(b) <- sprintf('beta_c[%d]', seq_len(n))
  x <- cbind(b, salida.v)
  posterior::as_draws_array(array(x, c(dim(a)[1:2], ncol(x)), dimnames = list(NULL, NULL, colnames(x))))
}
identificados <- c('beta_c', if (variante >= 2) 'epsz_c')
resumen <- rbind(
  as.data.table(ajuste$summary(c(escalares, setdiff(vectores, c('beta', 'epsz'))), 'mean',
                               ~quantile(.x, c(.05, .95)), 'rhat', 'ess_bulk', 'ess_tail')),
  as.data.table(posterior::summarise_draws(identificadas(ajuste$draws(c('beta', if (variante >= 2) 'epsz'))),
                                           'mean', ~quantile(.x, c(.05, .95)), 'rhat', 'ess_bulk', 'ess_tail')))
resumen[, grupo := sub('\\[.*', '', variable)]
peores <- resumen[grupo %in% c(vectores, identificados),
                  .(variable = sprintf('%s (%d, peor)', grupo[1], .N), rhat = max(rhat),
                    ess_bulk = min(ess_bulk), ess_tail = min(ess_tail)), by = grupo]
resumen <- rbind(resumen[variable %in% escalares], peores, fill = TRUE)[, grupo := NULL]
print(resumen, digits = 3)
print(ajuste$diagnostic_summary())
fwrite(resumen, salida('od_am_v%d_resumen.csv'))

# Matriz OD posterior -----------------------------------------------------------------------------

predictor <- function(beta, a, b, epsz, epsp) {
  eta <- matrix(beta, n, n, byrow = TRUE) + a * g - b * h
  if (variante >= 2) eta <- eta + matrix(epsz[outer(zona, zona, function(a, b) (a - 1) * Z + b)], n, n)
  if (variante == 3) eta <- eta + matrix(epsp, n, n)
  diag(eta) <- -50
  eta
}
softmax.filas <- function(eta) { E <- exp(eta - apply(eta, 1, max)); E / rowSums(E) }

# 400 extracciones repartidas en las cuatro cadenas
d <- posterior::as_draws_matrix(ajuste$draws(c('beta', 'a_imp', 'b_imp', 'mu', 'e', 'kappa', vectores[-(1:2)])))
d <- d[round(seq(1, nrow(d), length.out = 400)), ]
extraer <- function(r, v, k) as.numeric(d[r, sprintf('%s[%d]', v, seq_len(k))])
extracciones <- lapply(seq_len(nrow(d)), function(r) {
  P <- softmax.filas(predictor(extraer(r, 'beta', n), as.numeric(d[r, 'a_imp']), as.numeric(d[r, 'b_imp']),
                               if (variante >= 2) extraer(r, 'epsz', Z * Z), if (variante == 3) extraer(r, 'epsp', n * n)))
  mu <- extraer(r, 'mu', n)
  list(P = P, mu = mu, e = as.numeric(d[r, 'e']), kappa = as.numeric(d[r, 'kappa']))
})
pila <- function(f) simplify2array(lapply(extracciones, f))   # n × n × 400, o n × 400
P.d   <- pila(function(x) x$P)
lam.d <- pila(function(x) x$mu * x$P)
cuant <- function(a, p) apply(a, 1:2, quantile, p)

est <- ins$estaciones$estacion
matriz <- data.table(origen = rep(est, n), destino = rep(est, each = n),
                     p = as.vector(apply(P.d, 1:2, mean)), p_q05 = as.vector(cuant(P.d, .05)),
                     p_q95 = as.vector(cuant(P.d, .95)),
                     lambda = as.vector(apply(lam.d, 1:2, mean)), lambda_q05 = as.vector(cuant(lam.d, .05)),
                     lambda_q95 = as.vector(cuant(lam.d, .95)))[origen != destino]
fwrite(matriz, salida('od_am_v%d_matriz.csv'))

# Chequeo predictivo por estación ------------------------------------------------------------------
# Media posterior de lo esperado frente a lo observado (promedio de los días). En la EODI y en la MOD
# se compara la distribución de destinos observada con la ajustada, por variación total.

N.esp <- rowMeans(pila(function(x) (1 - x$e) * x$mu))
X.esp <- rowMeans(pila(function(x) x$kappa * colSums(x$mu * x$P * ins$F)))
P.med <- apply(P.d, 1:2, mean)
vt.enc <- rep(NA_real_, n)
vt.enc[enc] <- 0.5 * rowSums(abs(y.g / rowSums(y.g) - agrupar(P.med[enc, ])))   # por grupo de destino
vt.mod <- rep(NA_real_, n)
vt.mod[enc2] <- 0.5 * rowSums(abs(y2.g / rowSums(y2.g) - agrupar2(P.med[enc2, ])))
chequeo <- data.table(estacion = est, nombre = ins$estaciones$nombre, zona = ins$estaciones$zona,
                      entradas_obs = m.obs, entradas_esp = N.esp,
                      salidas_obs = colMeans(ins$X, na.rm = TRUE), salidas_esp = X.esp,
                      n_encuesta = rowSums(ins$y), vt_encuesta = vt.enc, vt_mod = vt.mod)
fwrite(chequeo, salida('od_am_v%d_ajuste.csv'))
cat('\nChequeo predictivo (cociente esperado/observado; variación total en la encuesta)\n')
print(chequeo[, .(entradas_mediana = median(entradas_esp / entradas_obs),
                  salidas_mediana = median(salidas_esp / salidas_obs),
                  salidas_q05 = quantile(salidas_esp / salidas_obs, .05),
                  salidas_q95 = quantile(salidas_esp / salidas_obs, .95),
                  vt_encuesta_mediana = median(vt_encuesta, na.rm = TRUE),
                  vt_mod_mediana = median(vt_mod, na.rm = TRUE))], digits = 3)
cat('Viajes AM por día (media posterior de la suma de mu):', round(mean(colSums(pila(function(x) x$mu)))), '\n')

# LOO ---------------------------------------------------------------------------------------------
# Una observación por estación (su fila de destinos), por separado en la EODI y en la MOD; se compara
# entre variantes con loo::loo_compare. Los k de Pareto altos indican estaciones con mucho peso propio.

loo.v <- list(eodi = ajuste$loo(variables = 'log_lik'), mod = ajuste$loo(variables = 'log_lik_mod'))
print(loo.v)
saveRDS(loo.v, salida('od_am_v%d_loo.rds'))

# Trazas ------------------------------------------------------------------------------------------

a <- unclass(posterior::as_draws_array(ajuste$draws(escalares[-1])))
pdf(salida('trazas_od_am_v%d.pdf'), width = 9, height = 2.2 * dim(a)[3])
par(mfrow = c(dim(a)[3], 1), mar = c(2, 4, 1.5, 1))
for (p in dimnames(a)[[3]]) matplot(a[, , p], type = 'l', lty = 1, col = adjustcolor(2:5, 0.4), ylab = p, xlab = '')
dev.off()
