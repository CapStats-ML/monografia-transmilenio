# Simulación con parámetros conocidos: ¿el modelo OD recupera lo que generó los datos? (propuesta §3.3)
# Los datos sintéticos tienen la misma estructura que los reales: estaciones, zonas, costos, núcleo F,
# estaciones de la EODI y de la MOD con sus tamaños, días y días faltantes. Usa od_am_mod.stan.
#  A. conteos + EODI + MOD: debe recuperar la impedancia, μ y la distribución de destinos
#  B. solo conteos (S = S2 = 0): la estructura se aprende mucho peor (§5.2.6, punto 1)
# Las versiones anteriores (od_am, od_am_rapido, od_am_agrupado) y sus resultados están en la bitácora
# del 25 al 27 oct.
# Requiere 07 y cmdstanr.

source('analisis/00_configuracion.R')
library(cmdstanr)

variante <- 2L   # 1 gravedad pura, 2 eps por par de zonas, 3 eps por par de estaciones
e.verdad <- 0.20 # evasión con que se generan los datos; la previa es la de TMSA (0,18, desviación 0,03).
                 # Con la previa en 0,15 y la verdad en 0,25 ya se vio que los datos no informan la
                 # evasión media (§5.2.6, punto 3)
e0 <- 0.18; e.sd <- 0.03
solo.A   <- TRUE    # TRUE: omite el ajuste B (solo conteos), que tarda más de una hora
archivo  <- 'od_am_mod'
iter     <- c(calentamiento = 1000, muestreo = 8000)   # como el 09 definitivo
set.seed(20261025)

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
n <- nrow(ins$estaciones); D <- nrow(ins$N)
zonas <- factor(ins$estaciones$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g <- log(ins$c.min); diag(g) <- 0            # log del costo
h <- ins$c.min / 60; diag(h) <- 0            # costo en horas
indice.z <- outer(zona, zona, function(a, b) (a - 1) * Z + b)   # par de zonas de cada par de estaciones
grupo <- ins$estaciones$grupo; K <- max(grupo)
agrupar <- function(Y) t(rowsum(t(Y), grupo))                   # EODI por grupo de destino
grupo2 <- ins$estaciones$grupo.mod; K2 <- max(grupo2)           # MOD por grupo de destino
agrupar2 <- function(Y) t(rowsum(t(Y), grupo2))

# Impedancia gamma: a log c - b c (Ortúzar y Willumsen, 2011, cap. 5)
predictor <- function(beta, a, b, epsz) {
  eta <- matrix(beta, n, n, byrow = TRUE) + a * g - b * h
  if (variante >= 2) eta <- eta + matrix(epsz[indice.z], n, n)
  diag(eta) <- -50
  eta
}
softmax.filas <- function(eta) { E <- exp(eta - apply(eta, 1, max)); E / rowSums(E) }

# Parámetros verdaderos --------------------------------------------------------------------------

v <- list()
v$mu         <- colMeans(ins$N, na.rm = TRUE) / (1 - e.verdad) * exp(rnorm(n, 0, 0.1))
# Valores cercanos a la posterior del 09 definitivo (bitácora, 28 oct), para validar el modelo donde
# están los datos reales
v$sigma_beta <- 0.85; v$beta <- rnorm(n, 0, v$sigma_beta)
v$a_imp      <- 0.7;  v$b_imp <- 1.2   # máximo en c = a/b = 35 min
v$sigma_z    <- 0.8;  v$epsz <- rnorm(Z * Z, 0, v$sigma_z)
v$e          <- e.verdad
v$alpha_enc  <- 200;  v$alpha_mod <- 400   # concentraciones de la Dirichlet-multinomial
v$kappa      <- 0.82
v$dia        <- exp(rnorm(D, 0, 0.025))
v$phi_N      <- 400;  v$phi_X <- 170
v$P          <- softmax.filas(predictor(v$beta, v$a_imp, v$b_imp, v$epsz))

# Datos sintéticos -------------------------------------------------------------------------------

obsN <- which(!is.na(ins$N), arr.ind = TRUE)   # columnas: día, estación
obsX <- which(!is.na(ins$X), arr.ind = TRUE)
salida.esp <- colSums(v$mu * v$P * ins$F)
N.sim <- rnbinom(nrow(obsN), size = v$phi_N, mu = (1 - v$e) * v$mu[obsN[, 2]] * v$dia[obsN[, 1]])
X.sim <- rnbinom(nrow(obsX), size = v$phi_X, mu = v$kappa * salida.esp[obsX[, 2]] * v$dia[obsX[, 1]])
enc <- which(rowSums(ins$y) > 0)
enc2 <- which(rowSums(ins$y.mod) > 0)
# Cada fila sale de una Dirichlet-multinomial: primero una distribución de destinos propia de la
# fuente, alrededor de la P verdadera, y luego los viajes. Los tamaños son los de los datos reales.
# Se simula por estación y el modelo la ve por grupo, como los datos reales.
rdirmult <- function(tot, p, alpha) { q <- rgamma(length(p), alpha * p); rmultinom(1, tot, q / sum(q)) }
y.sim <- y.mod.sim <- matrix(0L, n, n)
for (i in enc)  y.sim[i, ]     <- rdirmult(sum(ins$y[i, ]), v$P[i, ], v$alpha_enc)
for (i in enc2) y.mod.sim[i, ] <- rdirmult(sum(ins$y.mod[i, ]), v$P[i, ], v$alpha_mod)

datos.stan <- function(con.destinos) {
  filas  <- if (con.destinos) enc else integer(0)
  filas2 <- if (con.destinos) enc2 else integer(0)
  list(n = n, D = D, Z = Z, zona = zona, g = g, h = h, F = ins$F,
       KN = nrow(obsN), iN = obsN[, 2], dN = obsN[, 1], N = N.sim,
       KX = nrow(obsX), jX = obsX[, 2], dX = obsX[, 1], X = X.sim,
       K = K, grupo = grupo, S = length(filas), fila = filas, y = agrupar(y.sim[filas, , drop = FALSE]),
       K2 = K2, grupo2 = grupo2, S2 = length(filas2), fila2 = filas2, y2 = agrupar2(y.mod.sim[filas2, , drop = FALSE]),
       log_m0 = log(colMeans(ins$N, na.rm = TRUE)), e0 = e0, e_sd = e.sd, variante = variante)
}

# Ajustes ----------------------------------------------------------------------------------------

modelo <- cmdstan_model(sprintf('analisis/stan/%s.stan', archivo))
# Las cadenas se guardan en disco: si R se cierra después del muestreo, se recuperan con
# cmdstanr::as_cmdstan_fit(list.files(dir.cadenas, full.names = TRUE))
dir.cadenas <- file.path(dir.resultados, 'cadenas', sprintf('sim_v%d_e%02.0f_%s', variante, 100 * e.verdad, archivo))
dir.create(dir.cadenas, recursive = TRUE, showWarnings = FALSE)
# Valores iniciales cerca de los datos: con los aleatorios de Stan, tres de cuatro cadenas de
# od_am_rapido arrancaron en la cresta e -> 1, kappa -> 0 y no llegaron a la moda en el calentamiento.
# Solo se dan los parámetros de la cresta; el resto lo inicia Stan.
m.obs <- as.numeric(tapply(N.sim, obsN[, 2], mean))
iniciales <- function()
  list(log_m = log(m.obs) + rnorm(n, 0, 0.05), e = e0, kappa = runif(1, 0.7, 0.95),
       a_imp = runif(1, 0, 1), b_imp = runif(1, 1, 3), alpha_enc = 300, alpha_mod = 300, sigma_beta = 1,
       phi_N = 100, phi_X = 100, sigma_dia = 0.05, dia_raw = rnorm(D, 0, 0.1))
ajustar <- function(con.destinos) {
  modelo$sample(data = datos.stan(con.destinos), chains = 4, parallel_chains = 4,
                iter_warmup = iter[['calentamiento']], iter_sampling = iter[['muestreo']],
                init = iniciales, seed = 1, refresh = 250, output_dir = dir.cadenas)
}
ajustes <- if (solo.A) list(A = ajustar(TRUE)) else list(A = ajustar(TRUE), B = ajustar(FALSE))

# Recuperación -----------------------------------------------------------------------------------

escalares <- c('a_imp', 'b_imp', 'sigma_beta', if (variante >= 2) 'sigma_z[1]', 'kappa', 'e',
               'alpha_enc', 'alpha_mod', 'phi_N', 'phi_X')
verdad.esc <- c(a_imp = v$a_imp, b_imp = v$b_imp, sigma_beta = v$sigma_beta, `sigma_z[1]` = v$sigma_z,
                kappa = v$kappa, e = v$e, alpha_enc = v$alpha_enc, alpha_mod = v$alpha_mod,
                phi_N = v$phi_N, phi_X = v$phi_X)[escalares]

recuperacion <- rbindlist(lapply(names(ajustes), function(k) {
  f <- ajustes[[k]]
  s <- as.data.table(f$summary(escalares, 'mean', ~quantile(.x, c(.05, .95)), 'rhat'))
  s[, `:=`(ajuste = k, verdad = verdad.esc[variable])]
  s[, cubre := verdad >= `5%` & verdad <= `95%`]

  # Distribución de destinos: media posterior de P con 200 extracciones; distancia de variación total por fila
  d <- posterior::as_draws_matrix(f$draws(c('beta', 'a_imp', 'b_imp', if (variante >= 2) 'epsz')))
  d <- d[round(seq(1, nrow(d), length.out = 200)), ]
  P.hat <- Reduce(`+`, lapply(seq_len(nrow(d)), function(r) {
    epsz <- if (variante >= 2) as.numeric(d[r, sprintf('epsz[%d]', seq_len(Z * Z))]) else NULL
    softmax.filas(predictor(as.numeric(d[r, sprintf('beta[%d]', 1:n)]), as.numeric(d[r, 'a_imp']),
                            as.numeric(d[r, 'b_imp']), epsz))
  })) / nrow(d)
  vt <- 0.5 * rowSums(abs(P.hat - v$P))

  mu <- as.data.table(f$summary('mu', ~quantile(.x, c(.05, .95))))
  rbind(s[, .(ajuste, medida = variable, verdad, media = mean, q05 = `5%`, q95 = `95%`, rhat, cubre)],
        data.table(ajuste = k, medida = c('mu: % de estaciones cubiertas (IC 90 %)',
                                          'P: variación total, filas encuestadas (mediana)',
                                          'P: variación total, filas sin encuesta (mediana)',
                                          'Tiempo total (min)'),
                   media = c(100 * mean(v$mu >= mu$`5%` & v$mu <= mu$`95%`),
                             median(vt[enc]), median(vt[-enc]), f$time()$total / 60)),
        fill = TRUE)
}))

# Referencia: la matriz de independencia (destinos proporcionales a las salidas), que es lo que da
# tomogravity con solo totales (Kolaczyk y Csárdi, §9.3.2)
P.ind <- matrix(salida.esp, n, n, byrow = TRUE); diag(P.ind) <- 0; P.ind <- P.ind / rowSums(P.ind)
vt.ind <- 0.5 * rowSums(abs(P.ind - v$P))
recuperacion <- rbind(recuperacion, data.table(ajuste = 'independencia', medida = 'P: variación total, todas las filas (mediana)',
                                               media = median(vt.ind)), fill = TRUE)

print(recuperacion, digits = 3)
for (k in names(ajustes)) { cat('Diagnóstico del ajuste', k, '\n'); print(ajustes[[k]]$diagnostic_summary()) }

fwrite(recuperacion, file.path(dir.resultados, sprintf('simulacion_od_v%d_e%02.0f_%s.csv', variante, 100 * e.verdad, archivo)))

# Trazas de los parámetros escalares (sin el calentamiento), una línea por cadena; la recta gris es la verdad
for (k in names(ajustes)) {
  a <- unclass(posterior::as_draws_array(ajustes[[k]]$draws(escalares)))   # iteración × cadena × parámetro
  pdf(file.path(dir.resultados, sprintf('trazas_od_v%d_e%02.0f_%s_%s.pdf', variante, 100 * e.verdad, archivo, k)),
      width = 9, height = 2.2 * length(escalares))
  par(mfrow = c(length(escalares), 1), mar = c(2, 4, 1.5, 1))
  for (p in escalares) {
    matplot(a[, , p], type = 'l', lty = 1, col = adjustcolor(1:4 + 1, 0.6), ylab = p, xlab = '', main = '')
    abline(h = verdad.esc[[p]], col = 'grey40', lwd = 2)
  }
  dev.off()
}
