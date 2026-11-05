# Chequeos predictivos por fuente (plan del 5 nov 2026, A1), sin reajustar. Con 400 extracciones del
# 09 se replican, con el mismo modelo, las filas de destinos de la EODI y de la MOD (Dirichlet-
# multinomial con su alpha, por grupos de destino) y las entradas y salidas de cada día observado
# (binomial negativa con el efecto del día). Discrepancias:
#  - filas de destinos: variación total entre la fila y q_i, la observada y la replicada; el valor p
#    predictivo de la estación es la fracción de extracciones en que la replicada se aleja más;
#  - entradas y salidas: la media de los días observados de la estación (valor p a dos colas).
# Si el modelo reproduce la fuente, pocas estaciones quedan fuera del 90 % (cerca del 10 % o menos:
# los valores p predictivos tienden a 0,5, son conservadores). Guarda:
#  - od_am_v<variante>_chequeo_fuente.csv: por estación, valores p y discrepancias medias
#  - od_am_v<variante>_chequeo_fuente_resumen.csv: estaciones fuera del 90 % por fuente
# Requiere 07 y 09.

source('analisis/00_configuracion.R')

variante <- get0('variante', ifnotfound = 2L)
set.seed(20261106)

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
n <- nrow(ins$estaciones)
zonas <- factor(ins$estaciones$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g <- log(ins$c.min); diag(g) <- 0
h <- ins$c.min / 60; diag(h) <- 0

# Datos como en el 09
obsN <- which(!is.na(ins$N), arr.ind = TRUE)   # columnas: día, estación
obsX <- which(!is.na(ins$X), arr.ind = TRUE)
enc  <- which(rowSums(ins$y) > 0)
grupo <- ins$estaciones$grupo
agrupar <- function(Y) t(rowsum(t(Y), grupo))
y.g <- agrupar(ins$y[enc, , drop = FALSE])
enc2 <- which(rowSums(ins$y.mod) > 0)
grupo2 <- ins$estaciones$grupo.mod
agrupar2 <- function(Y) t(rowsum(t(Y), grupo2))
y2.g <- agrupar2(ins$y.mod[enc2, , drop = FALSE])
N.obs <- colMeans(ins$N, na.rm = TRUE)
X.obs <- colMeans(ins$X, na.rm = TRUE)

# Extracciones: las mismas 400 del 09
archivos <- list.files(file.path(dir.resultados, 'cadenas', sprintf('real_v%d', variante)), 'csv$', full.names = TRUE)
vars <- c('beta', 'a_imp', 'b_imp', if (variante >= 2) 'epsz', 'mu', 'e', 'kappa', 'alpha_enc', 'alpha_mod',
          'dia', 'phi_N', 'phi_X')
d <- posterior::as_draws_matrix(cmdstanr::read_cmdstan_csv(archivos, variables = vars)$post_warmup_draws)
d <- d[round(seq(1, nrow(d), length.out = 400)), ]
extraer <- function(r, v, k) as.numeric(d[r, sprintf('%s[%d]', v, seq_len(k))])
escalar <- function(r, v) as.numeric(d[r, v])

predictor <- function(beta, a, b, epsz) {
  eta <- matrix(beta, n, n, byrow = TRUE) + a * g - b * h
  if (variante >= 2) eta <- eta + matrix(epsz[outer(zona, zona, function(a, b) (a - 1) * Z + b)], n, n)
  diag(eta) <- -50
  eta
}
softmax.filas <- function(eta) { E <- exp(eta - apply(eta, 1, max)); E / rowSums(E) }
vt <- function(Y, Q) 0.5 * rowSums(abs(Y / rowSums(Y) - Q))
rdirmult <- function(tot, Q, alpha)   # una réplica de cada fila: Dirichlet y luego multinomial
  t(vapply(seq_len(nrow(Q)), function(s) {
    w <- rgamma(ncol(Q), alpha * Q[s, ])
    as.numeric(rmultinom(1, tot[s], w / sum(w)))
  }, numeric(ncol(Q))))
media.estacion <- function(v, i) { s <- rep(NA_real_, n); m <- tapply(v, i, mean); s[as.integer(names(m))] <- m; s }

# Réplicas -----------------------------------------------------------------------------------------

R <- nrow(d)
T.enc <- T.enc.rep <- matrix(NA_real_, length(enc), R)
T.mod <- T.mod.rep <- matrix(NA_real_, length(enc2), R)
N.rep <- X.rep <- matrix(NA_real_, n, R)
for (r in seq_len(R)) {
  P  <- softmax.filas(predictor(extraer(r, 'beta', n), escalar(r, 'a_imp'), escalar(r, 'b_imp'),
                                if (variante >= 2) extraer(r, 'epsz', Z * Z)))
  mu <- extraer(r, 'mu', n); dia <- extraer(r, 'dia', nrow(ins$N))
  Q  <- agrupar(P[enc, , drop = FALSE])
  T.enc[, r]     <- vt(y.g, Q)
  T.enc.rep[, r] <- vt(rdirmult(rowSums(y.g), Q, escalar(r, 'alpha_enc')), Q)
  Q2 <- agrupar2(P[enc2, , drop = FALSE])
  T.mod[, r]     <- vt(y2.g, Q2)
  T.mod.rep[, r] <- vt(rdirmult(rowSums(y2.g), Q2, escalar(r, 'alpha_mod')), Q2)
  m <- (1 - escalar(r, 'e')) * mu
  N.rep[, r] <- media.estacion(rnbinom(nrow(obsN), mu = m[obsN[, 2]] * dia[obsN[, 1]], size = escalar(r, 'phi_N')), obsN[, 2])
  salida.esp <- escalar(r, 'kappa') * colSums(mu * P * ins$F)
  X.rep[, r] <- media.estacion(rnbinom(nrow(obsX), mu = salida.esp[obsX[, 2]] * dia[obsX[, 1]], size = escalar(r, 'phi_X')), obsX[, 2])
}

# Por estación -------------------------------------------------------------------------------------

completar <- function(x, filas) { s <- rep(NA_real_, n); s[filas] <- x; s }
chequeo <- data.table(estacion = ins$estaciones$estacion, nombre = ins$estaciones$nombre, zona = ins$estaciones$zona,
  n_eodi = completar(rowSums(y.g), enc), vt_eodi = completar(rowMeans(T.enc), enc),
  vt_eodi_rep = completar(rowMeans(T.enc.rep), enc), p_eodi = completar(rowMeans(T.enc.rep >= T.enc), enc),
  n_mod = completar(rowSums(y2.g), enc2), vt_mod = completar(rowMeans(T.mod), enc2),
  vt_mod_rep = completar(rowMeans(T.mod.rep), enc2), p_mod = completar(rowMeans(T.mod.rep >= T.mod), enc2),
  entradas_obs = N.obs, entradas_rep = rowMeans(N.rep), p_entradas = rowMeans(N.rep >= N.obs),
  salidas_obs = X.obs, salidas_rep = rowMeans(X.rep), p_salidas = rowMeans(X.rep >= X.obs))
fwrite(chequeo, file.path(dir.resultados, sprintf('od_am_v%d_chequeo_fuente.csv', variante)))

# En las filas de destinos solo cuenta la cola de arriba (la observada se aleja más que lo que el
# modelo permite); en los conteos, las dos colas
resumen <- rbind(
  chequeo[!is.na(p_eodi), .(fuente = 'EODI', estaciones = .N, fuera = sum(p_eodi < .05), fuera_abajo = sum(p_eodi > .95))],
  chequeo[!is.na(p_mod), .(fuente = 'MOD', estaciones = .N, fuera = sum(p_mod < .05), fuera_abajo = sum(p_mod > .95))],
  chequeo[, .(fuente = 'entradas', estaciones = .N, fuera = sum(p_entradas < .05 | p_entradas > .95), fuera_abajo = NA)],
  chequeo[, .(fuente = 'salidas', estaciones = .N, fuera = sum(p_salidas < .05 | p_salidas > .95), fuera_abajo = NA)])
resumen[, fraccion := fuera / estaciones]
print(resumen, digits = 3)
fwrite(resumen, file.path(dir.resultados, sprintf('od_am_v%d_chequeo_fuente_resumen.csv', variante)))

cat('\nEstaciones fuera del 90 % en las filas de destinos\n')
print(chequeo[p_eodi < .05 | p_mod < .05, .(nombre, zona, n_eodi, vt_eodi, vt_eodi_rep, p_eodi,
                                           n_mod, vt_mod, vt_mod_rep, p_mod)][order(p_mod)], digits = 3)
cat('\nEstaciones fuera del 90 % en las salidas (cociente replicada/observada)\n')
print(chequeo[p_salidas < .05 | p_salidas > .95, .(nombre, zona, salidas_obs, salidas_rep,
                                                 cociente = salidas_rep / salidas_obs, p_salidas)][order(cociente)], digits = 3)
