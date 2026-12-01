# Reajuste del modelo OD con otro retardo tau o con la ventana de salidas corrida (revisión del
# director, 14 nov 2026; tabla B.3). El 24 intentó aproximarlo con PSIS sin reajustar, pero el
# diagnóstico falló (k de Pareto entre 1,2 y 7,8): las salidas son tan informativas que un cambio
# pequeño de F mueve la posterior fuera de las extracciones del ajuste. Este script repite el ajuste
# del 09 (variante b, misma configuración: 1.000 + 4.000 iteraciones, 4 cadenas, semilla 1, mismos
# valores iniciales) cambiando solo F y, si se corre la ventana, los conteos de salida X.
# Uso: Rscript analisis/25_reajuste_retardo.R <escenario>, con escenario en
#   tau0, tau10, ventana_menos15, ventana_mas15
# Guarda las cadenas en resultados/cadenas/sens_<escenario>/. Las compara el 26. Requiere 03, 07.

source('analisis/00_configuracion.R')
library(cmdstanr)

# Desde una sesión de R: escenario <- 'tau0'; source('analisis/25_reajuste_retardo.R')
escenario <- get0('escenario', ifnotfound = commandArgs(trailingOnly = TRUE)[1])
config <- list(tau0 = c(tau = 0, corrimiento = 0), tau10 = c(tau = 10, corrimiento = 0),
               ventana_menos15 = c(tau = 5, corrimiento = -15), ventana_mas15 = c(tau = 5, corrimiento = 15))
stopifnot(escenario %in% names(config))
tau <- config[[escenario]][['tau']]; corrimiento <- config[[escenario]][['corrimiento']]
e0 <- 0.18; e.sd <- 0.03
set.seed(20261027)   # la del 09: mismos valores iniciales

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
red.est <- ins$estaciones$estacion; n <- length(red.est); D <- nrow(ins$N)
anomalia <- 0.2   # como en el 07

# F y X del escenario (misma construcción que el 07) ------------------------------------------------

cuartos <- fread(file.path(dir.resultados, 'demanda_dia_cuarto.csv'), colClasses = list(character = 'estacion'))
perfil <- dcast(cuartos[cuarto >= ins$entrada[1] & cuarto < ins$entrada[2], .(v = mean(entradas)), by = .(estacion, cuarto)],
                estacion ~ cuarto, value.var = 'v', fill = 0)
q <- as.numeric(names(perfil)[-1]) + 7.5
Wq <- as.matrix(perfil[match(red.est, estacion), -1]); Wq <- Wq / rowSums(Wq)
salida <- ins$salida + corrimiento
F <- matrix(0, n, n)
for (k in seq_along(q)) F <- F + Wq[, k] * ((q[k] + ins$c.min + tau) >= salida[1] & (q[k] + ins$c.min + tau) < salida[2])
diag(F) <- 0
X <- if (corrimiento == 0) ins$X else {
  m <- dcast(cuartos[cuarto >= salida[1] & cuarto < salida[2], .(v = sum(salidas)), by = .(fecha, estacion)],
             fecha ~ estacion, value.var = 'v', fill = 0)
  M <- as.matrix(m[, ..red.est]); rownames(M) <- as.character(m$fecha)
  ref <- apply(M, 2, function(v) median(v[v > 0]))
  M[sweep(M, 2, anomalia * ref, '<')] <- NA
  M[rownames(ins$X), ]
}
cat(sprintf('Escenario %s: tau = %d, ventana de salidas %s; F medio %.3f; salidas por día %.0f\n', escenario, tau,
            paste(sprintf('%02d:%02d', salida %/% 60, salida %% 60), collapse = '-'),
            mean(F[row(F) != col(F)]), mean(rowSums(X, na.rm = TRUE))))

# Datos, como en el 09, con F y X del escenario ------------------------------------------------------

zonas <- factor(ins$estaciones$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g <- log(ins$c.min); diag(g) <- 0
h <- ins$c.min / 60; diag(h) <- 0
obsN <- which(!is.na(ins$N), arr.ind = TRUE)
obsX <- which(!is.na(X), arr.ind = TRUE)
enc  <- which(rowSums(ins$y) > 0)
m.obs <- colMeans(ins$N, na.rm = TRUE)
grupo <- ins$estaciones$grupo; K <- max(grupo)
y.g <- t(rowsum(t(ins$y[enc, , drop = FALSE]), grupo))
enc2 <- which(rowSums(ins$y.mod) > 0)
grupo2 <- ins$estaciones$grupo.mod; K2 <- max(grupo2)
y2.g <- t(rowsum(t(ins$y.mod[enc2, , drop = FALSE]), grupo2))
datos <- list(n = n, D = D, Z = Z, zona = zona, g = g, h = h, F = F,
              KN = nrow(obsN), iN = obsN[, 2], dN = obsN[, 1], N = ins$N[obsN],
              KX = nrow(obsX), jX = obsX[, 2], dX = obsX[, 1], X = X[obsX],
              K = K, grupo = grupo, S = length(enc), fila = enc, y = y.g,
              K2 = K2, grupo2 = grupo2, S2 = length(enc2), fila2 = enc2, y2 = y2.g,
              log_m0 = log(m.obs), e0 = e0, e_sd = e.sd, variante = 2L)

iniciales <- function()
  list(log_m = log(m.obs) + rnorm(n, 0, 0.05), e = e0, kappa = runif(1, 0.7, 0.95),
       a_imp = runif(1, 0, 1), b_imp = runif(1, 1, 3),
       alpha_enc = 300, alpha_mod = 300,
       sigma_beta = 1, phi_N = 100, phi_X = 100, sigma_dia = 0.05, dia_raw = rnorm(D, 0, 0.1))

dir.cadenas <- file.path(dir.resultados, 'cadenas', paste0('sens_', escenario))
dir.create(dir.cadenas, recursive = TRUE, showWarnings = FALSE)
modelo <- cmdstan_model('analisis/stan/od_am_mod.stan')
t0 <- Sys.time()
ajuste <- modelo$sample(data = datos, chains = 4, parallel_chains = 4, iter_warmup = 1000, iter_sampling = 4000,
                        init = iniciales, seed = 1, refresh = 250, output_dir = dir.cadenas)
cat(sprintf('Ajuste %s: %.1f horas\n', escenario, as.numeric(difftime(Sys.time(), t0, units = 'hours'))))
print(ajuste$diagnostic_summary())
