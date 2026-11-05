# Réplicas de la simulación de recuperación (director, 3 nov 2026): el 08 es una sola réplica con
# cadenas largas; aquí se repite con valores verdaderos distintos en cada réplica y cadenas cortas,
# para medir convergencia y cobertura de los intervalos. Las verdades se sortean alrededor de la
# posterior del 09, y la evasión de su previa: como los datos no la informan, su intervalo solo cubre
# con la frecuencia nominal si la verdad sale de la misma previa. Misma estructura de datos que el 08.
# Cada réplica se guarda al terminar y se salta si ya existe o si otra sesión la está corriendo
# (archivo .en_curso), así que se puede correr en dos sesiones de R a la vez. Si una sesión se corta,
# hay que borrar el .en_curso de la réplica que quedó a medias. Guarda:
#  - resultados/replicas_v<variante>/replica_<r>.rds: verdades, resumen y diagnósticos
#  - od_am_v<variante>_replicas.csv: todas las réplicas, y el resumen de cobertura en pantalla
# Requiere 07 y cmdstanr.

source('analisis/00_configuracion.R')
library(cmdstanr)

variante <- get0('variante', ifnotfound = 2L)
R        <- 10
e0 <- 0.18; e.sd <- 0.03
iter     <- c(calentamiento = 500, muestreo = 500)

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
n <- nrow(ins$estaciones); D <- nrow(ins$N)
zonas <- factor(ins$estaciones$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g <- log(ins$c.min); diag(g) <- 0
h <- ins$c.min / 60; diag(h) <- 0
indice.z <- outer(zona, zona, function(a, b) (a - 1) * Z + b)
grupo <- ins$estaciones$grupo; K <- max(grupo)
agrupar <- function(Y) t(rowsum(t(Y), grupo))
grupo2 <- ins$estaciones$grupo.mod; K2 <- max(grupo2)
agrupar2 <- function(Y) t(rowsum(t(Y), grupo2))
obsN <- which(!is.na(ins$N), arr.ind = TRUE)
obsX <- which(!is.na(ins$X), arr.ind = TRUE)
enc  <- which(rowSums(ins$y) > 0)
enc2 <- which(rowSums(ins$y.mod) > 0)
m.real <- colMeans(ins$N, na.rm = TRUE)

predictor <- function(beta, a, b, epsz) {
  eta <- matrix(beta, n, n, byrow = TRUE) + a * g - b * h
  if (variante >= 2) eta <- eta + matrix(epsz[indice.z], n, n)
  diag(eta) <- -50
  eta
}
softmax.filas <- function(eta) { E <- exp(eta - apply(eta, 1, max)); E / rowSums(E) }
rdirmult <- function(tot, p, alpha) { q <- rgamma(length(p), alpha * p); rmultinom(1, tot, q / sum(q)) }
e.a <- e0 * (e0 * (1 - e0) / e.sd^2 - 1); e.b <- (1 - e0) * (e0 * (1 - e0) / e.sd^2 - 1)

# Verdades de una réplica: rangos alrededor de la posterior del 09 (a 0,69, b 1,23, sigma_beta 0,85,
# sigma_z 0,83, alpha 188 y 405, phi 403 y 167); rho = kappa / (1 - e) cerca de 1
verdades <- function() {
  v <- list()
  v$e          <- rbeta(1, e.a, e.b)
  v$mu         <- m.real / (1 - v$e) * exp(rnorm(n, 0, 0.1))
  v$sigma_beta <- runif(1, 0.7, 1.0); v$beta <- rnorm(n, 0, v$sigma_beta)
  v$a_imp      <- runif(1, 0.5, 0.9)
  v$b_imp      <- v$a_imp / (runif(1, 25, 45) / 60)   # máximo de la impedancia entre 25 y 45 min
  v$sigma_z    <- runif(1, 0.6, 1.0); v$epsz <- rnorm(Z * Z, 0, v$sigma_z)
  v$kappa      <- runif(1, 0.97, 1.05) * (1 - v$e)
  v$alpha_enc  <- runif(1, 150, 250); v$alpha_mod <- runif(1, 300, 500)
  v$sigma_dia  <- runif(1, 0.015, 0.035); v$dia <- exp(rnorm(D, 0, v$sigma_dia))
  v$phi_N      <- runif(1, 300, 500); v$phi_X <- runif(1, 130, 210)
  v$P          <- softmax.filas(predictor(v$beta, v$a_imp, v$b_imp, v$epsz))
  v
}

simular <- function(v) {
  salida.esp <- colSums(v$mu * v$P * ins$F)
  N <- rnbinom(nrow(obsN), size = v$phi_N, mu = (1 - v$e) * v$mu[obsN[, 2]] * v$dia[obsN[, 1]])
  X <- rnbinom(nrow(obsX), size = v$phi_X, mu = v$kappa * salida.esp[obsX[, 2]] * v$dia[obsX[, 1]])
  y <- y2 <- matrix(0L, n, n)
  for (i in enc)  y[i, ]  <- rdirmult(sum(ins$y[i, ]), v$P[i, ], v$alpha_enc)
  for (i in enc2) y2[i, ] <- rdirmult(sum(ins$y.mod[i, ]), v$P[i, ], v$alpha_mod)
  m.obs <- as.numeric(tapply(N, obsN[, 2], mean))
  list(m.obs = m.obs,
       stan = list(n = n, D = D, Z = Z, zona = zona, g = g, h = h, F = ins$F,
                   KN = nrow(obsN), iN = obsN[, 2], dN = obsN[, 1], N = N,
                   KX = nrow(obsX), jX = obsX[, 2], dX = obsX[, 1], X = X,
                   K = K, grupo = grupo, S = length(enc), fila = enc, y = agrupar(y[enc, , drop = FALSE]),
                   K2 = K2, grupo2 = grupo2, S2 = length(enc2), fila2 = enc2, y2 = agrupar2(y2[enc2, , drop = FALSE]),
                   log_m0 = log(m.obs), e0 = e0, e_sd = e.sd, variante = variante))
}

escalares <- c('a_imp', 'b_imp', 'sigma_beta', if (variante >= 2) 'sigma_z[1]', 'kappa', 'e',
               'alpha_enc', 'alpha_mod', 'sigma_dia', 'phi_N', 'phi_X')
dir.rep <- file.path(dir.resultados, sprintf('replicas_v%d', variante))
dir.create(dir.rep, recursive = TRUE, showWarnings = FALSE)
modelo <- cmdstan_model('analisis/stan/od_am_mod.stan')

for (r in seq_len(R)) {
  archivo <- file.path(dir.rep, sprintf('replica_%02d.rds', r))
  marca   <- sub('\\.rds$', '.en_curso', archivo)
  if (file.exists(archivo) || file.exists(marca)) next
  writeLines(format(Sys.time()), marca)
  set.seed(20261103 + r)
  v <- verdades(); sim <- simular(v)
  cat(sprintf('\nVariante %d, réplica %d de %d: e = %.3f, máximo de la impedancia en %.0f min\n', variante, r, R, v$e,
              60 * v$a_imp / v$b_imp))
  dir.cadenas <- file.path(dir.resultados, 'cadenas', sprintf('replicas_v%d', variante), sprintf('replica_%02d', r))
  dir.create(dir.cadenas, recursive = TRUE, showWarnings = FALSE)
  iniciales <- function()
    list(log_m = log(sim$m.obs) + rnorm(n, 0, 0.05), e = e0, kappa = runif(1, 0.7, 0.95),
         a_imp = runif(1, 0, 1), b_imp = runif(1, 1, 3), alpha_enc = 300, alpha_mod = 300, sigma_beta = 1,
         phi_N = 100, phi_X = 100, sigma_dia = 0.05, dia_raw = rnorm(D, 0, 0.1))
  ajuste <- modelo$sample(data = sim$stan, chains = 4, parallel_chains = 4,
                          iter_warmup = iter[['calentamiento']], iter_sampling = iter[['muestreo']],
                          init = iniciales, seed = r, refresh = 250, output_dir = dir.cadenas)

  verdad <- c(a_imp = v$a_imp, b_imp = v$b_imp, sigma_beta = v$sigma_beta, `sigma_z[1]` = v$sigma_z,
              kappa = v$kappa, e = v$e, alpha_enc = v$alpha_enc, alpha_mod = v$alpha_mod,
              sigma_dia = v$sigma_dia, phi_N = v$phi_N, phi_X = v$phi_X)[escalares]
  s <- as.data.table(ajuste$summary(escalares, 'mean', 'sd', ~quantile(.x, c(.05, .95)), 'rhat', 'ess_bulk'))
  d <- posterior::as_draws_matrix(ajuste$draws(c('e', 'kappa')))
  rho <- as.numeric(d[, 'kappa']) / (1 - as.numeric(d[, 'e']))
  s <- rbind(s, data.table(variable = 'rho', mean = mean(rho), sd = sd(rho), `5%` = quantile(rho, .05),
                           `95%` = quantile(rho, .95)), fill = TRUE)
  verdad <- c(verdad, rho = v$kappa / (1 - v$e))
  s[, `:=`(replica = r, verdad = verdad[variable])]
  s[, cubre := verdad >= `5%` & verdad <= `95%`]

  # mu y P: cobertura de mu y variación total de P con 200 extracciones
  mu <- as.data.table(ajuste$summary('mu', ~quantile(.x, c(.05, .95))))
  dP <- posterior::as_draws_matrix(ajuste$draws(c('beta', 'a_imp', 'b_imp', if (variante >= 2) 'epsz')))
  dP <- dP[round(seq(1, nrow(dP), length.out = 200)), ]
  P.hat <- Reduce(`+`, lapply(seq_len(nrow(dP)), function(k)
    softmax.filas(predictor(as.numeric(dP[k, sprintf('beta[%d]', 1:n)]), as.numeric(dP[k, 'a_imp']),
                            as.numeric(dP[k, 'b_imp']),
                            if (variante >= 2) as.numeric(dP[k, sprintf('epsz[%d]', seq_len(Z * Z))]))))) / nrow(dP)
  vt <- 0.5 * rowSums(abs(P.hat - v$P))
  diag <- ajuste$diagnostic_summary(quiet = TRUE)
  res <- list(resumen = s, cobertura_mu = mean(v$mu >= mu$`5%` & v$mu <= mu$`95%`),
              vt_con_encuesta = median(vt[enc]), vt_sin_encuesta = median(vt[-enc]),
              rhat_max = max(s$rhat, na.rm = TRUE), ess_min = min(s$ess_bulk, na.rm = TRUE),
              divergencias = sum(diag$num_divergent), prof_max = sum(diag$num_max_treedepth),
              minutos = ajuste$time()$total / 60)
  saveRDS(res, archivo); file.remove(marca)
  cat(sprintf('R̂ máx %.3f, %d divergencias, %d escalares de %d cubiertos, mu %.0f %%, %.0f min\n',
              res$rhat_max, res$divergencias, sum(s$cubre), nrow(s), 100 * res$cobertura_mu, res$minutos))
}

# Resumen ------------------------------------------------------------------------------------------

res <- lapply(list.files(dir.rep, 'replica_.*\\.rds$', full.names = TRUE), readRDS)
tab <- rbindlist(lapply(res, `[[`, 'resumen'))
fwrite(tab, file.path(dir.resultados, sprintf('od_am_v%d_replicas.csv', variante)))
cat(sprintf('\n%d réplicas\n', length(res)))
print(rbindlist(lapply(seq_along(res), function(k) with(res[[k]], data.table(
  replica = resumen$replica[1], rhat_max, ess_min = round(ess_min), divergencias, prof_max,
  mu_cubiertas = round(100 * cobertura_mu), vt_con = round(vt_con_encuesta, 3),
  vt_sin = round(vt_sin_encuesta, 3), minutos = round(minutos))))))
cat('\nCobertura de los IC 90 % y sesgo estandarizado medio, (media - verdad) / sd, por parámetro\n')
print(tab[, .(cubiertos = sum(cubre), replicas = .N, sesgo_std = round(mean((mean - verdad) / sd), 2)),
          by = variable])
cat(sprintf('Total: %d de %d intervalos (%.0f %%; nominal 90 %%)\n', sum(tab$cubre), nrow(tab),
            100 * mean(tab$cubre)))
