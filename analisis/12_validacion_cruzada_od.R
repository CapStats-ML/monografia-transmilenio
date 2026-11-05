# Validación cruzada por bloques de la MOD (cap. 5, §5.2). En el 09, el PSIS-LOO de la MOD no es
# confiable: 20 de 137 estaciones con k de Pareto > 0,7, concentradas en las zonas L (Carrera 10) y
# F (Calle 13). Aquí se deja por fuera la MOD de una zona troncal entera, se ajusta el modelo con todo
# lo demás (EODI, conteos y la MOD de las otras zonas) y se evalúa la densidad predictiva de las filas
# de destinos que quedaron por fuera. Once pliegues: las zonas con orígenes en la MOD, con la J (una
# estación) junto a la F Calle 13; la Z (Av. Cali Sur) no tiene orígenes en la MOD.
# Cada pliegue se guarda al terminar y se salta si ya existe, así que el script se puede interrumpir y
# volver a correr, y dos sesiones de R pueden correr variantes distintas a la vez. Guarda:
#  - las cadenas en resultados/cadenas/cv_v<variante>/pliegue_<k>/
#  - resultados/cv_v<variante>/pliegue_<k>.rds: elpd por estación y diagnósticos del pliegue
#  - od_am_v<variante>_cv.csv: elpd por estación de todos los pliegues
# Requiere 07 y cmdstanr.

source('analisis/00_configuracion.R')
library(cmdstanr)

variante <- get0('variante', ifnotfound = 2L)   # 1 gravedad pura, 2 eps por par de zonas. Los
                 # resultados del 30 oct usaron la previa anterior sobre mu (ver od_am_mod.stan)
e0       <- 0.18 # como en el 09
e.sd     <- 0.03
iter     <- c(calentamiento = 500, muestreo = 500)   # la exploratoria del 09 convergió con 500 + 500
set.seed(20261028)   # agregada el 5 nov; los pliegues del 30 oct se corrieron sin ella

# Datos, como en el 09 -----------------------------------------------------------------------------

ins <- readRDS(file.path(dir.resultados, 'insumos_od_am.rds'))
n <- nrow(ins$estaciones); D <- nrow(ins$N)
zonas <- factor(ins$estaciones$zona); Z <- nlevels(zonas); zona <- as.integer(zonas)
g <- log(ins$c.min); diag(g) <- 0
h <- ins$c.min / 60; diag(h) <- 0

obsN <- which(!is.na(ins$N), arr.ind = TRUE)
obsX <- which(!is.na(ins$X), arr.ind = TRUE)
enc  <- which(rowSums(ins$y) > 0)
m.obs <- colMeans(ins$N, na.rm = TRUE)
grupo <- ins$estaciones$grupo; K <- max(grupo)
agrupar <- function(Y) t(rowsum(t(Y), grupo))
y.g <- agrupar(ins$y[enc, , drop = FALSE])
enc2 <- which(rowSums(ins$y.mod) > 0)
grupo2 <- ins$estaciones$grupo.mod; K2 <- max(grupo2)
agrupar2 <- function(Y) t(rowsum(t(Y), grupo2))

datos.pliegue <- function(entrena) {
  y2.g <- agrupar2(ins$y.mod[entrena, , drop = FALSE])
  list(n = n, D = D, Z = Z, zona = zona, g = g, h = h, F = ins$F,
       KN = nrow(obsN), iN = obsN[, 2], dN = obsN[, 1], N = ins$N[obsN],
       KX = nrow(obsX), jX = obsX[, 2], dX = obsX[, 1], X = ins$X[obsX],
       K = K, grupo = grupo, S = length(enc), fila = enc, y = y.g,
       K2 = K2, grupo2 = grupo2, S2 = length(entrena), fila2 = entrena, y2 = y2.g,
       log_m0 = log(m.obs), e0 = e0, e_sd = e.sd, variante = variante)
}
iniciales <- function()
  list(log_m = log(m.obs) + rnorm(n, 0, 0.05), e = e0, kappa = runif(1, 0.7, 0.95),
       a_imp = runif(1, 0, 1), b_imp = runif(1, 1, 3),
       alpha_enc = 300, alpha_mod = 300,
       sigma_beta = 1, phi_N = 100, phi_X = 100, sigma_dia = 0.05, dia_raw = rnorm(D, 0, 0.1))

# Pliegues -----------------------------------------------------------------------------------------

bloque <- ins$estaciones$zona
bloque[bloque == 'Zona J Eje Ambiental'] <- 'Zona F Calle 13'
pliegues <- sort(unique(bloque[enc2]))
cat(length(pliegues), 'pliegues:', paste(pliegues, collapse = ', '), '\n')

# Densidad predictiva de las filas dejadas por fuera, con la Dirichlet-multinomial del modelo (sin el
# coeficiente multinomial, que no depende del modelo): elpd_i = log de la media sobre extracciones.
A2 <- outer(grupo2, seq_len(K2), '==') * 1
elpd.filas <- function(ajuste, prueba) {
  d <- posterior::as_draws_matrix(ajuste$draws(c('beta', 'a_imp', 'b_imp', 'alpha_mod',
                                                 if (variante >= 2) 'epsz')))
  B <- d[, sprintf('beta[%d]', seq_len(n)), drop = FALSE]
  a <- as.numeric(d[, 'a_imp']); b <- as.numeric(d[, 'b_imp']); alfa <- as.numeric(d[, 'alpha_mod'])
  sapply(prueba, function(i) {
    eta <- unclass(B) + outer(a, g[i, ]) - outer(b, h[i, ])
    if (variante >= 2) eta <- eta + d[, sprintf('epsz[%d]', (zona[i] - 1) * Z + zona), drop = FALSE]
    eta[, i] <- -50
    P <- exp(eta - apply(eta, 1, max)); P <- P / rowSums(P)
    Q <- P %*% A2
    y <- as.numeric(agrupar2(ins$y.mod[i, , drop = FALSE])); tot <- sum(y)
    A <- alfa * Q
    ll <- lgamma(alfa) - lgamma(alfa + tot) + rowSums(lgamma(sweep(A, 2, y, '+')) - lgamma(A))
    max(ll) + log(mean(exp(ll - max(ll))))
  })
}

dir.cv <- file.path(dir.resultados, sprintf('cv_v%d', variante))
dir.create(dir.cv, recursive = TRUE, showWarnings = FALSE)
modelo <- cmdstan_model('analisis/stan/od_am_mod.stan')
escalares <- c('a_imp', 'b_imp', 'sigma_beta', if (variante >= 2) 'sigma_z[1]', 'e', 'kappa',
               'alpha_enc', 'alpha_mod', 'sigma_dia', 'phi_N', 'phi_X')

for (k in seq_along(pliegues)) {
  archivo <- file.path(dir.cv, sprintf('pliegue_%02d.rds', k))
  if (file.exists(archivo)) next
  prueba  <- enc2[bloque[enc2] == pliegues[k]]
  entrena <- setdiff(enc2, prueba)
  cat(sprintf('\nPliegue %d de %d: %s, %d orígenes fuera\n', k, length(pliegues), pliegues[k], length(prueba)))
  dir.cadenas <- file.path(dir.resultados, 'cadenas', sprintf('cv_v%d', variante), sprintf('pliegue_%02d', k))
  dir.create(dir.cadenas, recursive = TRUE, showWarnings = FALSE)
  inicio <- Sys.time()
  ajuste <- modelo$sample(data = datos.pliegue(entrena), chains = 4, parallel_chains = 4,
                          iter_warmup = iter[['calentamiento']], iter_sampling = iter[['muestreo']],
                          init = iniciales, seed = k, refresh = 250, output_dir = dir.cadenas)
  diag <- ajuste$diagnostic_summary(quiet = TRUE)
  res <- list(pliegue = pliegues[k],
              elpd = data.table(pliegue = pliegues[k], estacion = ins$estaciones$estacion[prueba],
                                nombre = ins$estaciones$nombre[prueba], viajes = rowSums(ins$y.mod[prueba, ]),
                                elpd = elpd.filas(ajuste, prueba)),
              rhat_max = max(ajuste$summary(escalares, 'rhat')$rhat),
              divergencias = sum(diag$num_divergent), minutos = as.numeric(difftime(Sys.time(), inicio, units = 'mins')))
  saveRDS(res, archivo)
  cat(sprintf('R̂ máx %.3f, %d divergencias, %.0f min\n', res$rhat_max, res$divergencias, res$minutos))
}

# Resumen ------------------------------------------------------------------------------------------

res <- lapply(list.files(dir.cv, 'pliegue_.*\\.rds$', full.names = TRUE), readRDS)
cv <- rbindlist(lapply(res, `[[`, 'elpd'))
fwrite(cv, file.path(dir.resultados, sprintf('od_am_v%d_cv.csv', variante)))
cat('\nDiagnósticos por pliegue\n')
print(rbindlist(lapply(res, function(r) data.table(pliegue = r$pliegue, rhat_max = r$rhat_max,
                                                  divergencias = r$divergencias, minutos = round(r$minutos)))))
cat(sprintf('\nelpd por bloques de la MOD, variante %d: %.1f (ee %.1f), %d estaciones\n', variante,
            sum(cv$elpd), sqrt(nrow(cv)) * sd(cv$elpd), nrow(cv)))
print(cv[, .(elpd = sum(elpd)), by = pliegue])

# Comparación con la otra variante, si ya corrió: diferencia pareada por estación
otra <- file.path(dir.resultados, sprintf('od_am_v%d_cv.csv', 3L - variante))
if (variante <= 2 && file.exists(otra)) {
  cmp <- merge(fread(otra, colClasses = c(estacion = 'character'))[, .(estacion, elpd.otra = elpd)],
               cv[, .(estacion = as.character(estacion), elpd)], by = 'estacion')
  dif <- cmp$elpd - cmp$elpd.otra
  cat(sprintf('Diferencia v%d - v%d: %.1f (ee %.1f), %d estaciones\n', variante, 3L - variante,
              sum(dif), sqrt(length(dif)) * sd(dif), length(dif)))
}
