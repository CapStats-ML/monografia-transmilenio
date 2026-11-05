// Modelo OD bayesiano, etapa 1: punta AM (propuestas/2026-10-18_modelo_od.md, §2).
//   lambda_ij = mu_i p_ij,  p_i. = softmax_j(beta_j - theta g_ij + eps_ij),  p_ii = 0
//   Entradas  N_id ~ NegBin((1 - e_i) mu_i dia_d, phi_N)
//   Salidas   X_jd ~ NegBin(kappa dia_d sum_i mu_i p_ij F_ij, phi_X)    (F: núcleo de retardo, dato)
//   EODI      y_i. | n_i ~ Multinomial(p_i.)                              (solo estaciones encuestadas)
// Variantes de eps (decisión D2): 1 sin eps; 2 por par de zonas; 3 por par de estaciones, contraído
// hacia el de su par de zonas.

functions {
  // Predictor lineal de la elección de destino; la diagonal queda en -50 (probabilidad ~ 1e-22)
  // idz: par de zonas de cada celda, en el orden por columnas de to_matrix
  matrix predictor(int n, array[] int idz, matrix g, vector beta, real theta,
                   int variante, vector epsz, vector epsp) {
    matrix[n, n] eta = rep_matrix(beta', n) - theta * g;
    if (variante >= 2)
      eta += to_matrix(epsz[idz], n, n);
    if (variante == 3)
      eta += to_matrix(epsp, n, n);
    for (i in 1:n)
      eta[i, i] = -50;
    return eta;
  }
}

data {
  int<lower=2> n;
  int<lower=1> D;
  int<lower=1> Z;
  array[n] int<lower=1, upper=Z> zona;
  matrix[n, n] g;                       // log del costo; la diagonal no se usa
  matrix<lower=0, upper=1>[n, n] F;     // fracción de las entradas de i que sale por j en la ventana

  int<lower=0> KN;                      // entradas observadas, una por estación-día
  array[KN] int<lower=1, upper=n> iN;
  array[KN] int<lower=1, upper=D> dN;
  array[KN] int<lower=0> N;
  int<lower=0> KX;                      // salidas observadas
  array[KX] int<lower=1, upper=n> jX;
  array[KX] int<lower=1, upper=D> dX;
  array[KX] int<lower=0> X;

  int<lower=0> S;                       // estaciones encuestadas
  array[S] int<lower=1, upper=n> fila;
  array[S, n] int<lower=0> y;

  vector[n] log_mu0;                    // centro de la previa de log mu
  real<lower=0, upper=1> e0;            // evasión de referencia (índice oficial)
  int<lower=1, upper=3> variante;
}

transformed data {
  int nz = variante >= 2 ? Z * Z : 0;
  int np = variante == 3 ? n * n : 0;
  int con_z = variante >= 2;
  int con_p = variante == 3;
  array[n * n] int idz;
  for (j in 1:n)
    for (i in 1:n)
      idz[(j - 1) * n + i] = (zona[i] - 1) * Z + zona[j];
}

parameters {
  vector[n] log_mu;
  vector[n] beta_raw;
  real<lower=0> sigma_beta;
  real<lower=0> theta;
  vector[nz] epsz_raw;
  array[con_z] real<lower=0> sigma_z;
  vector[np] epsp_raw;
  array[con_p] real<lower=0> sigma_p;

  vector[Z] ez_raw;                     // evasión: efecto de zona y de estación, en escala logit
  vector[n] ei_raw;
  real<lower=0> tau_z;
  real<lower=0> tau_i;
  real<lower=0, upper=1> kappa;         // salidas registradas por viaje (incluye lo que F no capta)

  vector[D] dia_raw;                    // choque común del día
  real<lower=0> sigma_dia;
  real<lower=0> phi_N;
  real<lower=0> phi_X;
}

transformed parameters {
  vector[n] mu = exp(log_mu);
  vector[n] beta = sigma_beta * beta_raw;
  vector[n] e = inv_logit(logit(e0) + tau_z * ez_raw[zona] + tau_i * ei_raw);
  vector[D] dia = exp(sigma_dia * dia_raw);
  vector[nz] epsz;
  vector[np] epsp;
  if (con_z) epsz = sigma_z[1] * epsz_raw;
  if (con_p) epsp = sigma_p[1] * epsp_raw;
}

model {
  matrix[n, n] eta = predictor(n, idz, g, beta, theta, variante, epsz, epsp);
  matrix[n, n] P;
  vector[n] salida_esp;
  for (i in 1:n)
    P[i] = softmax(eta[i]')';
  salida_esp = (P .* F)' * mu;   // sum_i mu_i p_ij F_ij

  N ~ neg_binomial_2((1 - e[iN]) .* mu[iN] .* dia[dN], phi_N);
  X ~ neg_binomial_2(kappa * salida_esp[jX] .* dia[dX], phi_X);
  for (s in 1:S)
    y[s] ~ multinomial_logit(eta[fila[s]]');

  log_mu ~ normal(log_mu0, 1);
  beta_raw ~ std_normal();
  sigma_beta ~ normal(0, 2);
  theta ~ normal(1, 1);
  epsz_raw ~ std_normal();
  sigma_z ~ normal(0, 1);
  epsp_raw ~ std_normal();
  sigma_p ~ normal(0, 1);
  ez_raw ~ std_normal();
  ei_raw ~ std_normal();
  tau_z ~ normal(0, 0.5);
  tau_i ~ normal(0, 0.5);
  kappa ~ beta(2, 1);
  dia_raw ~ std_normal();
  sigma_dia ~ normal(0, 0.1);
  phi_N ~ lognormal(log(500), 2);
  phi_X ~ lognormal(log(500), 2);
}

generated quantities {
  vector[S] log_lik;                    // por estación encuestada, para PSIS-LOO
  real evasion_media = dot_product(e, mu) / sum(mu);
  {
    matrix[n, n] eta = predictor(n, idz, g, beta, theta, variante, epsz, epsp);
    for (s in 1:S)
      log_lik[s] = multinomial_logit_lpmf(y[s] | eta[fila[s]]');
  }
}
