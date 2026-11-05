// Modelo OD bayesiano, etapa 1: el mismo modelo que od_am.stan, con dos cambios de cómputo.
//  1. Se parametriza con log m_i = log((1 - e_i) mu_i), que es lo que informan las entradas, y mu se
//     deriva. Así la cresta entre la evasión media, mu y kappa no pasa por las entradas. La previa
//     sigue puesta sobre log mu. El cambio (log m, e) -> (log mu, e) tiene jacobiano 1, así que el
//     modelo es el mismo.
//  2. Cada fila se normaliza una sola vez (log_softmax), y la encuesta usa esas log-probabilidades.
//     Se omite la constante del multinomial, que no depende de los parámetros.

functions {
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
  matrix[n, n] g;
  matrix<lower=0, upper=1>[n, n] F;

  int<lower=0> KN;
  array[KN] int<lower=1, upper=n> iN;
  array[KN] int<lower=1, upper=D> dN;
  array[KN] int<lower=0> N;
  int<lower=0> KX;
  array[KX] int<lower=1, upper=n> jX;
  array[KX] int<lower=1, upper=D> dX;
  array[KX] int<lower=0> X;

  int<lower=0> S;
  array[S] int<lower=1, upper=n> fila;
  array[S, n] int<lower=0> y;

  vector[n] log_mu0;
  real<lower=0, upper=1> e0;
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
  matrix[S, n] Y;                       // la encuesta como matriz, para el producto punto
  for (s in 1:S)
    Y[s] = to_row_vector(y[s]);
}

parameters {
  vector[n] log_m;                      // log de las entradas registradas esperadas
  vector[n] beta_raw;
  real<lower=0> sigma_beta;
  real<lower=0> theta;
  vector[nz] epsz_raw;
  array[con_z] real<lower=0> sigma_z;
  vector[np] epsp_raw;
  array[con_p] real<lower=0> sigma_p;

  vector[Z] ez_raw;
  vector[n] ei_raw;
  real<lower=0> tau_z;
  real<lower=0> tau_i;
  real<lower=0, upper=1> kappa;

  vector[D] dia_raw;
  real<lower=0> sigma_dia;
  real<lower=0> phi_N;
  real<lower=0> phi_X;
}

transformed parameters {
  vector[n] e = inv_logit(logit(e0) + tau_z * ez_raw[zona] + tau_i * ei_raw);
  vector[n] log_mu = log_m - log1m(e);
  vector[n] mu = exp(log_mu);
  vector[n] beta = sigma_beta * beta_raw;
  vector[D] dia = exp(sigma_dia * dia_raw);
  vector[nz] epsz;
  vector[np] epsp;
  if (con_z) epsz = sigma_z[1] * epsz_raw;
  if (con_p) epsp = sigma_p[1] * epsp_raw;
}

model {
  matrix[n, n] eta = predictor(n, idz, g, beta, theta, variante, epsz, epsp);
  matrix[n, n] logP;
  for (i in 1:n)
    logP[i] = log_softmax(eta[i]')';
  vector[n] salida_esp = (exp(logP) .* F)' * mu;   // sum_i mu_i p_ij F_ij

  N ~ neg_binomial_2(exp(log_m[iN]) .* dia[dN], phi_N);
  X ~ neg_binomial_2(kappa * salida_esp[jX] .* dia[dX], phi_X);
  target += sum(Y .* logP[fila]);       // multinomial sin la constante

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
  vector[S] log_lik;
  real evasion_media = dot_product(e, mu) / sum(mu);
  {
    matrix[n, n] eta = predictor(n, idz, g, beta, theta, variante, epsz, epsp);
    for (s in 1:S)
      log_lik[s] = multinomial_logit_lpmf(y[s] | eta[fila[s]]');
  }
}
