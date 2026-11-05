// Modelo OD bayesiano, etapa 1: el de od_am_rapido.stan con dos cambios, por el cambio de red entre la
// EODI (2023) y los conteos (sep 2026); ver bitácora del 27 oct 2026.
//  1. Encuesta agrupada: el destino de cada encuestado se observa solo hasta su grupo de destino G,
//     y_iG | n_i ~ Multinomial(sum_{j en G} p_ij). En la mayoría de las estaciones el grupo es la
//     propia estación; en la Caracas Centro y en dos tramos de la NQS agrupa varias.
//  2. Evasión solo por zona: con un efecto por estación, el modelo inflaba la evasión de unas pocas
//     estaciones hasta e ~ 1 para fabricar orígenes. La evasión no se identifica (§5.2.6, punto 3).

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

  int<lower=1> K;                       // grupos de destino
  array[n] int<lower=1, upper=K> grupo;
  int<lower=0> S;
  array[S] int<lower=1, upper=n> fila;
  array[S, K] int<lower=0> y;           // encuesta por grupo de destino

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
  matrix[n, K] A = rep_matrix(0, n, K);  // A[j, G] = 1 si la estación j está en el grupo G
  for (j in 1:n)
    A[j, grupo[j]] = 1;
  matrix[S, K] Y;
  for (s in 1:S)
    Y[s] = to_row_vector(y[s]);
}

parameters {
  vector[n] log_m;
  vector[n] beta_raw;
  real<lower=0> sigma_beta;
  real<lower=0> theta;
  vector[nz] epsz_raw;
  array[con_z] real<lower=0> sigma_z;
  vector[np] epsp_raw;
  array[con_p] real<lower=0> sigma_p;

  vector[Z] ez_raw;                     // evasión: solo efecto de zona, en escala logit
  real<lower=0> tau_z;
  real<lower=0, upper=1> kappa;

  vector[D] dia_raw;
  real<lower=0> sigma_dia;
  real<lower=0> phi_N;
  real<lower=0> phi_X;
}

transformed parameters {
  vector[n] e = inv_logit(logit(e0) + tau_z * ez_raw[zona]);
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
  matrix[n, n] P;
  for (i in 1:n)
    P[i] = softmax(eta[i]')';
  vector[n] salida_esp = (P .* F)' * mu;   // sum_i mu_i p_ij F_ij

  N ~ neg_binomial_2(exp(log_m[iN]) .* dia[dN], phi_N);
  X ~ neg_binomial_2(kappa * salida_esp[jX] .* dia[dX], phi_X);
  target += sum(Y .* log(P[fila] * A));   // multinomial agrupado, sin la constante

  log_mu ~ normal(log_mu0, 1);
  beta_raw ~ std_normal();
  sigma_beta ~ normal(0, 2);
  theta ~ normal(1, 1);
  epsz_raw ~ std_normal();
  sigma_z ~ normal(0, 1);
  epsp_raw ~ std_normal();
  sigma_p ~ normal(0, 1);
  ez_raw ~ std_normal();
  tau_z ~ normal(0, 0.5);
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
    for (s in 1:S) {
      vector[K] q = A' * softmax(eta[fila[s]]');
      log_lik[s] = multinomial_lpmf(y[s] | q / sum(q));
    }
  }
}
