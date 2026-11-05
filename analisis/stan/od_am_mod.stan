// Modelo OD bayesiano, etapa 1: el de od_am_agrupado.stan con dos cambios (bitácora del 27 oct 2026).
//  1. Dos fuentes de destinos: la EODI (2023, encuesta) y la MOD de TMSA (2023-II, tarjeta con bajada
//     inferida). Cada una por sus grupos de destino y con Dirichlet-multinomial:
//       y_i | n_i ~ DirMult(alpha * q_i),  q_iG = sum_{j en G} p_ij,
//     con su propia concentración alpha. Si alpha -> infinito es la multinomial; un alpha finito mide
//     cuánto se aparta la fuente de la P común, y evita que la MOD pese como millones de encuestas.
//  2. Evasión global: un solo e con previa informativa (índice troncal de TMSA). TMSA no la desagrega
//     por estación, y con evasión por zona el modelo la usaba para fabricar orígenes.
//  3. Impedancia gamma, a log c_ij - b c_ij (Ortúzar y Willumsen, 2011, cap. 5), en lugar de
//     -theta log c_ij: en la MOD los viajes de 0 a 5 min son menos que los de 5 a 15 (se hacen a
//     pie), y con theta >= 0 el modelo llevaba theta a 0. Con a libre y b > 0 el máximo está en a/b.
//  4. (3 nov 2026) La previa de nivel va sobre las entradas pagas m_i, centrada en las registradas,
//     y no sobre mu_i centrada en m_i / (1 - e0): así e0 entra solo por la previa de e (anexo B).
//     Los ajustes anteriores al 3 nov usaron la previa sobre mu.

functions {
  matrix predictor(int n, array[] int idz, matrix g, matrix h, vector beta, real a_imp, real b_imp,
                   int variante, vector epsz, vector epsp) {
    matrix[n, n] eta = rep_matrix(beta', n) + a_imp * g - b_imp * h;
    if (variante >= 2)
      eta += to_matrix(epsz[idz], n, n);
    if (variante == 3)
      eta += to_matrix(epsp, n, n);
    for (i in 1:n)
      eta[i, i] = -50;
    return eta;
  }
  // Dirichlet-multinomial de cada fila, sin el coeficiente multinomial (no depende de los parámetros)
  vector dirmult_filas(matrix Y, vector tot, matrix Q, real alpha) {
    int S = rows(Y);
    vector[S] lp;
    for (s in 1:S) {
      row_vector[cols(Y)] a = alpha * Q[s] / sum(Q[s]);
      lp[s] = lgamma(alpha) - lgamma(alpha + tot[s]) + sum(lgamma(a + Y[s]) - lgamma(a));
    }
    return lp;
  }
}

data {
  int<lower=2> n;
  int<lower=1> D;
  int<lower=1> Z;
  array[n] int<lower=1, upper=Z> zona;
  matrix[n, n] g;                       // log del costo (minutos)
  matrix<lower=0>[n, n] h;              // costo en horas
  matrix<lower=0, upper=1>[n, n] F;

  int<lower=0> KN;
  array[KN] int<lower=1, upper=n> iN;
  array[KN] int<lower=1, upper=D> dN;
  array[KN] int<lower=0> N;
  int<lower=0> KX;
  array[KX] int<lower=1, upper=n> jX;
  array[KX] int<lower=1, upper=D> dX;
  array[KX] int<lower=0> X;

  int<lower=1> K;                       // EODI: grupos de destino
  array[n] int<lower=1, upper=K> grupo;
  int<lower=0> S;
  array[S] int<lower=1, upper=n> fila;
  array[S, K] int<lower=0> y;

  int<lower=1> K2;                      // MOD: grupos de destino
  array[n] int<lower=1, upper=K2> grupo2;
  int<lower=0> S2;
  array[S2] int<lower=1, upper=n> fila2;
  array[S2, K2] int<lower=0> y2;        // viajes por día hábil (expandidos y redondeados)

  vector[n] log_m0;                     // log de las entradas registradas medias
  real<lower=0, upper=1> e0;            // evasión de referencia (media de la previa)
  real<lower=0> e_sd;                   // desviación de la previa de la evasión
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
  matrix[n, K] A = rep_matrix(0, n, K);   // A[j, G] = 1 si la estación j está en el grupo G
  matrix[n, K2] A2 = rep_matrix(0, n, K2);
  for (j in 1:n) {
    A[j, grupo[j]] = 1;
    A2[j, grupo2[j]] = 1;
  }
  matrix[S, K] Y;
  matrix[S2, K2] Y2;
  for (s in 1:S)
    Y[s] = to_row_vector(y[s]);
  for (s in 1:S2)
    Y2[s] = to_row_vector(y2[s]);
  vector[S] tot = Y * rep_vector(1, K);
  vector[S2] tot2 = Y2 * rep_vector(1, K2);
  // previa beta de la evasión con media e0 y desviación e_sd
  real e_a = e0 * (e0 * (1 - e0) / square(e_sd) - 1);
  real e_b = (1 - e0) * (e0 * (1 - e0) / square(e_sd) - 1);
}

parameters {
  vector[n] log_m;
  vector[n] beta_raw;
  real<lower=0> sigma_beta;
  real a_imp;
  real<lower=0> b_imp;
  vector[nz] epsz_raw;
  array[con_z] real<lower=0> sigma_z;
  vector[np] epsp_raw;
  array[con_p] real<lower=0> sigma_p;

  real<lower=0, upper=1> e;
  real<lower=0, upper=1> kappa;
  real<lower=0> alpha_enc;
  real<lower=0> alpha_mod;

  vector[D] dia_raw;
  real<lower=0> sigma_dia;
  real<lower=0> phi_N;
  real<lower=0> phi_X;
}

transformed parameters {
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
  matrix[n, n] eta = predictor(n, idz, g, h, beta, a_imp, b_imp, variante, epsz, epsp);
  matrix[n, n] P;
  for (i in 1:n)
    P[i] = softmax(eta[i]')';
  vector[n] salida_esp = (P .* F)' * mu;   // sum_i mu_i p_ij F_ij

  N ~ neg_binomial_2(exp(log_m[iN]) .* dia[dN], phi_N);
  X ~ neg_binomial_2(kappa * salida_esp[jX] .* dia[dX], phi_X);
  target += sum(dirmult_filas(Y, tot, P[fila] * A, alpha_enc));
  target += sum(dirmult_filas(Y2, tot2, P[fila2] * A2, alpha_mod));

  log_m ~ normal(log_m0, 1);
  beta_raw ~ std_normal();
  sigma_beta ~ normal(0, 2);
  a_imp ~ normal(0, 1);
  b_imp ~ normal(0, 5);
  epsz_raw ~ std_normal();
  sigma_z ~ normal(0, 1);
  epsp_raw ~ std_normal();
  sigma_p ~ normal(0, 1);
  e ~ beta(e_a, e_b);
  kappa ~ beta(2, 1);
  alpha_enc ~ lognormal(log(300), 1.5);
  alpha_mod ~ lognormal(log(300), 1.5);
  dia_raw ~ std_normal();
  sigma_dia ~ normal(0, 0.1);
  phi_N ~ lognormal(log(500), 2);
  phi_X ~ lognormal(log(500), 2);
}

generated quantities {
  vector[S] log_lik;                    // EODI, por estación encuestada (PSIS-LOO)
  vector[S2] log_lik_mod;               // MOD, por estación de origen
  {
    matrix[n, n] eta = predictor(n, idz, g, h, beta, a_imp, b_imp, variante, epsz, epsp);
    matrix[n, n] P;
    for (i in 1:n)
      P[i] = softmax(eta[i]')';
    log_lik = dirmult_filas(Y, tot, P[fila] * A, alpha_enc);
    log_lik_mod = dirmult_filas(Y2, tot2, P[fila2] * A2, alpha_mod);
  }
}
