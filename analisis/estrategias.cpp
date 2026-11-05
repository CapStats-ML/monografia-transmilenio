// Estrategias óptimas de Spiess y Florian (1989), sin congestión, hacia un destino. Lo usan el 18, el
// 19, el 20 y el 21. Aristas con frecuencia finita (abordajes): el pasajero espera a la vez todas las líneas
// atractivas del vértice y toma la primera que pasa; la espera es alpha / suma de frecuencias, con
// alpha = beta_espera * eta. Aristas con frecuencia infinita (recorrido, descenso): deterministas.
// Devuelve, para cada vértice, el costo esperado u hasta el destino y sus componentes (tiempo en
// vehículo, espera sin ponderar, transbordos), y si cargar = TRUE la probabilidad de que un viaje desde
// cada origen use cada arista (tripletes arista, origen, probabilidad).

#include <Rcpp.h>
#include <queue>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export]]
List sf_destino(IntegerVector desde, IntegerVector hacia, NumericVector costo, NumericVector frec,
                NumericVector t_vehiculo, LogicalVector transbordo, int n_vertices, double alpha,
                double eta, int destino, IntegerVector origenes, bool cargar) {
  const int m = desde.size();
  const double INF = R_PosInf;
  std::vector<std::vector<int>> entrantes(n_vertices);
  for (int a = 0; a < m; a++) entrantes[hacia[a]].push_back(a);

  std::vector<double> u(n_vertices, INF), f(n_vertices, 0.0);
  std::vector<int> orden_etiqueta(n_vertices, -1);
  std::vector<char> examinada(m, 0), atractiva(m, 0);
  int contador = 0;
  typedef std::pair<double, int> Par;
  std::priority_queue<Par, std::vector<Par>, std::greater<Par>> cola;

  u[destino] = 0; orden_etiqueta[destino] = contador++;
  for (int a : entrantes[destino]) cola.push(Par(costo[a], a));

  while (!cola.empty()) {
    Par p = cola.top(); cola.pop();
    int a = p.second;
    if (examinada[a]) continue;
    int i = desde[a], j = hacia[a];
    double v = u[j] + costo[a];
    if (p.first > v + 1e-12) continue;   // clave vieja: u[j] bajó y ya se volvió a poner en la cola
    examinada[a] = 1;
    if (u[i] <= v + 1e-12) continue;   // empate: no se agrega (con penalidad 0, andén y bus formarían un ciclo)
    double u_ant = u[i];
    if (std::isinf(frec[a])) {
      if (std::isinf(f[i]) && u[i] <= v) continue;
      u[i] = v; f[i] = INF; atractiva[a] = 1;
    } else {
      if (std::isinf(f[i])) continue;
      if (f[i] == 0) u[i] = (alpha + frec[a] * v) / frec[a];
      else u[i] = (f[i] * u[i] + frec[a] * v) / (f[i] + frec[a]);
      f[i] += frec[a]; atractiva[a] = 1;
    }
    if (orden_etiqueta[i] < 0) orden_etiqueta[i] = contador++;
    if (u[i] < u_ant) for (int b : entrantes[i]) if (!examinada[b]) cola.push(Par(u[i] + costo[b], b));
  }

  // Un vértice determinista (f infinita) se queda solo con su última arista atractiva
  std::vector<std::vector<int>> salientes(n_vertices);
  for (int a = 0; a < m; a++) if (atractiva[a]) salientes[desde[a]].push_back(a);
  for (int i = 0; i < n_vertices; i++)
    if (std::isinf(f[i]) && salientes[i].size() > 1) {
      int mejor = salientes[i][0];
      for (int a : salientes[i]) if (u[hacia[a]] + costo[a] < u[hacia[mejor]] + costo[mejor]) mejor = a;
      for (int a : salientes[i]) atractiva[a] = (a == mejor);
      salientes[i] = std::vector<int>(1, mejor);
    }

  // Orden: u creciente y, en empates, el de etiqueta
  std::vector<int> vs;
  for (int i = 0; i < n_vertices; i++) if (std::isfinite(u[i])) vs.push_back(i);
  std::sort(vs.begin(), vs.end(), [&](int x, int y) {
    if (u[x] != u[y]) return u[x] < u[y];
    return orden_etiqueta[x] < orden_etiqueta[y];
  });

  std::vector<double> tv(n_vertices, 0.0), es(n_vertices, 0.0), tr(n_vertices, 0.0);
  for (int i : vs) {
    if (i == destino) continue;
    double ftot = f[i];
    if (!std::isinf(ftot)) es[i] = eta / ftot;
    for (int a : salientes[i]) {
      double w = std::isinf(ftot) ? 1.0 : frec[a] / ftot;
      int j = hacia[a];
      tv[i] += w * (tv[j] + t_vehiculo[a]);
      es[i] += w * es[j];
      tr[i] += w * (tr[j] + (transbordo[a] ? 1.0 : 0.0));
    }
  }

  const int no = origenes.size();
  NumericVector g(no), g_tv(no), g_es(no), g_tr(no);
  for (int k = 0; k < no; k++) {
    int o = origenes[k];
    g[k] = u[o]; g_tv[k] = tv[o]; g_es[k] = es[o]; g_tr[k] = tr[o];
  }
  List salida = List::create(Named("costo") = g, Named("vehiculo") = g_tv, Named("espera") = g_es,
                             Named("transbordos") = g_tr);
  if (!cargar) return salida;

  // Carga: una unidad desde cada origen, en orden de u decreciente
  std::vector<double> V((size_t)n_vertices * no, 0.0);
  for (int k = 0; k < no; k++) if (std::isfinite(u[origenes[k]])) V[(size_t)origenes[k] * no + k] = 1.0;
  std::vector<int> ta, tk; std::vector<double> tp;
  for (int q = (int)vs.size() - 1; q >= 0; q--) {
    int i = vs[q];
    if (i == destino) continue;
    double ftot = f[i];
    for (int a : salientes[i]) {
      double w = std::isinf(ftot) ? 1.0 : frec[a] / ftot;
      int j = hacia[a];
      for (int k = 0; k < no; k++) {
        double x = V[(size_t)i * no + k];
        if (x <= 1e-12) continue;
        V[(size_t)j * no + k] += w * x;
        ta.push_back(a + 1); tk.push_back(k + 1); tp.push_back(w * x);
      }
    }
  }
  salida["arista"] = wrap(ta); salida["origen"] = wrap(tk); salida["prob"] = wrap(tp);
  return salida;
}
