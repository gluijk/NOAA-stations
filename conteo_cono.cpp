#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]

// [[Rcpp::export]]
IntegerMatrix contar_estaciones_cono_cpp(NumericVector lon_est,
                                        NumericVector lat_est,
                                        int n_lon,
                                        int n_lat,
                                        double alpha = NA_REAL,
                                        double s = NA_REAL,
                                        double R = 6371.0) {								

  const double deg2rad = M_PI / 180.0;
  const double rad2deg = 180.0 / M_PI;
  const int n_est = lon_est.size();

  if (n_lon <= 0 || n_lat <= 0) {
    stop("n_lon y n_lat deben ser mayores que 0.");
  }
  if (lat_est.size() != n_est) {
    stop("lon_est y lat_est deben tener la misma longitud.");
  }
  if (!NumericVector::is_na(s) && (R <= 0.0 || NumericVector::is_na(R))) {
    stop("R (en km) debe ser positivo cuando se especifica s.");
  }

  const bool tiene_alpha = !NumericVector::is_na(alpha);
  const bool tiene_s     = !NumericVector::is_na(s);

  if (tiene_alpha && tiene_s) {
    stop("Especifica solo uno de los dos parámetros: 'alpha' o 's', no ambos.");
  }
  if (!tiene_alpha && !tiene_s) {
    stop("Debes especificar 'alpha' (en grados) o 's' (radio geodésico en km).");
  }

  // Convertimos a semiángulo en radianes (alpha_rad) y en grados (alpha)
  double alpha_rad = 0.0;
  if (tiene_s) {
    if (s < 0.0) {
      stop("El radio geodésico 's' (en km) no puede ser negativo.");
    }
    alpha_rad = s / R;
    alpha = alpha_rad * rad2deg;
  } else {
    if (alpha < 0.0) {
      stop("El semiángulo 'alpha' (en grados) no puede ser negativo.");
    }
    alpha_rad = alpha * deg2rad;
  }

  // Umbral del producto escalar: cos(alpha_rad).
  // Como cos() es decreciente en [0, pi], estar dentro del cono (psi <= alpha_rad)
  // equivale exactamente a cos(psi) >= cos(alpha_rad).
  const double cos_umbral = std::cos(alpha_rad);

  // -------------------------------------------------------------------------
  // 1. PRE-CÁLCULO DE COORDENADAS CARTESIANAS 3D DE LAS ESTACIONES
  // -------------------------------------------------------------------------
  std::vector<double> sx(n_est), sy(n_est), sz(n_est);

  for (int k = 0; k < n_est; ++k) {
    double lon_r = lon_est[k] * deg2rad;
    double lat_r = lat_est[k] * deg2rad;
    double cos_lat = std::cos(lat_r);

    sx[k] = cos_lat * std::cos(lon_r);
    sy[k] = cos_lat * std::sin(lon_r);
    sz[k] = std::sin(lat_r);
  }

  // Matriz de salida: filas = latitud (n_lat), columnas = longitud (n_lon)
  IntegerMatrix conteo(n_lat, n_lon);
  int* ptr_conteo = conteo.begin();

  // Paso angular de cada celda de la rejilla equiespaciada
  const double d_lon = 360.0 / static_cast<double>(n_lon);
  const double d_lat = 180.0 / static_cast<double>(n_lat);

  // -------------------------------------------------------------------------
  // 2. BARRIDO PARALELO DE LA REJILLA
  // -------------------------------------------------------------------------
  #pragma omp parallel for collapse(2) schedule(static)
  for (int j = 0; j < n_lon; ++j) {
    for (int i = 0; i < n_lat; ++i) {

      double lon_c = (-180.0 + (j + 0.5) * d_lon) * deg2rad;
      double lat_c = ( 90.0 - (i + 0.5) * d_lat) * deg2rad;

      double cos_lat_c = std::cos(lat_c);
      double cx = cos_lat_c * std::cos(lon_c);
      double cy = cos_lat_c * std::sin(lon_c);
      double cz = std::sin(lat_c);

      // Filtro rápido por latitud usando el semiángulo en radianes
      double sin_lat_min = std::sin(std::max(-M_PI_2, lat_c - alpha_rad));
      double sin_lat_max = std::sin(std::min( M_PI_2, lat_c + alpha_rad));

      int cuenta = 0;

      for (int k = 0; k < n_est; ++k) {
        double z_k = sz[k];
        if (z_k >= sin_lat_min && z_k <= sin_lat_max) {
          double dot = cx * sx[k] + cy * sy[k] + cz * z_k;
          if (dot >= cos_umbral) {
            ++cuenta;
          }
        }
      }

      // Orden column-major de R: fila i, columna j -> j * n_lat + i
      ptr_conteo[j * n_lat + i] = cuenta;
    }
  }

  return conteo;
}
