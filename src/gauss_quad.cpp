#include <Rcpp.h>

using namespace Rcpp;

//' Gauss-Laguerre quadrature
//'
//' Computes the node and the weights for the Gauss-Laguerre quadrature (integral on the whole real line)
//'
//' @name gauss_laguerre
//' @param N the number of evaluations
//' @return a list containing two numeric vectors of length N, the first one containing the nodes and the second one the weights
//' @importFrom Rcpp evalCpp
//' @export
// [[Rcpp::export]]
List gauss_laguerre(int N) {
  double eps = 1E-14;
  double z, z1, p1, p2, p3, pp, ai;
  NumericVector x(N);
  NumericVector w(N);
  for (int i = 0; i < N; i++){
    if (i == 0){
      z = 3 / (1 + 2.4 * N);
    } else if (i == 1){
      z = z + 15 / (1 + 2.5 * N);
    } else {
      ai = i - 1;
      z = z + ( (1 + 2.55 * ai) / (1.9 * ai)) * (z - x[i - 2]);
    }
    z1 = 1E03;
    while ( sqrt(pow(z1 - z, 2)) > eps){
      p1 = 1;
      p2 = 0;
      for (int j = 0; j < N; j++){
	p3 = p2;
	p2 = p1;
	p1 = ( (2 * j + 1 - z) * p2 - j * p3) / (j + 1);
      }
      pp = (N * p1 - N * p2) / z;
      z1 = z;
      z = z1 - p1 / pp;
    }
    x[i] = z;
    w[i] = - 1 / (pp * N * p2);
  }
  return(List::create(_["nodes"] = x, _["weights"] = w));
}
