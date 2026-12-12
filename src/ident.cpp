// The identification check's pooled bound on the units' covariance forms
// (R/mxlogit_ident.R, `.forms_pool_add()` and `.forms_pool_grow()`): its sum
// of the forms' outer products, a square matrix in the number of spread
// parameters, is updated in place, since at a few thousand parameters each
// copy of it takes hundreds of megabytes.
#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#ifndef FCONE
#define FCONE
#endif
#include <algorithm>
#include <vector>

//' Add a block's outer products to a symmetric matrix's lower triangle, in
//' place
//'
//' `G`'s lower triangle becomes that of `G + Y Y'`; its strict upper
//' triangle is left as it was, as `eigen(symmetric = TRUE)` reads only the
//' lower one (`.ident_fill_upper()` copies it over). `Y Y'` is formed a
//' panel of 128 columns at a time (BLAS `dgemm`) and then added, so that
//' each entry of `G` is rounded once per call, whatever the BLAS: a rank-k
//' update in place (`dsyrk`) may round it once per column of `Y`.
//' @param G A square double matrix, changed in place: no other R object may
//'   share it. Any other type stops, as Rcpp would add to a converted copy.
//' @param Y A numeric matrix with as many rows as `G`.
//' @returns NULL, invisibly.
//' @noRd
// [[Rcpp::export(.ident_add_outer, rng = false)]]
void ident_add_outer(SEXP G, Rcpp::NumericMatrix Y) {
  if (TYPEOF(G) != REALSXP || !Rf_isMatrix(G)) Rcpp::stop("G must be a double matrix");
  Rcpp::NumericMatrix Gm(G);
  int p = Gm.nrow();
  int n = Y.ncol();
  if (Gm.ncol() != p || Y.nrow() != p) Rcpp::stop("non-conformable arguments");
  if (p == 0 || n == 0) return;
  const int w = std::min(p, 128);
  std::vector<double> S(static_cast<size_t>(p) * w);
  const double one = 1.0, zero = 0.0;
  double* g = Gm.begin();
  const double* y = Y.begin();
  for (int j0 = 0; j0 < p; j0 += w) {
    int jw = std::min(w, p - j0);
    int m = p - j0;
    // rows j0.. of Y Y', columns j0..j0 + jw - 1
    F77_CALL(dgemm)("N", "T", &m, &jw, &n, &one, y + j0, &p, y + j0, &p, &zero,
                    S.data(), &m FCONE FCONE);
    for (int jj = 0; jj < jw; ++jj) {
      double* gc = g + static_cast<size_t>(j0 + jj) * p + j0;
      const double* sc = S.data() + static_cast<size_t>(jj) * m;
      for (int i = jj; i < m; ++i) gc[i] += sc[i];
    }
  }
}

//' Copy a square matrix's lower triangle onto its upper one, in place
//' @param G A square double matrix, changed in place: no other R object may
//'   share it. Any other type stops, as Rcpp would fill a converted copy.
//' @returns NULL, invisibly.
//' @noRd
// [[Rcpp::export(.ident_fill_upper, rng = false)]]
void ident_fill_upper(SEXP G) {
  if (TYPEOF(G) != REALSXP || !Rf_isMatrix(G)) Rcpp::stop("G must be a double matrix");
  Rcpp::NumericMatrix Gm(G);
  R_xlen_t p = Gm.nrow();
  if (Gm.ncol() != p) Rcpp::stop("G must be square");
  double* g = Gm.begin();
  for (R_xlen_t j = 1; j < p; ++j) {
    for (R_xlen_t i = 0; i < j; ++i) g[i + j * p] = g[j + i * p];
  }
}
