#include <Rcpp.h>
#include <R_ext/Applic.h>
#include <cmath>
#include <vector>

// The adjustment matrix contains an intercept followed by covariate columns.
// [[Rcpp::export]]
Rcpp::List linear_regression_cpp(const Rcpp::NumericMatrix& expression,
                                 const Rcpp::NumericMatrix& fitness,
                                 const Rcpp::NumericMatrix& adjustment,
                                 Rcpp::Nullable<Rcpp::LogicalMatrix> pairs = R_NilValue) {
  const int cells = expression.nrow();
  int p = adjustment.ncol() + 1;
  const bool select_pairs = pairs.isNotNull();
  Rcpp::LogicalMatrix selected;
  if (select_pairs) selected = Rcpp::LogicalMatrix(pairs);
  Rcpp::NumericMatrix slopes(expression.ncol(), fitness.ncol());
  Rcpp::NumericMatrix p_values(expression.ncol(), fitness.ncol());
  std::fill(slopes.begin(), slopes.end(), NA_REAL);
  std::fill(p_values.begin(), p_values.end(), NA_REAL);

  for (int j = 0; j < expression.ncol(); ++j) {
    bool nonzero = false;
    for (int i = 0; i < cells; ++i)
      if (!R_IsNA(expression(i, j)) && !R_IsNaN(expression(i, j)) && expression(i, j) != 0)
        nonzero = true;
    if (!nonzero) continue;

    for (int k = 0; k < fitness.ncol(); ++k) {
      if (select_pairs && selected(j, k) != TRUE) continue;
      std::vector<int> rows;
      for (int i = 0; i < cells; ++i) {
        bool complete = !R_IsNA(expression(i, j)) && !R_IsNaN(expression(i, j)) &&
          !R_IsNA(fitness(i, k)) && !R_IsNaN(fitness(i, k));
        for (int c = 0; c < adjustment.ncol(); ++c)
          complete = complete && !R_IsNA(adjustment(i, c)) && !R_IsNaN(adjustment(i, c));
        if (complete) rows.push_back(i);
      }
      int n = rows.size();
      if (n == 0) Rcpp::stop("0 (non-NA) cases");
      std::vector<double> x(n * p), y(n), residuals(n), qty(n), coefficients(p),
        qraux(p), work(2 * p);
      std::vector<int> pivot(p);
      for (int c = 0; c < p; ++c) pivot[c] = c + 1;
      for (int i = 0; i < n; ++i) {
        const int row = rows[i];
        y[i] = fitness(row, k);
        x[i] = adjustment(row, 0);
        x[i + n] = expression(row, j);
        for (int c = 1; c < adjustment.ncol(); ++c)
          x[i + n * (c + 1)] = adjustment(row, c);
      }
      for (double value : x) if (!R_FINITE(value)) Rcpp::stop("Non-finite model matrix value");
      for (double value : y) if (!R_FINITE(value)) Rcpp::stop("Non-finite fitness value");
      int ny = 1, rank = 0;
      double tolerance = 1e-7;
      F77_CALL(dqrls)(x.data(), &n, &p, y.data(), &ny, &tolerance,
                      coefficients.data(), residuals.data(), qty.data(), &rank,
                      pivot.data(), qraux.data(), work.data());
      int position = -1;
      for (int c = 0; c < rank; ++c) if (pivot[c] == 2) position = c;
      if (position < 0) continue;
      slopes(j, k) = coefficients[position];
      if (n <= rank) continue;

      // The squared norm of this solution is the expression coefficient's
      // diagonal element of (X'X)^-1, without forming the cross-product.
      std::vector<double> z(rank, 0.0);
      double variance_factor = 0, rss = 0;
      for (int c = 0; c < rank; ++c) {
        double value = c == position ? 1.0 : 0.0;
        for (int a = 0; a < c; ++a) value -= x[a + n * c] * z[a];
        z[c] = value / x[c + n * c];
        variance_factor += z[c] * z[c];
      }
      for (double value : residuals) rss += value * value;
      const double statistic = coefficients[position] /
        std::sqrt(rss / (n - rank) * variance_factor);
      p_values(j, k) = 2 * R::pt(std::abs(statistic), n - rank, false, false);
    }
  }
  return Rcpp::List::create(Rcpp::Named("slopes") = slopes,
                            Rcpp::Named("p_values") = p_values);
}
