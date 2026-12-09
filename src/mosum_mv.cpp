// Helper functions for the multivariate MOSUM procedure (mosum.mv) and the
// multivariate multiscale MOSUM procedure with localised pruning
// (multiscale.localPrune.mv).
//
// Throughout, the data is stored as a (p x n) matrix, i.e. each column
// contains the p-dimensional observation at one time point.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include "exhaust_bic.h"
using namespace Rcpp;

// Moving sums of each row of x (p x n) over windows of length G, aligned to
// the left: column j (0-based) contains sum_{t=j}^{j+G-1} x(, t);
// the last G-1 columns are NA.
// [[Rcpp::export]]
NumericMatrix rolling_sum_mv(const NumericMatrix &x, unsigned G) {
  const unsigned p = x.nrow();
  const unsigned n = x.ncol();

  NumericMatrix res(p, n);
  std::fill(res.begin(), res.end(), NA_REAL);
  if (G > n || G == 0) return res;

  for (unsigned i = 0; i < p; ++i) {
    double sum = 0.0;
    for (unsigned k = 0; k < G; ++k) sum += x(i, k);
    res(i, 0) = sum;
    for (unsigned j = 1; j <= n - G; ++j) {
      sum += x(i, j + G - 1) - x(i, j - 1);
      res(i, j) = sum;
    }
  }
  return res;
}

// Moving sample covariance matrices over windows of length G.
// Element k (0-based) of the returned list is the (p x p) sample covariance
// (with denominator G - 1) of the observations x(, k-G+1), ..., x(, k),
// i.e. the window ending at time k; the first G-1 elements are NA matrices.
// rolling_sums must be rolling_sum_mv(x, G).
// [[Rcpp::export]]
List rolling_cov_mv(const NumericMatrix &x, unsigned G,
                    const NumericMatrix &rolling_sums) {
  const unsigned p = x.nrow();
  const unsigned n = x.ncol();

  List rolling_covs(n);
  NumericMatrix sum_sq(p, p); // sum of x x^T over the current window

  for (unsigned k = 0; k < n; ++k) {
    if (k + 1 < G) {
      // window not yet complete
      NumericMatrix na_mat(p, p);
      std::fill(na_mat.begin(), na_mat.end(), NA_REAL);
      rolling_covs[k] = na_mat;
      continue;
    }

    if (k + 1 == G) {
      // first complete window
      std::fill(sum_sq.begin(), sum_sq.end(), 0.0);
      for (unsigned i = 0; i <= k; ++i) {
        for (unsigned r = 0; r < p; ++r) {
          const double xr = x(r, i);
          for (unsigned c = 0; c < p; ++c) sum_sq(r, c) += xr * x(c, i);
        }
      }
    } else {
      // rolling update: remove oldest, add newest observation
      const unsigned k_old = k - G;
      for (unsigned r = 0; r < p; ++r) {
        const double xr_old = x(r, k_old);
        const double xr_new = x(r, k);
        for (unsigned c = 0; c < p; ++c) {
          sum_sq(r, c) += xr_new * x(c, k) - xr_old * x(c, k_old);
        }
      }
    }

    const unsigned start = k + 1 - G;
    NumericMatrix cov(p, p);
    for (unsigned r = 0; r < p; ++r) {
      const double sr = rolling_sums(r, start);
      for (unsigned c = 0; c < p; ++c) {
        cov(r, c) = (sum_sq(r, c) - sr * rolling_sums(c, start) / G) / (G - 1.0);
      }
    }
    rolling_covs[k] = cov;
  }
  return rolling_covs;
}

// Quadratic forms X(, i)^T A_i^{-1} X(, i), i = 1, ..., ncol(X), where A_i is
// the i-th element of A_list; computed via Cholesky decomposition of A_i.
// time_offset is only used for reporting the (1-based) time index in error
// messages.
// [[Rcpp::export]]
NumericVector quadform_mv(List A_list, const NumericMatrix &X, int time_offset = 0) {
  const int n = X.ncol();
  const int d = X.nrow();
  if (A_list.size() != n) stop("Length of A_list does not match ncol(X)");

  NumericVector out(n);
  std::vector<double> L(d * d);
  std::vector<double> z(d);

  for (int i = 0; i < n; ++i) {
    NumericMatrix A = A_list[i];
    if (A.nrow() != d || A.ncol() != d) {
      stop("Dimension mismatch of covariance matrix at time %d", i + 1 + time_offset);
    }

    // Cholesky decomposition A = L L^T (L lower triangular, column-major)
    bool pd = true;
    for (int k = 0; k < d && pd; ++k) {
      double s = A(k, k);
      for (int j = 0; j < k; ++j) s -= L[k + j * d] * L[k + j * d];
      if (!(s > 0.0)) { pd = false; break; }
      const double lkk = std::sqrt(s);
      L[k + k * d] = lkk;
      for (int r = k + 1; r < d; ++r) {
        double t = A(r, k);
        for (int j = 0; j < k; ++j) t -= L[r + j * d] * L[k + j * d];
        L[r + k * d] = t / lkk;
      }
    }
    if (!pd) {
      stop("Local covariance estimate is not positive definite at time %d; "
           "consider larger bandwidths or var.est.method = 'mosum.diagonal'",
           i + 1 + time_offset);
    }

    // forward substitution L z = x, quadratic form = ||z||^2
    double q = 0.0;
    for (int r = 0; r < d; ++r) {
      double s = X(r, i);
      for (int j = 0; j < r; ++j) s -= L[r + j * d] * z[j];
      z[r] = s / L[r + r * d];
      q += z[r] * z[r];
    }
    out[i] = q;
  }
  return out;
}

// Partial sums between consecutive (sorted) cut points in cand, which are
// given as 0-based "end" indices, i.e. segment i covers the columns
// cand[i], ..., cand[i+1]-1 of x (time points cand[i]+1, ..., cand[i+1]).
// Returns a list with
//   table:  ((m-1) x 3) matrix with columns k_i + 1 | k_{i+1} | sum ||x_t||^2
//   vector: (p x (m-1)) matrix whose i-th column is sum x_t over segment i
// [[Rcpp::export]]
List extract_sub_mv(const IntegerVector &cand, const NumericMatrix &x) {
  const int m = cand.size();
  const int p = x.nrow();

  NumericMatrix table(m - 1, 3);
  NumericMatrix vec(p, m - 1);

  for (int i = 0; i < m - 1; ++i) {
    const int start = cand[i];
    const int end = cand[i + 1];
    double sum_sq = 0.0;
    for (int j = start; j < end; ++j) {
      for (int k = 0; k < p; ++k) {
        const double v = x(k, j);
        sum_sq += v * v;
        vec(k, i) += v;
      }
    }
    table(i, 0) = start + 1;
    table(i, 1) = end;
    table(i, 2) = sum_sq;
  }
  return List::create(_["table"] = table, _["vector"] = vec);
}

// Local cost (residual sum of squares) of the combination icomb, using the
// partial sums from extract_sub_mv.
double get_local_costs_mv(unsigned icomb,
                          const NumericMatrix &sub_sums1,
                          const NumericMatrix &sub_sums2) {
  const unsigned m = sub_sums1.nrow() - 1;
  const unsigned p = sub_sums2.nrow();

  double res = 0.0;
  double sumA = 0.0; // sum of ||x_t||^2
  double sumC = 0.0; // segment length
  std::vector<double> sumB(p, 0.0); // sum of x_t

  for (unsigned j = 0; j <= m; ++j) {
    sumA += sub_sums1(j, 2);
    for (unsigned i = 0; i < p; ++i) sumB[i] += sub_sums2(i, j);
    sumC += sub_sums1(j, 1) - sub_sums1(j, 0) + 1.0;

    if (j == m || comb_contains_cpt(icomb, j)) {
      double inner = 0.0;
      for (unsigned i = 0; i < p; ++i) inner += sumB[i] * sumB[i];
      res += sumA - inner / sumC;
      sumA = 0.0;
      sumC = 0.0;
      std::fill(sumB.begin(), sumB.end(), 0.0);
    }
  }
  return res;
}

// Multivariate version of exhaust_sc (Algorithm II, local change point search
// with Schwarz criterion); sub_sums1 and sub_sums2 are the table and vector
// output of extract_sub_mv. See exhaust_sc for the remaining input and the
// output.
// [[Rcpp::export]]
List exhaust_sc_mv(const IntegerVector &cand,
                   const NumericMatrix &sub_sums1,
                   const NumericMatrix &sub_sums2,
                   double strength,
                   bool log_penalty,
                   unsigned n,
                   unsigned auc,
                   double min_cost) {
  double min_cost_local = 0.0;
  const unsigned p = sub_sums2.nrow();
  for (int j = 0; j < sub_sums1.nrow(); ++j) {
    double inner = 0.0;
    for (unsigned i = 0; i < p; ++i) inner += sub_sums2(i, j) * sub_sums2(i, j);
    min_cost_local += sub_sums1(j, 2) - inner / (sub_sums1(j, 1) - sub_sums1(j, 0) + 1.0);
  }
  return exhaust_sc_impl(cand,
                         [&sub_sums1, &sub_sums2](unsigned icomb) {
                           return get_local_costs_mv(icomb, sub_sums1, sub_sums2);
                         },
                         min_cost_local, strength, log_penalty, n, auc,
                         min_cost);
}
