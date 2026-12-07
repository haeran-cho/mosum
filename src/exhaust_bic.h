#ifndef __MOSUM_EXHAUST_BIC_H
#define __MOSUM_EXHAUST_BIC_H

#include <Rcpp.h>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;

// Bit-manipulation helpers (defined in exhaust_bic.cpp)
unsigned get_comb_ind(const std::vector<bool> &active);
unsigned start_bit_permutations(unsigned l);
unsigned next_bit_permutation(unsigned v);
bool is_child(unsigned i_child, unsigned i_parent);
unsigned numberOfSetBits(uint32_t i);
bool comb_contains_cpt(unsigned comb, unsigned k_ind);
int setBitNumber(int n);

// Core of Algorithm II (local change point search with SC), shared by the
// univariate (exhaust_sc) and multivariate (exhaust_sc_mv) versions, which
// differ only in how the local cost of a combination of candidates is computed.
//
// local_cost(icomb) must return the (local) residual sum of squares of the
// combination with integer representation icomb, and min_cost_local the local
// cost when all candidates in cand are included (icomb = 2^m - 1).
// See exhaust_sc in exhaust_bic.cpp for the description of the remaining
// input and of the output.
template <typename CostFun>
List exhaust_sc_impl(const IntegerVector &cand,
                     CostFun local_cost,
                     double min_cost_local,
                     double strength,
                     bool log_penalty,
                     unsigned n,
                     unsigned auc,
                     double min_cost) {
  const unsigned m = cand.length();
  const unsigned M = (1 << m);
  const double n_half = (double)n / 2.0;

  const double sc_penalty = (log_penalty ?
                               std::pow(std::log((double)n), strength) :
                               std::pow((double)n, strength));

  const double INF = std::numeric_limits<double>::infinity();

  std::vector<bool> flag(M, true);
  NumericVector sc_vals(M, INF);
  NumericVector cost_vals(M, INF); // local costs
  IntegerVector num_cpts(M, NA_INTEGER);
  std::vector<int> final(0);
  int m_star = m;

  // M-1 [=1...1] represents ALL changes
  // 0 [=0...0] represents NO change
  cost_vals[M-1] = min_cost_local;
  sc_vals[M-1] = n_half * log(min_cost / double(n)) + auc*sc_penalty;
  num_cpts[M-1] = m;

  // iterate over all combination lengths
  int l = m;
  while (l > 0) {

    // iterate over all combinations of length l
    // step 1: pruning: inherit FALSE flags in next generation
    unsigned i_parent = start_bit_permutations(l);
    int count = 0;
    while (i_parent<M) {
      if (!flag[i_parent]) {
        for (unsigned i_child_help=0; i_child_help<m; ++i_child_help) {
          const unsigned i_child = i_parent^(1 << i_child_help);
          if(flag[i_child]){
            if (is_child(i_child, i_parent)) flag[i_child] = false;
          }
        }
      } else{
        count += 1;
        final.push_back(i_parent);
        if(m_star > l) m_star = l;
      }
      i_parent = next_bit_permutation(i_parent);
    }
    if(count == 0) break;

    // iterate over all combinations of length l
    // step 2: Compute SCs and update flags
    i_parent = start_bit_permutations(l);
    while (i_parent < M) {
      if(flag[i_parent]){
        for (unsigned i_child_help=0; i_child_help<m; ++i_child_help) {
          const unsigned i_child = i_parent^(1 << i_child_help);
          if (is_child(i_child, i_parent) && flag[i_child]) {

            // step 2.1: compute SC
            if (cost_vals[i_child]==INF) {
              cost_vals[i_child] = local_cost(i_child);
              const double child_cost = min_cost - min_cost_local +
                cost_vals[i_child];
              num_cpts[i_child] = l-1;
              const double child_auc = auc - m + num_cpts[i_child];
              sc_vals[i_child] = n_half * std::log(child_cost / double(n)) +
                child_auc*sc_penalty;
            }

            // step 2.2: pruning
            if (sc_vals[i_parent] < sc_vals[i_child]) flag[i_child] = false;
          }
        }
      }
      i_parent = next_bit_permutation(i_parent);
    }
    l -= 1;
  }

  if((cost_vals[0]!=INF) && flag[0]) {
    final.push_back(0);
    m_star = 0;
  }

  // index of final combination (minimize sc, if several)
  unsigned final_ind_star = 0;
  double min_sc = INF;
  unsigned left, right, j, jj;
  for (unsigned i = 0; i < final.size(); i++) {
    j = final[i];
    if ((num_cpts[j] >= m_star) && (num_cpts[j] <= m_star + 2)){
      if(sc_vals[j] < min_sc){
        min_sc = sc_vals[j];
        final_ind_star = j;
      }
      if(num_cpts[j] >= 1){
        left = setBitNumber(j);
        if(num_cpts[j] >= 2){
          right = j^(j & (j - 1));
        } else{
          right = left;
        }
        jj = j - left;
        if (cost_vals[jj]==INF) {
          cost_vals[jj] = local_cost(jj);
          const double child_cost = min_cost - min_cost_local + cost_vals[jj];
          num_cpts[jj] = num_cpts[j] - 1;
          const double child_auc = auc - m + num_cpts[jj];
          sc_vals[jj] = n_half * std::log(child_cost / double(n)) + child_auc*sc_penalty;
        }
        if(sc_vals[jj] < min_sc){
          min_sc = sc_vals[jj];
          final_ind_star = jj;
        }
        if(num_cpts[j] >= 2){
          jj = j - right;
          if (cost_vals[jj]==INF) {
            cost_vals[jj] = local_cost(jj);
            const double child_cost = min_cost - min_cost_local + cost_vals[jj];
            num_cpts[jj] = num_cpts[j] - 1;
            const double child_auc = auc - m + num_cpts[jj];
            sc_vals[jj] = n_half * std::log(child_cost / double(n)) + child_auc*sc_penalty;
          }
          if(sc_vals[jj] < min_sc){
            min_sc = sc_vals[jj];
            final_ind_star = jj;
          }
          jj = j - left - right;
          if (cost_vals[jj]==INF) {
            cost_vals[jj] = local_cost(jj);
            const double child_cost = min_cost - min_cost_local + cost_vals[jj];
            num_cpts[jj] = num_cpts[j] - 2;
            const double child_auc = auc - m + num_cpts[jj];
            sc_vals[jj] = n_half * std::log(child_cost / double(n)) + child_auc*sc_penalty;
          }
          if(sc_vals[jj] < min_sc){
            min_sc = sc_vals[jj];
            final_ind_star = jj;
          }
        }
      }
    }
  }

  // get estimated changepoints, according to final combination
  IntegerVector est_cpts(numberOfSetBits(final_ind_star));
  unsigned est_cpts_ind = 0;
  for (unsigned j=0; j<m; ++j) {
    if (comb_contains_cpt(final_ind_star, j)) {
      est_cpts[est_cpts_ind] = cand[j];
      ++est_cpts_ind;
    }
  }

  NumericMatrix sc(M, 2);
  sc(_,0) = cost_vals;
  sc(_,1) = sc_vals;

  List res;
  res["sc"] = sc;
  res["est_cpts"] = est_cpts;
  res["final"] = final_ind_star;
  res["num_cpts"] = num_cpts;
  res["finals"] = final;

  return res;
}

#endif
