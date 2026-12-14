#include <Rcpp.h>
#include <vector>
#include <algorithm>

/* Permutation test for neighbourhood enrichment of pairs of groups (labels).
 *
 * from, to    : 0-based vertex indices of neighbour pairs (edges), each edge once
 * labels      : 0-based group code of each vertex
 * n_groups    : number of groups
 * num_sim     : number of label permutations
 * block_start : 0-based start of each block of vertices (e.g. assays, FOVs),
 *               plus length(labels) at the end; vertices are ordered by block
 *
 * Edges are undirected: each is counted once for its unordered pair of
 * groups, once for the observed labels and once per permutation, summed over
 * all blocks. Labels are shuffled only within each block, so every block keeps
 * its own group composition. Only running totals are kept, never the permuted
 * labels themselves. Labels are shuffled in place with a Fisher-Yates shuffle
 * driven by R's RNG, so set.seed() makes results reproducible.
 *
 * Returns symmetric n_groups x n_groups matrices (rows and columns: groups):
 *   obs       observed number of neighbour pairs
 *   sim_mean  mean number of neighbour pairs over permutations
 *   n_ge      number of permutations with at least as many pairs as observed
 *   n_le      number of permutations with at most as many pairs as observed
 * Ties count on both sides, as in the permutation p-values
 * (1 + n_ge) / (1 + num_sim) and (1 + n_le) / (1 + num_sim).
 */
// [[Rcpp::export]]
Rcpp::List neighbourhood_enrichment_perm(const Rcpp::IntegerVector& from,
                                         const Rcpp::IntegerVector& to,
                                         const Rcpp::IntegerVector& labels,
                                         int n_groups, int num_sim,
                                         const Rcpp::IntegerVector& block_start) {
  const R_xlen_t n_pairs = from.size();
  const int n = labels.size();
  if (to.size() != n_pairs)
    Rcpp::stop("'from' and 'to' should have the same length");
  if (n_groups < 1)
    Rcpp::stop("'n_groups' should be positive");
  if (num_sim < 1)
    Rcpp::stop("'num_sim' should be positive");
  const int n_blocks = block_start.size() - 1;
  if (n_blocks < 1 || block_start[0] != 0 || block_start[n_blocks] != n)
    Rcpp::stop("'block_start' should start with 0 and end with length(labels)");
  for (int b = 0; b < n_blocks; b++) {
    if (block_start[b + 1] < block_start[b])
      Rcpp::stop("'block_start' should be non-decreasing");
  }

  const int* f = from.begin();
  const int* t = to.begin();
  for (R_xlen_t e = 0; e < n_pairs; e++) {
    if (f[e] < 0 || f[e] >= n || t[e] < 0 || t[e] >= n)
      Rcpp::stop("neighbour indices should be between 0 and length(labels) - 1");
  }
  std::vector<int> lab(labels.begin(), labels.end());
  for (int i = 0; i < n; i++) {
    if (lab[i] < 0 || lab[i] >= n_groups) // also catches NA (INT_MIN)
      Rcpp::stop("labels should be between 0 and n_groups - 1");
  }

  const size_t n_cells = (size_t) n_groups * n_groups;
  std::vector<R_xlen_t> count(n_cells);
  std::vector<double> obs(n_cells), sim_sum(n_cells, 0.0),
      n_ge(n_cells, 0.0), n_le(n_cells, 0.0);

  // unordered pairs of groups, (a, b) with a <= b at a + n_groups * b
  auto count_pairs = [&]() {
    std::fill(count.begin(), count.end(), 0);
    for (R_xlen_t e = 0; e < n_pairs; e++) {
      const int a = lab[f[e]], b = lab[t[e]];
      count[std::min(a, b) + (size_t) n_groups * std::max(a, b)]++;
    }
  };

  // observed
  count_pairs();
  for (size_t k = 0; k < n_cells; k++) obs[k] = (double) count[k];

  // permutations, labels shuffled within each block
  for (int s = 0; s < num_sim; s++) {
    for (int b = 0; b < n_blocks; b++) {
      const int start = block_start[b];
      for (int i = block_start[b + 1] - 1; i > start; i--) {
        int j = start + (int) (R::unif_rand() * (i - start + 1));
        std::swap(lab[i], lab[j]);
      }
    }
    count_pairs();
    for (size_t k = 0; k < n_cells; k++) {
      const double c = (double) count[k];
      sim_sum[k] += c;
      if (c >= obs[k]) n_ge[k]++;
      if (c <= obs[k]) n_le[k]++;
    }
    if (s % 10 == 0) Rcpp::checkUserInterrupt();
  }

  Rcpp::NumericMatrix obs_m(n_groups, n_groups), mean_m(n_groups, n_groups),
      ge_m(n_groups, n_groups), le_m(n_groups, n_groups);
  for (int r = 0; r < n_groups; r++) {
    for (int c = 0; c < n_groups; c++) {
      const size_t m = r + (size_t) n_groups * c;
      const size_t k = std::min(r, c) + (size_t) n_groups * std::max(r, c);
      obs_m[m] = obs[k];
      mean_m[m] = sim_sum[k] / num_sim;
      ge_m[m] = n_ge[k];
      le_m[m] = n_le[k];
    }
  }
  return Rcpp::List::create(Rcpp::Named("obs") = obs_m,
                            Rcpp::Named("sim_mean") = mean_m,
                            Rcpp::Named("n_ge") = ge_m,
                            Rcpp::Named("n_le") = le_m);
}
