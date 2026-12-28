#include <Rcpp.h>
using namespace Rcpp;

// N3 double-edge-swap kernel.
// The proposal selects two distinct directed edges uniformly.  Swapping
// u->v and x->y to u->y and x->v preserves the global domain-mixing matrix
// exactly iff domain(u) == domain(x) OR domain(v) == domain(y).
// [[Rcpp::export]]
List n3_swap_cpp(IntegerMatrix edges, IntegerVector domain,
                 int n_vertices, int attempts) {
  RNGScope scope;
  IntegerMatrix work = clone(edges);
  const int m = work.nrow();
  if (work.ncol() != 2 || m < 2) stop("edges must be an m x 2 matrix");
  if (domain.size() != n_vertices) stop("domain length mismatch");

  std::vector<unsigned char> adj(static_cast<size_t>(n_vertices) * n_vertices, 0);
  auto pos = [n_vertices](int u, int v) {
    return static_cast<size_t>(u) * n_vertices + v;
  };
  for (int e = 0; e < m; ++e) {
    const int u = work(e, 0) - 1;
    const int v = work(e, 1) - 1;
    if (u < 0 || u >= n_vertices || v < 0 || v >= n_vertices || u == v)
      stop("invalid input edge");
    if (adj[pos(u, v)]) stop("duplicate input edge");
    adj[pos(u, v)] = 1;
  }

  int eligible = 0;
  int accepted = 0;
  int accepted_same_source_domain = 0;
  int accepted_same_target_domain = 0;
  int accepted_both = 0;

  for (int a = 0; a < attempts; ++a) {
    int i = static_cast<int>(R::runif(0.0, static_cast<double>(m)));
    int j = static_cast<int>(R::runif(0.0, static_cast<double>(m - 1)));
    if (j >= i) ++j;

    const int u = work(i, 0) - 1;
    const int v = work(i, 1) - 1;
    const int x = work(j, 0) - 1;
    const int y = work(j, 1) - 1;
    const bool same_source_domain = domain[u] == domain[x];
    const bool same_target_domain = domain[v] == domain[y];
    if (!(same_source_domain || same_target_domain)) continue;
    ++eligible;

    // These cases are no-ops or cannot create two distinct edges.
    if (u == x || v == y) continue;
    if (u == y || x == v) continue;             // self-loop
    if (adj[pos(u, y)] || adj[pos(x, v)]) continue; // parallel edge

    adj[pos(u, v)] = 0;
    adj[pos(x, y)] = 0;
    adj[pos(u, y)] = 1;
    adj[pos(x, v)] = 1;
    work(i, 1) = y + 1;
    work(j, 1) = v + 1;
    ++accepted;
    if (same_source_domain) ++accepted_same_source_domain;
    if (same_target_domain) ++accepted_same_target_domain;
    if (same_source_domain && same_target_domain) ++accepted_both;
  }

  return List::create(
    _["edges"] = work,
    _["attempted"] = attempts,
    _["eligible"] = eligible,
    _["accepted"] = accepted,
    _["accepted_same_source_domain"] = accepted_same_source_domain,
    _["accepted_same_target_domain"] = accepted_same_target_domain,
    _["accepted_both"] = accepted_both
  );
}
