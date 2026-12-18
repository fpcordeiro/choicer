// The identification check's kernels (R/mxlogit_ident.R). Its pooled bound on
// the units' covariance forms (`.forms_pool_add()` and `.forms_pool_grow()`):
// its sum of the forms' outer products, a square matrix in the number of
// spread parameters, is updated in place, since at a few thousand parameters
// each copy of it takes hundreds of megabytes. And its certificate of the
// location dependences that it pins (`.ident_certify()`), one pass over the
// rows.
#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#ifndef FCONE
#define FCONE
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <set>
#include <unordered_map>
#include <utility>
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

// ---------------------------------------------------------------------------
// The identification check's certificate of a location dependence
// (R/mxlogit_ident.R, `.ident_certify()`): whether the estimation data keep a
// combination of columns, up to per-alternative levels, row by row within the
// rounding of each row's own terms, and levels that they keep.

namespace {

// s + e = a + b exactly
inline void two_sum(double a, double b, double& s, double& e) {
  s = a + b;
  double bb = s - a;
  e = (a - (s - bb)) + (b - bb);
}

// A double-double, h + l: twice the doubles' digits, so that sums of large
// levels keep the small differences between them
struct DD {
  double h;
  double l;
};

inline DD dd_norm(double s, double e) {
  DD r;
  two_sum(s, e, r.h, r.l);
  return r;
}

inline DD dd_add(const DD& a, double b) {
  double s, e;
  two_sum(a.h, b, s, e);
  return dd_norm(s, e + a.l);
}

inline DD dd_add(const DD& a, const DD& b) {
  double s, e;
  two_sum(a.h, b.h, s, e);
  return dd_norm(s, e + (a.l + b.l));
}

// a's distance below b, rounded: negative where a is the smaller
inline double dd_diff(const DD& a, const DD& b) { return (a.h - b.h) + (a.l - b.l); }

// c times the difference z - y, added to r: the difference is exact as a
// double-double and each product of it with c (std::fma)
inline void add_term(DD& r, double c, double z, double y) {
  double dh, dl;
  two_sum(z, -y, dh, dl);
  double ph = c * dh;
  double pl = std::fma(c, dh, -ph) + c * dl;
  r = dd_add(dd_add(r, ph), pl);
}

struct Bound {
  double lo;
  double hi;
};

// One direction's reading of the rows, in one pass: its pairs of nodes'
// intervals, L_u - L_v in [lo, hi] for u <= v (the intersection of every
// row's), and for a refit of its coefficients the moments of its rows'
// combinations and terms' differences, centered within each pair (whose
// level difference is free; u == v: none, and a pair of fixed levels: the
// known difference, so not centered), each row weighted by its allowance's
// inverse square (`weight()`)
struct Reading {
  std::vector<double> fixed; // per node, where any level is held: its fixed level (node
                             // 0's, 0, and those held), NaN where free; kept by start()
  bool ok = true;    // no pair's intervals disjoint
  bool full = false; // more pairs than the cap: no verdict
  std::unordered_map<std::uint64_t, Bound> pairs;
  bool moments = false;
  int p = 0;
  std::unordered_map<std::uint64_t, std::size_t> at;
  std::vector<double> cls;  // per pair: weight, mean (double-double), its anchor's terms
                            // (its first row's, or a row's that outweighs the others), the
                            // terms' means less those (double-double: high parts, low
                            // parts)
  std::vector<double> S, b; // centered cross products: terms' (lower), terms' with the rows'
  double rss = 0.0;         // the rows' centered sum of squares
  double g2 = 0.0;          // the rows' allowances' sum of squares (all weighted)
  std::vector<double> dev;  // scratch, p
  // a fresh reading, with moments of p terms where `moments`
  void start(bool with, int np) {
    ok = true;
    full = false;
    pairs.clear();
    at.clear();
    cls.clear();
    moments = with;
    p = np;
    S.assign(with ? static_cast<std::size_t>(np) * np : 0, 0.0);
    b.assign(with ? np : 0, 0.0);
    dev.assign(np, 0.0);
    rss = 0.0;
    g2 = 0.0;
  }
};

// A row's weight in the moments: the inverse square of its allowance g, to
// a power of two (2^-2e for g in [2^e, 2^(e+1)), so that the weighting is
// exact, and the weight in [1 / g^2, 4 / g^2)), its exponent kept within
// 250 of 0's (g = 0 takes the largest, and a row of zeros has no terms to
// weigh). The rows then count by their breaks relative to their own
// allowances, as the reading does, not by their size: a pair whose terms
// are 2^-20 of another's is fitted as closely, relative to its terms, as the
// other
double weight(double g) {
  int e = g > 0.0 ? std::ilogb(g) : -250;
  if (e < -250) e = -250;
  if (e > 250) e = 250;
  return std::ldexp(1.0, -2 * e);
}

// A row's interval for its pair, L_u - L_v in [y - g, y + g] (y = r rounded,
// its terms' differences dzh + dzl, dzl NULL for 0), and its share of the
// moments, weighted (`weight()`); the moments are read on where the
// intervals have broken, as a refit needs every row. A pair's moments are
// taken about its anchor's values, kept whole (its first row's, or those of
// a row that outweighs the others), and its terms less the anchor's, and
// their means, are kept in double-double, so that neither a large level
// common to its rows nor rows far smaller than the anchor's (whose weights
// multiply what is lost of them) lose their own digits
void add_row(Reading& c, int u, int v, const DD& r, const double* dzh, const double* dzl,
             double g, std::uint64_t nv, double cap) {
  if (c.full) return;
  double y = r.h + r.l;
  double sg = 1.0;
  if (u > v) {
    std::swap(u, v);
    sg = -1.0;
  }
  const std::uint64_t key = static_cast<std::uint64_t>(u) * nv + static_cast<std::uint64_t>(v);
  if (c.ok) {
    double lo = sg * y - g, hi = sg * y + g;
    if (!(lo <= hi)) {
      c.ok = false;
    } else if (u == v) {
      if (lo > 0.0 || hi < 0.0) c.ok = false;
    } else {
      auto it = c.pairs.find(key);
      if (it == c.pairs.end()) {
        if (static_cast<double>(c.pairs.size()) >= cap) {
          c.full = true;
          return;
        }
        c.pairs.emplace(key, Bound{lo, hi});
      } else {
        if (lo > it->second.lo) it->second.lo = lo;
        if (hi < it->second.hi) it->second.hi = hi;
        if (it->second.lo > it->second.hi) c.ok = false;
      }
    }
  }
  if (!c.moments) return;
  const int p = c.p;
  const double om = weight(g);
  c.g2 += om * g * g;
  double* d = c.dev.data();
  // a pair of fixed levels has a known difference, which its rows are taken
  // less (in double-double, one level at a time: the levels can be far
  // larger than the rows' breaks, and their difference past the doubles'
  // range), as a node's rows with itself are taken less 0
  const bool known = u != v && static_cast<std::size_t>(v) < c.fixed.size() &&
                     !std::isnan(c.fixed[u]) && !std::isnan(c.fixed[v]);
  if (u == v || known) {
    double rr = sg * y;
    if (known) {
      DD q = dd_add(dd_add(DD{sg * r.h, sg * r.l}, -c.fixed[u]), c.fixed[v]);
      rr = q.h + q.l;
    }
    for (int t = 0; t < p; ++t) d[t] = sg * (dzh[t] + (dzl ? dzl[t] : 0.0));
    for (int t = 0; t < p; ++t) {
      c.b[t] += om * d[t] * rr;
      for (int s = 0; s <= t; ++s) c.S[t * p + s] += om * d[t] * d[s];
    }
    c.rss += om * rr * rr;
    return;
  }
  auto it = c.at.find(key);
  std::size_t k;
  if (it == c.at.end()) {
    if (static_cast<double>(c.at.size()) >= cap) {
      c.full = true;
      return;
    }
    k = c.at.size();
    c.at.emplace(key, k);
    c.cls.resize(c.cls.size() + 3 + 3 * static_cast<std::size_t>(p), 0.0);
  } else {
    k = it->second;
  }
  double* st = c.cls.data() + k * (3 + 3 * static_cast<std::size_t>(p));
  const double w0 = st[0];
  const double n = w0 + om;
  st[0] = n;
  DD rs{sg * r.h, sg * r.l};
  double* sh = st + 3;
  double* mh = st + 3 + p;
  double* ml = st + 3 + 2 * p;
  if (w0 == 0.0) {
    // the first row: the mean is its combination, whole, and the terms are
    // taken less its own (their means less them, its rounding's parts)
    st[1] = rs.h;
    st[2] = rs.l;
    for (int t = 0; t < p; ++t) {
      sh[t] = sg * dzh[t];
      mh[t] = dzl ? sg * dzl[t] : 0.0;
      ml[t] = 0.0;
    }
    return;
  }
  // Welford's updates, weighted, the means in double-double (n is the pair's
  // weight with this row's, om): the deviations from the old means, whose
  // co-moments grow by om w0 / n times their products, each a term less the
  // anchor's (exact as a double-double) less the term's mean, and the means
  // moved by om / n of them, whole
  DD mean{st[1], st[2]};
  double dr = dd_diff(rs, mean);
  const double a = om / n;
  double f = om * (w0 / n);
  for (int t = 0; t < p; ++t) {
    double s, e;
    two_sum(sg * dzh[t], -sh[t], s, e);
    DD dv = dd_add(dd_add(DD{s, e}, dzl ? sg * dzl[t] : 0.0), DD{-mh[t], -ml[t]});
    d[t] = dv.h + dv.l;
    double ph = dv.h * a;
    DD m = dd_add(DD{mh[t], ml[t]}, dd_norm(ph, std::fma(dv.h, a, -ph) + dv.l * a));
    mh[t] = m.h;
    ml[t] = m.l;
  }
  for (int t = 0; t < p; ++t) {
    c.b[t] += f * d[t] * dr;
    for (int s = 0; s <= t; ++s) c.S[t * p + s] += f * d[t] * d[s];
  }
  c.rss += f * dr * dr;
  if (a == 1.0) {
    // a row that outweighs the pair's others past the doubles' precision
    // (a row of zeros, whose allowance is 0, outweighs any other) takes the
    // means, whole, and is the anchor, as a first row is: the steps would
    // leave in them the old means' rounding (the low part of the lighter
    // rows' mean, as the deviations from it are rounded), which this row's
    // weight, and its peers', would multiply far past the rows' own sum of
    // squares
    st[1] = rs.h;
    st[2] = rs.l;
    for (int t = 0; t < p; ++t) {
      sh[t] = sg * dzh[t];
      mh[t] = dzl ? sg * dzl[t] : 0.0;
      ml[t] = 0.0;
    }
    return;
  }
  DD m2 = dd_add(mean, dr * a);
  st[1] = m2.h;
  st[2] = m2.l;
}

// The levels held (`c.fixed`, past node 0): each held node's pair with node
// 0 keeps L_0 - L_u at -fixed[u] alone, an interval of no width, which its
// rows' intervals must hold
void hold_levels(Reading& c, double cap) {
  if (c.full || !c.ok) return;
  for (std::size_t u = 1; u < c.fixed.size(); ++u) {
    if (std::isnan(c.fixed[u])) continue;
    const double z = -c.fixed[u];
    if (!std::isfinite(z)) {
      c.ok = false;
      return;
    }
    // the pair (0, u)
    const std::uint64_t key = static_cast<std::uint64_t>(u);
    auto it = c.pairs.find(key);
    if (it == c.pairs.end()) {
      if (static_cast<double>(c.pairs.size()) >= cap) {
        c.full = true;
        return;
      }
      c.pairs.emplace(key, Bound{z, z});
    } else if (z < it->second.lo || z > it->second.hi) {
      c.ok = false;
      return;
    } else {
      it->second.lo = z;
      it->second.hi = z;
    }
  }
}

// The difference constraints, sorted by pair, so that they and what is
// computed from them do not depend on the rows' order; with potentials (a
// level per node) from a spanning forest of the narrowest pairs
struct System {
  int n = 0;
  std::vector<int> u, v;
  std::vector<double> lo, hi;
  std::vector<DD> p;
};

System system_of(const Reading& c, int n_nodes, std::uint64_t nv) {
  System sy;
  sy.n = n_nodes;
  std::vector<std::pair<std::uint64_t, Bound>> kv(c.pairs.begin(), c.pairs.end());
  std::sort(kv.begin(), kv.end(),
            [](const std::pair<std::uint64_t, Bound>& a, const std::pair<std::uint64_t, Bound>& b) {
              return a.first < b.first;
            });
  for (const auto& e : kv) {
    sy.u.push_back(static_cast<int>(e.first / nv));
    sy.v.push_back(static_cast<int>(e.first % nv));
    sy.lo.push_back(e.second.lo);
    sy.hi.push_back(e.second.hi);
  }
  // Prim's spanning forest by the pairs' widths, from node 0, then from
  // each node not reached, in order; a node's potential is its parent's
  // plus the pair's middle, so that a tree pair's reduced costs are its
  // half width and a cycle's are its own rounding, not its nodes' levels
  const std::size_t P = sy.u.size();
  std::vector<int> head(n_nodes + 1, 0), adj(2 * P);
  for (std::size_t e = 0; e < P; ++e) {
    ++head[sy.u[e] + 1];
    ++head[sy.v[e] + 1];
  }
  for (int i = 0; i < n_nodes; ++i) head[i + 1] += head[i];
  {
    std::vector<int> fill(head.begin(), head.end() - 1);
    for (std::size_t e = 0; e < P; ++e) {
      adj[fill[sy.u[e]]++] = static_cast<int>(e);
      adj[fill[sy.v[e]]++] = static_cast<int>(e);
    }
  }
  sy.p.assign(n_nodes, DD{0.0, 0.0});
  std::vector<char> seen(n_nodes, 0);
  typedef std::pair<double, std::pair<int, int>> Item;  // width, (pair, node reached)
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
  auto push = [&](int x) {
    for (int k = head[x]; k < head[x + 1]; ++k) {
      int e = adj[k];
      int y = sy.u[e] == x ? sy.v[e] : sy.u[e];
      double w = sy.hi[e] - sy.lo[e];
      if (!seen[y] && std::isfinite(sy.lo[e]) && std::isfinite(sy.hi[e]) && std::isfinite(w)) {
        heap.push(Item(w, std::make_pair(e, y)));
      }
    }
  };
  for (int root = 0; root < n_nodes; ++root) {
    if (seen[root]) continue;
    seen[root] = 1;
    push(root);
    while (!heap.empty()) {
      Item it = heap.top();
      heap.pop();
      int e = it.second.first, y = it.second.second;
      if (seen[y]) continue;
      seen[y] = 1;
      double mid = 0.5 * sy.lo[e] + 0.5 * sy.hi[e];
      // L_u - L_v = mid
      sy.p[y] = y == sy.u[e] ? dd_add(sy.p[sy.v[e]], mid) : dd_add(sy.p[sy.u[e]], -mid);
      push(y);
    }
  }
  return sy;
}

// s (pf - pt) + w: the potentials' high parts first, which cancel where the
// nodes' levels are close, however large
inline DD reduced(double w, const DD& pf, const DD& pt, double s) {
  double a, e;
  two_sum(pf.h, -pt.h, a, e);
  e += pf.l - pt.l;
  return dd_add(dd_norm(s * a, s * e), w);
}

// The constraints as arcs, L_to <= L_from + w, with their reduced costs
// under the potentials s * p, by node (CSR)
struct Net {
  std::vector<int> head, to;
  std::vector<DD> rc;
};

struct Arc {
  int from;
  int to;
  double w;
};

// The system's arcs: reversed, those of the levels' negatives
std::vector<Arc> arcs_of(const System& sy, bool reversed) {
  std::vector<Arc> a;
  a.reserve(2 * sy.u.size());
  for (std::size_t e = 0; e < sy.u.size(); ++e) {
    int u = sy.u[e], v = sy.v[e];
    // L_u - L_v <= hi: v -> u; L_v - L_u <= -lo: u -> v
    if (reversed) {
      a.push_back(Arc{u, v, sy.hi[e]});
      a.push_back(Arc{v, u, -sy.lo[e]});
    } else {
      a.push_back(Arc{v, u, sy.hi[e]});
      a.push_back(Arc{u, v, -sy.lo[e]});
    }
  }
  return a;
}

Net net_of(const std::vector<Arc>& a, const System& sy, double s) {
  Net g;
  const int n = sy.n;
  g.head.assign(n + 1, 0);
  for (const Arc& x : a) if (std::isfinite(x.w)) ++g.head[x.from + 1];
  for (int i = 0; i < n; ++i) g.head[i + 1] += g.head[i];
  g.to.resize(g.head[n]);
  g.rc.resize(g.head[n]);
  std::vector<int> fill(g.head.begin(), g.head.end() - 1);
  for (const Arc& x : a) {
    if (!std::isfinite(x.w)) continue;
    int k = fill[x.from]++;
    g.to[k] = x.to;
    g.rc[k] = reduced(x.w, sy.p[x.from], sy.p[x.to], s);
  }
  return g;
}

// Whether the predecessors hold a cycle
bool has_cycle(const std::vector<int>& parent, std::vector<int>& mark) {
  const int n = static_cast<int>(parent.size());
  std::fill(mark.begin(), mark.end(), -1);
  for (int i = 0; i < n; ++i) {
    int j = i;
    while (j >= 0 && mark[j] < 0) {
      mark[j] = i;
      j = parent[j];
    }
    if (j >= 0 && mark[j] == i) return true;
  }
  return false;
}

// Shortest distances over the reduced costs (a queue of the nodes whose
// distances fell, in double-double): from 0 at every node (`all`), or from
// node 0 alone (`reached` marks the others that a path reaches). A distance
// falls only by more than 2^-100 of the distances compared, well above the
// sums' rounding, which the reduced costs keep to that of the arcs near it.
// A cycle among the predecessors, looked for after every n_nodes falls, has
// negative weight. 1 settled, 0 a negative cycle, -1 past `budget` arcs
// scanned (`spent` counts them).
int shortest(const Net& g, int n, bool all, double budget, double& spent, std::vector<DD>& d,
             std::vector<char>& reached) {
  d.assign(n, DD{0.0, 0.0});
  reached.assign(n, all ? 1 : 0);
  reached[0] = 1;
  std::vector<int> parent(n, -1), mark(n, -1), q(n + 1);
  std::vector<char> inq(n, 0);
  std::size_t qh = 0, qt = 0;
  const std::size_t qn = static_cast<std::size_t>(n) + 1;
  auto push = [&](int x) {
    if (inq[x]) return;
    inq[x] = 1;
    q[qt] = x;
    qt = (qt + 1) % qn;
  };
  if (all) {
    for (int i = 0; i < n; ++i) push(i);
  } else {
    push(0);
  }
  long falls = 0;
  while (qh != qt) {
    int a = q[qh];
    qh = (qh + 1) % qn;
    inq[a] = 0;
    for (int k = g.head[a]; k < g.head[a + 1]; ++k) {
      int b = g.to[k];
      DD c = dd_add(d[a], g.rc[k]);
      bool better = !reached[b];
      if (!better) {
        better = dd_diff(c, d[b]) < -0x1p-100 * (std::fabs(c.h) + std::fabs(d[b].h));
      }
      if (better) {
        d[b] = c;
        reached[b] = 1;
        parent[b] = a;
        push(b);
        if (++falls >= n) {
          falls = 0;
          if (has_cycle(parent, mark)) return 0;
        }
      }
    }
    spent += static_cast<double>(g.head[a + 1] - g.head[a]) + 1.0;
    if (spent > budget) return -1;
  }
  return has_cycle(parent, mark) ? 0 : 1;
}

// Whether the levels `L` (node 0's at 0) are within every pair's interval
bool holds(const Reading& c, std::uint64_t nv, const double* L) {
  for (const auto& kv : c.pairs) {
    int u = static_cast<int>(kv.first / nv);
    int v = static_cast<int>(kv.first % nv);
    double lu = u == 0 ? 0.0 : L[u];
    double lv = v == 0 ? 0.0 : L[v];
    double d = lu - lv;
    if (!(d >= kv.second.lo && d <= kv.second.hi)) return false;
  }
  return true;
}

// Levels that the constraints keep (they are feasible): each node at the
// middle of its range given node 0 at 0 (NaN where no pair links it to node
// 0), or at `zero` (its constant's move 0) for those whose ranges hold it,
// where they can all be there at once. False where the searches do not
// settle.
bool levels(const System& sy, const double* zero, double budget, double& spent, double* out) {
  const int n = sy.n;
  std::vector<Arc> fa = arcs_of(sy, false), ra = arcs_of(sy, true);
  std::vector<DD> df, dr;
  std::vector<char> rf, rr;
  // the range of L_u given L_0 = 0: [p_u - dr_u, p_u + df_u]
  auto ranges = [&](const std::vector<Arc>& f, const std::vector<Arc>& r) {
    if (shortest(net_of(f, sy, 1.0), n, false, budget, spent, df, rf) != 1) return -1;
    return shortest(net_of(r, sy, -1.0), n, false, budget, spent, dr, rr);
  };
  if (ranges(fa, ra) != 1) return false;
  auto middle = [&](int u) {
    DD m = dd_add(sy.p[u], 0.5 * dd_diff(df[u], dr[u]));
    return m.h + m.l;
  };
  std::vector<int> at;
  for (int u = 0; u < n; ++u) {
    if (rf[u] && rr[u]) {
      out[u] = middle(u);
      if (u > 0 && std::isfinite(zero[u])) {
        DD z = dd_add(DD{-sy.p[u].h, -sy.p[u].l}, zero[u]);
        if (dd_diff(z, df[u]) <= 0.0 && dd_diff(DD{-dr[u].h, -dr[u].l}, z) <= 0.0) at.push_back(u);
      }
    } else {
      out[u] = NA_REAL;
    }
  }
  out[0] = 0.0;
  if (at.empty()) return true;
  // all at `zero` at once: the links to node 0 that hold them there make
  // any cycle that they break pass through node 0
  for (int u : at) {
    fa.push_back(Arc{0, u, zero[u]});
    fa.push_back(Arc{u, 0, -zero[u]});
    ra.push_back(Arc{u, 0, zero[u]});
    ra.push_back(Arc{0, u, -zero[u]});
  }
  int f = shortest(net_of(fa, sy, 1.0), n, false, budget, spent, df, rf);
  if (f == 0) return true;
  if (f < 0 || shortest(net_of(ra, sy, -1.0), n, false, budget, spent, dr, rr) != 1) return false;
  for (int u = 1; u < n; ++u) out[u] = rf[u] && rr[u] ? middle(u) : NA_REAL;
  for (int u : at) out[u] = zero[u];
  return true;
}

// 1 where some levels keep every pair's interval, 0 where none do, -1 past
// the budget
int feasible(const System& sy, double budget, double& spent) {
  std::vector<DD> d;
  std::vector<char> reached;
  return shortest(net_of(arcs_of(sy, false), sy, 1.0), sy.n, true, budget, spent, d, reached);
}

// Where some levels are held (`c.fixed`), what ties the pairs' levels
// together: the moments are centered within each pair of nodes, as if each
// pair's level difference were free, but a node has one level across its
// pairs, and the held levels are known. What the pairs' means leave, with
// the free nodes' levels at their least squares, is a quadratic form in
// (1, the terms' steps), `H` ((p + 1)^2, its lower triangle row by row).
// The held nodes stand as node 0, their levels taken off their pairs' means
// (in double-double); each free node is then eliminated, the one with the
// fewest neighbours first (the lowest of equals), its pairs (weights n_i,
// means y_i, oriented from it) replaced by a pair of each two of its
// neighbours (weight n_i n_j / N, N their sum, mean y_i - y_j), and two
// pairs of the same nodes merge (their weights' sum, their weighted mean),
// leaving n_1 n_2 / (n_1 + n_2) times the square of their means' difference
// in `H`. The pairs are taken in their order, so that `H` does not depend
// on the rows' order or the hash's. False where the elimination would take
// more than `budget` steps.
bool tie_levels(const Reading& c, std::uint64_t nv, double budget, std::vector<double>& H) {
  const int p = c.p;
  const std::size_t q = static_cast<std::size_t>(p) + 1;
  H.assign(q * q, 0.0);
  const int n_nodes = static_cast<int>(c.fixed.size());
  struct Link {
    double n;
    std::vector<double> y;  // L_a - L_b, for a < b
  };
  std::unordered_map<std::uint64_t, Link> links;
  std::vector<std::set<int>> nb(n_nodes);
  std::set<std::pair<std::size_t, int>> order;  // the free nodes, by neighbours
  double steps = 0.0;
  auto key_of = [nv](int a, int b) {
    return static_cast<std::uint64_t>(a) * nv + static_cast<std::uint64_t>(b);
  };
  auto add_sq = [&](double w, const std::vector<double>& d) {
    for (std::size_t i = 0; i < q; ++i) {
      for (std::size_t j = 0; j <= i; ++j) H[i * q + j] += w * d[i] * d[j];
    }
  };
  // a free node's place in the order, once its neighbours number `before`
  auto touch = [&](int u, std::size_t before) {
    if (u == 0) return;
    if (before) order.erase({before, u});
    if (!nb[u].empty()) order.insert({nb[u].size(), u});
  };
  // a pair, L_a - L_b ~ y, of weight n
  auto link = [&](int a, int b, double n, std::vector<double> y) {
    steps += static_cast<double>(q * q);
    if (a == b) {
      add_sq(n, y);
      return;
    }
    if (a > b) {
      std::swap(a, b);
      for (double& t : y) t = -t;
    }
    auto it = links.find(key_of(a, b));
    if (it == links.end()) {
      const std::size_t da = nb[a].size(), db = nb[b].size();
      links.emplace(key_of(a, b), Link{n, std::move(y)});
      nb[a].insert(b);
      nb[b].insert(a);
      touch(a, da);
      touch(b, db);
      return;
    }
    Link& l = it->second;
    const double f = n / (l.n + n);
    std::vector<double> d(q);
    for (std::size_t t = 0; t < q; ++t) d[t] = y[t] - l.y[t];
    add_sq(l.n * f, d);
    for (std::size_t t = 0; t < q; ++t) l.y[t] += f * d[t];
    l.n += n;
  };
  std::vector<std::pair<std::uint64_t, std::size_t>> pr(c.at.begin(), c.at.end());
  std::sort(pr.begin(), pr.end());
  const std::size_t stride = 3 + 3 * static_cast<std::size_t>(p);
  for (const auto& kv : pr) {
    const int u = static_cast<int>(kv.first / nv), v = static_cast<int>(kv.first % nv);
    const double* st = c.cls.data() + kv.second * stride;
    DD m{st[1], st[2]};
    if (!std::isnan(c.fixed[u])) m = dd_add(m, -c.fixed[u]);
    if (!std::isnan(c.fixed[v])) m = dd_add(m, c.fixed[v]);
    std::vector<double> y(q);
    y[0] = m.h + m.l;
    for (int t = 0; t < p; ++t) y[t + 1] = st[3 + t] + (st[3 + p + t] + st[3 + 2 * p + t]);
    link(std::isnan(c.fixed[u]) ? u : 0, std::isnan(c.fixed[v]) ? v : 0, st[0], std::move(y));
  }
  while (!order.empty() && steps <= budget) {
    const int v = order.begin()->second;
    order.erase(order.begin());
    const std::vector<int> ws(nb[v].begin(), nb[v].end());
    const std::size_t d = ws.size();
    std::vector<double> ns(d);
    std::vector<std::vector<double>> ys(d);
    double N = 0.0;
    for (std::size_t i = 0; i < d; ++i) {
      const int w = ws[i];
      auto it = links.find(v < w ? key_of(v, w) : key_of(w, v));
      ns[i] = it->second.n;
      ys[i] = std::move(it->second.y);
      // oriented from v: L_v - L_w
      if (w < v) for (double& t : ys[i]) t = -t;
      links.erase(it);
      const std::size_t before = nb[w].size();
      nb[w].erase(v);
      touch(w, before);
      N += ns[i];
    }
    nb[v].clear();
    steps += static_cast<double>(d) * static_cast<double>(d) * static_cast<double>(q * q);
    if (steps > budget) break;
    for (std::size_t i = 0; i < d; ++i) {
      for (std::size_t j = i + 1; j < d; ++j) {
        std::vector<double> dy(q);
        for (std::size_t t = 0; t < q; ++t) dy[t] = ys[i][t] - ys[j][t];
        // L_wj - L_wi ~ y_i - y_j
        link(ws[j], ws[i], ns[i] * (ns[j] / N), std::move(dy));
      }
    }
  }
  return steps <= budget;
}

// A refit of the coefficients but `fix`'s, one Gauss-Newton step on the
// rows' centered moments, weighted by their allowances (`weight()`), with,
// where some levels are held, what the pairs' means leave of them
// (`tie_levels()`, within `budget` steps; past it, the moments alone): the
// least squares solution of S_FF delta = -b_F, by a Cholesky factor of S_FF
// scaled to a unit diagonal, its pivots the largest left and those below
// 1e-12 of the first dropped (their coordinates do not move). False where
// it cannot bring the rows' weighted sum of squares within four times their
// allowances' (no coefficients near these could pass), as the moments tell
// it to within their rounding, or moves no coefficient. The rows are read
// again on what it returns: it only proposes coefficients.
bool refit(const Reading& c, int fix, std::vector<double>& coef, std::uint64_t nv,
           double budget) {
  const int p = c.p;
  std::vector<double> Sm = c.S, bm = c.b;
  double rss0 = c.rss;
  if (!c.fixed.empty()) {
    std::vector<double> H;
    if (tie_levels(c, nv, budget, H)) {
      const std::size_t q = static_cast<std::size_t>(p) + 1;
      rss0 += H[0];
      for (int t = 0; t < p; ++t) {
        bm[t] += H[(t + 1) * q];
        for (int s = 0; s <= t; ++s) Sm[t * p + s] += H[(t + 1) * q + s + 1];
      }
    }
  }
  std::vector<int> F;
  for (int t = 0; t < p; ++t) if (t != fix && Sm[t * p + t] > 0.0) F.push_back(t);
  const int k = static_cast<int>(F.size());
  if (!k) return false;
  std::vector<double> sc(k), A(static_cast<std::size_t>(k) * k), y(k);
  for (int i = 0; i < k; ++i) sc[i] = std::sqrt(Sm[F[i] * p + F[i]]);
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j <= i; ++j) {
      int a = std::max(F[i], F[j]), b = std::min(F[i], F[j]);
      A[i * k + j] = A[j * k + i] = Sm[a * p + b] / (sc[i] * sc[j]);
    }
    y[i] = -bm[F[i]] / sc[i];
  }
  // pivoted Cholesky, in place on A's lower triangle; perm[j] the
  // coordinate of the j-th pivot
  std::vector<int> perm(k);
  for (int i = 0; i < k; ++i) perm[i] = i;
  int r = 0;
  double first = 0.0;
  for (; r < k; ++r) {
    int j = r;
    for (int i = r + 1; i < k; ++i) if (A[i * k + i] > A[j * k + j]) j = i;
    double piv = A[j * k + j];
    if (r == 0) first = piv;
    if (!(piv > 1e-12 * first)) break;
    if (j != r) {
      std::swap(perm[j], perm[r]);
      for (int i = 0; i < k; ++i) std::swap(A[j * k + i], A[r * k + i]);
      for (int i = 0; i < k; ++i) std::swap(A[i * k + j], A[i * k + r]);
    }
    double l = std::sqrt(A[r * k + r]);
    A[r * k + r] = l;
    for (int i = r + 1; i < k; ++i) A[i * k + r] /= l;
    for (int i = r + 1; i < k; ++i) {
      for (int j2 = r + 1; j2 <= i; ++j2) A[i * k + j2] -= A[i * k + r] * A[j2 * k + r];
      for (int j2 = r + 1; j2 <= i; ++j2) A[j2 * k + i] = A[i * k + j2];
    }
  }
  if (!r) return false;
  // L L' z = y, on the first r pivots
  std::vector<double> z(r);
  for (int i = 0; i < r; ++i) {
    double s = y[perm[i]];
    for (int j = 0; j < i; ++j) s -= A[i * k + j] * z[j];
    z[i] = s / A[i * k + i];
  }
  for (int i = r - 1; i >= 0; --i) {
    double s = z[i];
    for (int j = i + 1; j < r; ++j) s -= A[j * k + i] * z[j];
    z[i] = s / A[i * k + i];
  }
  std::vector<double> delta(p, 0.0);
  for (int i = 0; i < r; ++i) delta[F[perm[i]]] = z[i] / sc[perm[i]];
  // the rows' centered sum of squares at the refit
  double rss = rss0;
  for (int t = 0; t < p; ++t) {
    rss += 2.0 * delta[t] * bm[t];
    for (int s = 0; s < p; ++s) {
      int a = std::max(t, s), b = std::min(t, s);
      rss += delta[t] * Sm[a * p + b] * delta[s];
    }
  }
  // that sum comes from the moments, less what the refit explains: where
  // the refit brings it down by many orders, the difference keeps the
  // start's rounding (about its count of rows times eps of it), so a
  // prediction within 2^-20 of the start's sum of passing is not taken as
  // failing; the rows are read again on what it returns
  if (!(rss <= 4.0 * c.g2 + std::ldexp(rss0, -20))) return false;
  bool moved = false;
  for (int t = 0; t < p; ++t) {
    double v = coef[t] + delta[t];
    if (!std::isfinite(v)) return false;
    if (v != coef[t]) moved = true;
  }
  if (!moved) return false;
  for (int t = 0; t < p; ++t) coef[t] += delta[t];
  return true;
}

}  // namespace

//' Whether the estimation data keep location dependences, row by row
//'
//' For each direction, a combination of the design's columns (each term its
//' coefficient times its column over a power of two), every choice
//' situation's rows are compared with its row whose terms are smallest, the
//' first of equals (with an outside option, each row alone, the outside
//' option's level being 0): the difference of the two rows' combinations,
//' less the difference of their alternatives' levels, must be within `tol`
//' times the sum of the two rows' terms' magnitudes. The alternatives of
//' node 0 have their levels fixed at 0; the others' are free. Each pair of
//' nodes keeps the intersection of its rows' intervals, and some levels must
//' satisfy them all (shortest paths on the difference constraints), so that
//' no pair's allowance passes to another's through a link. The searches run
//' on costs reduced by potentials from a spanning forest of the narrowest
//' pairs, so that a cycle's rounding is that of its own pairs, however large
//' its nodes' levels, and a chain of alternatives settles in one sweep,
//' whatever its order.
//'
//' The coefficients come from a factor of the pooled rows, accurate to the
//' doubles' rounding of the largest, not of each: a small one can be off by
//' more than its terms' rounding. Where the rows break a direction, its
//' coefficients but `fix`'s are refitted (one step of least squares on the
//' rows' moments, centered within each pair of nodes, their terms taken less
//' those of the pair's anchor, its first row or a row that outweighs the
//' others past the doubles' precision, and their combinations summed in
//' double-double, each row weighted by the inverse square of its allowance,
//' to a power of two, so that a row counts by its break relative to its own
//' terms) and the rows read again, twice at most; the refit is skipped where
//' no coefficients near these could pass (the rows' weighted sum of squares
//' at the refit, as the moments give it, above four times their allowances'
//' and 2^-20 of the start's).
//'
//' Where the proposed levels `prop` do not hold, levels that do are
//' returned: each node's at the middle of its range, given node 0's, or at
//' `zero` for the nodes whose ranges hold it, where they all can be there at
//' once.
//'
//' A direction can hold some nodes' levels at `zero` (`hold`: the constants
//' that are other pins' pivots, at no move): each is fixed as node 0's is,
//' its pair with node 0 an interval of no width that the rows must keep, and
//' a refit takes the rows of a pair of fixed levels less their known
//' difference, not centered, and what the pairs' means leave with every
//' free node's level one across its pairs and the held ones known, so that
//' a hold reaches pairs that no row links directly (each situation's rows
//' are compared with its row whose terms are smallest, whichever
//' alternative has it).
//' @param X,W The design's matrices; `W` has a row per alternative where
//'   `w_by_alt`.
//' @param alt The rows' alternatives (from 1).
//' @param M The situations' rows.
//' @param dir,src,col,coef,unit The terms, grouped by direction (from 0):
//'   their matrix (0 for `X`, 1 for `W`), column (from 0), coefficient and
//'   power of two.
//' @param fix Per direction, its term (from 0) whose coefficient a refit
//'   keeps, -1 for no refit.
//' @param node Each alternative's node (0 for a fixed level).
//' @param n_nodes The number of nodes.
//' @param outside Whether the model has an outside option.
//' @param tol Each direction's allowed rounding, relative to the rows' terms.
//' @param prop,zero Matrices, a row per node and a column per direction: the
//'   proposed levels, and those at which a node's constant would not move.
//' @param hold A logical matrix of the same shape: the levels held at
//'   `zero` (node 0's row is moot).
//' @param budget The most arcs that the levels' searches scan, per
//'   direction.
//' @param cap The most pairs of nodes that a direction keeps: past it, no
//'   verdict.
//' @returns List: `status` (integer, per direction: 1 kept, 0 broken, NA
//'   not settled or past `cap`), `level` (a row per node and a column per
//'   direction: levels that the rows keep, all NA where `prop`'s do or none
//'   are found) and `coef` (the terms' coefficients, refitted where a
//'   direction was).
//' @noRd
// [[Rcpp::export(.ident_certify_pass, rng = false)]]
Rcpp::List ident_certify_pass(Rcpp::NumericMatrix X, Rcpp::NumericMatrix W, bool w_by_alt,
                              Rcpp::IntegerVector alt, SEXP M, Rcpp::IntegerVector dir,
                              Rcpp::IntegerVector src, Rcpp::IntegerVector col,
                              Rcpp::NumericVector coef, Rcpp::IntegerVector unit,
                              Rcpp::IntegerVector fix, Rcpp::IntegerVector node, int n_nodes,
                              bool outside, Rcpp::NumericVector tol, Rcpp::NumericMatrix prop,
                              Rcpp::NumericMatrix zero, Rcpp::LogicalMatrix hold, double budget,
                              double cap) {
  const int K = tol.size();
  const R_xlen_t n_terms = dir.size();
  if (src.size() != n_terms || col.size() != n_terms || coef.size() != n_terms ||
      unit.size() != n_terms) Rcpp::stop("the terms' vectors differ in length");
  if (fix.size() != K) Rcpp::stop("fix must have an element per direction");
  if (n_nodes < 1) Rcpp::stop("n_nodes must be positive");
  if (prop.nrow() != n_nodes || prop.ncol() != K || zero.nrow() != n_nodes || zero.ncol() != K ||
      hold.nrow() != n_nodes || hold.ncol() != K) {
    Rcpp::stop("prop, zero and hold must have a row per node and a column per direction");
  }
  // each direction's terms: [first[k], first[k + 1])
  std::vector<R_xlen_t> first(K + 1, n_terms);
  for (R_xlen_t t = n_terms - 1; t >= 0; --t) {
    if (dir[t] < 0 || dir[t] >= K) Rcpp::stop("a term's direction is out of range");
    if (t > 0 && dir[t] < dir[t - 1]) Rcpp::stop("the terms must be grouped by direction");
    first[dir[t]] = t;
  }
  for (int k = K - 1; k >= 0; --k) if (first[k] > first[k + 1]) first[k] = first[k + 1];
  for (int k = 0; k < K; ++k) {
    if (fix[k] < -1 || fix[k] >= first[k + 1] - first[k]) Rcpp::stop("a fixed term is out of range");
  }
  const R_xlen_t n = alt.size();
  const R_xlen_t n_alt = node.size();
  if (X.nrow() != n) Rcpp::stop("X and alt differ in rows");
  if (!w_by_alt && W.ncol() > 0 && W.nrow() != n) Rcpp::stop("W and alt differ in rows");
  for (R_xlen_t t = 0; t < n_terms; ++t) {
    int s = src[t];
    if (s != 0 && s != 1) Rcpp::stop("a term's matrix must be 0 or 1");
    if (col[t] < 0 || col[t] >= (s == 0 ? X.ncol() : W.ncol())) Rcpp::stop("a term's column is out of range");
  }
  for (R_xlen_t r = 0; r < n; ++r) {
    if (alt[r] < 1 || alt[r] > n_alt || (w_by_alt && alt[r] > W.nrow())) {
      Rcpp::stop("an alternative is out of range");
    }
  }
  for (R_xlen_t a = 0; a < n_alt; ++a) {
    if (node[a] < 0 || node[a] >= n_nodes) Rcpp::stop("a node is out of range");
  }
  const bool m_int = TYPEOF(M) == INTSXP;
  if (!m_int && TYPEOF(M) != REALSXP) Rcpp::stop("M must be numeric");
  const R_xlen_t N = Rf_xlength(M);
  {
    double tot = 0.0;
    for (R_xlen_t s = 0; s < N; ++s) {
      double msd = m_int ? static_cast<double>(INTEGER(M)[s]) : REAL(M)[s];
      if (!(msd >= 0) || msd > static_cast<double>(n) - tot) Rcpp::stop("M does not match the rows");
      tot += std::floor(msd);
    }
    if (tot != static_cast<double>(n)) Rcpp::stop("M does not match the rows");
  }
  const std::uint64_t nv = static_cast<std::uint64_t>(n_nodes);
  std::vector<double> cf(coef.begin(), coef.end());
  std::vector<Reading> rd(K);
  for (int k = 0; k < K; ++k) {
    bool any = false;
    for (int u = 1; u < n_nodes; ++u) if (hold(u, k) == TRUE) any = true;
    if (!any) continue;
    rd[k].fixed.assign(n_nodes, R_NaN);
    rd[k].fixed[0] = 0.0;
    for (int u = 1; u < n_nodes; ++u) if (hold(u, k) == TRUE) rd[k].fixed[u] = zero(u, k);
  }
  std::vector<char> active(K, 1);
  Rcpp::IntegerVector status(K, NA_INTEGER);
  std::vector<double> spent(K, 0.0);
  Rcpp::NumericMatrix level(n_nodes, K);
  std::fill(level.begin(), level.end(), NA_REAL);
  std::vector<double> out(n_nodes), zb, y, m, dz, dzl;
  const int max_pass = 3;
  for (int pass = 0; pass < max_pass; ++pass) {
    bool any = false;
    for (int k = 0; k < K; ++k) {
      if (!active[k]) continue;
      any = true;
      rd[k].start(fix[k] >= 0 && pass + 1 < max_pass, static_cast<int>(first[k + 1] - first[k]));
    }
    if (!any) break;
    // the rows, read once for every direction still open
    R_xlen_t start = 0;
    for (R_xlen_t s = 0; s < N; ++s) {
      const R_xlen_t ms = static_cast<R_xlen_t>(m_int ? INTEGER(M)[s] : REAL(M)[s]);
      if (ms == 0) continue;
      for (int k = 0; k < K; ++k) {
        Reading& c = rd[k];
        if (!active[k] || c.full || (!c.ok && !c.moments)) continue;
        const R_xlen_t t0 = first[k];
        const int np = static_cast<int>(first[k + 1] - t0);
        zb.assign(static_cast<std::size_t>(ms) * np, 0.0);
        y.assign(ms, 0.0);
        m.assign(ms, 0.0);
        dz.assign(np, 0.0);
        dzl.assign(np, 0.0);
        for (R_xlen_t i = 0; i < ms; ++i) {
          const R_xlen_t row = start + i;
          const int a = alt[row] - 1;
          double yy = 0.0, mm = 0.0;
          for (int t = 0; t < np; ++t) {
            const R_xlen_t tt = t0 + t;
            double x = src[tt] == 0 ? X(row, col[tt]) : (w_by_alt ? W(a, col[tt]) : W(row, col[tt]));
            double z = std::ldexp(x, -unit[tt]);
            zb[i * np + t] = z;
            double v = cf[tt] * z;
            yy += v;
            mm += std::fabs(v);
          }
          y[i] = yy;
          m[i] = mm;
        }
        if (outside) {
          for (R_xlen_t i = 0; i < ms; ++i) {
            if (!std::isfinite(y[i]) || !std::isfinite(m[i])) continue;
            DD r{0.0, 0.0};
            for (int t = 0; t < np; ++t) add_term(r, cf[t0 + t], zb[i * np + t], 0.0);
            add_row(c, node[alt[start + i] - 1], 0, r, &zb[i * np], nullptr, tol[k] * m[i], nv,
                    cap);
          }
        } else {
          R_xlen_t ref = 0;
          for (R_xlen_t i = 1; i < ms; ++i) if (m[i] < m[ref]) ref = i;
          const int b = node[alt[start + ref] - 1];
          for (R_xlen_t i = 0; i < ms; ++i) {
            if (i == ref) continue;
            double g = tol[k] * (m[i] + m[ref]);
            if (!std::isfinite(y[i] - y[ref]) || !std::isfinite(g)) continue;
            DD r{0.0, 0.0};
            for (int t = 0; t < np; ++t) {
              double zi = zb[i * np + t], zr = zb[ref * np + t];
              add_term(r, cf[t0 + t], zi, zr);
              two_sum(zi, -zr, dz[t], dzl[t]);
            }
            add_row(c, node[alt[start + i] - 1], b, r, dz.data(), dzl.data(), g, nv, cap);
          }
        }
      }
      start += ms;
    }
    for (int k = 0; k < K; ++k) {
      if (!active[k]) continue;
      Reading& c = rd[k];
      hold_levels(c, cap);
      int f;
      System sy;
      if (c.full) {
        f = -1;
      } else if (!c.ok) {
        f = 0;
      } else {
        sy = system_of(c, n_nodes, nv);
        f = feasible(sy, budget, spent[k]);
      }
      if (f == 0 && c.moments) {
        std::vector<double> ck(cf.begin() + first[k], cf.begin() + first[k + 1]);
        if (refit(c, fix[k], ck, nv, budget)) {
          std::copy(ck.begin(), ck.end(), cf.begin() + first[k]);
          continue;
        }
      }
      active[k] = 0;
      status[k] = f < 0 ? NA_INTEGER : f;
      if (f == 1 && !holds(c, nv, &prop(0, k)) &&
          levels(sy, &zero(0, k), budget, spent[k], out.data())) {
        std::copy(out.begin(), out.end(), &level(0, k));
      }
      c.start(false, 0);
      c.pairs.rehash(0);
      c.at.rehash(0);
    }
  }
  return Rcpp::List::create(Rcpp::Named("status") = status, Rcpp::Named("level") = level,
                            Rcpp::Named("coef") = Rcpp::NumericVector(cf.begin(), cf.end()));
}
