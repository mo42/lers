#pragma once

// Internal: exact maximum area of an axis-parallel rectangle crossing a
// vertical line, for one pair of cells of the window problem (free aspect
// ratio; docs/FREE_ASPECT_DESIGN.md).
//
// The rectangle spans the heights (lo, hi). Its widest extent is
// [L, R] with L = sup lambda and R = inf rho over (lo, hi), where lambda /
// rho are the nearest boundary left / right of the line. With lo in one
// cell and hi in another (both profiles linear on each cell),
//
//   R = min(rl(lo), N, rh(hi)),   L = max(ll(lo), M, lh(hi)),
//
// where N / M collect everything strictly between (point values, whole
// cells, and the cells' values at the inner ends). The area
// (hi - lo) * (R - L) is, on each face of the arrangement of the lines where
// two of these terms are equal (and the cell boundaries), a product of two
// affine forms of (lo, hi). Such a product has no strict local maximum in
// the interior of a face (its Hessian is indefinite, or semidefinite with a
// maximizing line that meets the boundary), so the maximum lies on a line of
// the arrangement. On each piece of a line between two crossings the area is
// a quadratic; it is fitted from three exact evaluations and maximized.
// Every candidate is evaluated directly, so rounding in the fit only affects
// which point is chosen, never the reported area.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace lers::detail {

/// c + k * t, with t a local coordinate (offset from a cell's lower end).
struct Aff {
  double c = 0.0;
  double k = 0.0;
  double at(double t) const { return k == 0.0 ? c : c + k * t; }
};

/// lo = olo + u, u in [0, ulen]; hi = ohi + v, v in [0, vlen]. With `same`
/// (both in one cell: olo == ohi, ulen == vlen) also u <= v.
struct CellPair {
  double olo = 0.0, ulen = 0.0, ohi = 0.0, vlen = 0.0;
  Aff rl, rh, ll, lh;
  double N = std::numeric_limits<double>::infinity();
  double M = -std::numeric_limits<double>::infinity();
  bool same = false;
};

struct AreaCandidate {
  double area = -std::numeric_limits<double>::infinity();
  double lo = 0.0, hi = 0.0, left = 0.0, right = 0.0;
};

class CellPairSolver {
public:
  explicit CellPairSolver(const CellPair& p) : p_(p) {}

  /// Value (height times width, negative where empty) at (u, v).
  double value(double u, double v, double* left = nullptr,
               double* right = nullptr) const {
    const double h = (p_.ohi - p_.olo) + (v - u);
    const double r = std::min({p_.rl.at(u), p_.N, p_.rh.at(v)});
    const double l = std::max({p_.ll.at(u), p_.M, p_.lh.at(v)});
    if (left)
      *left = l;
    if (right)
      *right = r;
    return h * (r - l);
  }

  AreaCandidate solve() {
    lines_ = 0;
    // Cell boundaries.
    add(1, 0, 0);
    add(1, 0, p_.ulen);
    add(0, 1, 0);
    add(0, 1, p_.vlen);
    if (p_.same)
      add(1, -1, 0);
    // Switches of the min and of the max.
    add_switches(p_.rl, p_.N, p_.rh);
    add_switches(p_.ll, p_.M, p_.lh);
    for (std::size_t i = 0; i < lines_; ++i)
      search_line(i);
    return best_;
  }

private:
  struct L2 { // a u + b v = c
    double a, b, c;
  };

  void add(double a, double b, double c) {
    if ((a != 0.0 || b != 0.0) && std::isfinite(c))
      line_[lines_++] = {a, b, c};
  }
  void add_switches(const Aff& f, double mid, const Aff& g) {
    if (std::isfinite(mid)) {
      if (f.k != 0.0)
        add(f.k, 0, mid - f.c);
      if (g.k != 0.0)
        add(0, g.k, mid - g.c);
    }
    add(f.k, -g.k, g.c - f.c);
  }

  /// Is (u, v) = P + t D inside the region for t in [t0, t1]? Clips.
  bool clip(double px, double py, double dx, double dy, double& t0,
            double& t1) const {
    const double tol = 1e-12 * std::max({p_.ulen, p_.vlen, 1e-300});
    auto half = [&](double a, double b, double c) { // a u + b v <= c
      const double k = a * dx + b * dy;
      const double r = c - (a * px + b * py);
      if (k == 0.0)
        return r >= -tol;
      const double t = r / k;
      if (k > 0.0)
        t1 = std::min(t1, t);
      else
        t0 = std::max(t0, t);
      return t0 <= t1;
    };
    return half(-1, 0, 0) && half(1, 0, p_.ulen) && half(0, -1, 0) &&
           half(0, 1, p_.vlen) && (!p_.same || half(1, -1, 0));
  }

  void consider(double u, double v) {
    u = std::clamp(u, 0.0, p_.ulen);
    v = std::clamp(v, 0.0, p_.vlen);
    if (p_.same && u > v)
      return;
    double l = 0.0, r = 0.0;
    const double a = value(u, v, &l, &r);
    const double h = (p_.ohi + v) - (p_.olo + u);
    if (a > best_.area && h > 0.0 && r > l)
      best_ = {a, p_.olo + u, p_.ohi + v, l, r};
  }

  void search_line(std::size_t i) {
    const L2& L = line_[i];
    double px = 0.0, py = 0.0;
    if (std::abs(L.a) >= std::abs(L.b))
      px = L.c / L.a;
    else
      py = L.c / L.b;
    const double dx = L.b, dy = -L.a;
    double t0 = -std::numeric_limits<double>::infinity();
    double t1 = std::numeric_limits<double>::infinity();
    if (!clip(px, py, dx, dy, t0, t1) || !std::isfinite(t0) ||
        !std::isfinite(t1))
      return;
    std::array<double, 16> ts{};
    std::size_t m = 0;
    ts[m++] = t0;
    ts[m++] = t1;
    for (std::size_t j = 0; j < lines_; ++j) {
      if (j == i)
        continue;
      const L2& K = line_[j];
      const double den = K.a * dx + K.b * dy;
      if (den == 0.0)
        continue;
      const double t = (K.c - K.a * px - K.b * py) / den;
      if (t > t0 && t < t1)
        ts[m++] = t;
    }
    for (std::size_t k = 1; k < m; ++k) // insertion sort, m <= 12
      for (std::size_t q = k; q > 0 && ts[q - 1] > ts[q]; --q)
        std::swap(ts[q - 1], ts[q]);
    auto f = [&](double t) { return value(px + t * dx, py + t * dy); };
    for (std::size_t k = 0; k < m; ++k)
      consider(px + ts[k] * dx, py + ts[k] * dy);
    for (std::size_t k = 0; k + 1 < m; ++k) {
      const double a = ts[k], b = ts[k + 1];
      if (!(b > a))
        continue;
      const double h = (b - a) / 2.0;
      const double c = a + h;
      const double f0 = f(a), f1 = f(c), f2 = f(b);
      const double d2 = f0 - 2.0 * f1 + f2;
      if (d2 < 0.0) {
        const double x = std::clamp(-h * (f2 - f0) / (2.0 * d2), -h, h);
        consider(px + (c + x) * dx, py + (c + x) * dy);
      }
    }
  }

  CellPair p_;
  std::array<L2, 12> line_{};
  std::size_t lines_ = 0;
  AreaCandidate best_;
};

/// Exact maximum of (hi - lo) * (R - L) over one cell pair.
inline AreaCandidate max_area(const CellPair& p) {
  return CellPairSolver(p).solve();
}

} // namespace lers::detail
