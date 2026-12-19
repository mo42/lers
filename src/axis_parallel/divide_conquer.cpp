// Divide and conquer over vertical slabs for the largest axis-parallel square
// in a polygon with holes. Design, correctness and complexity:
// docs/DC_DESIGN.md. Summary:
//
//   solve(slab [a, b], edges meeting the open slab, vertices strictly inside)
//     - Spanning edges (covering [a, b]) do not cross; they cut the slab into
//       bands. A band without vertices is a quadrilateral: solved directly
//       and dropped. Kept spanning edges remember which side was dropped
//       ("dead"), so children never see a merged ghost band.
//     - Split at the median x of the vertices, recurse on both halves.
//     - Merge: squares crossing the split line x = m. Per band and per chord
//       (c0, c1) of the line inside the polygon, with lambda / rho the nearest
//       boundary left / right of the line (or the walls), a square of side s
//       exists iff some window (y0, y0 + s) in the chord has
//         inf rho - sup lambda >= s.
//       The largest such s is found exactly by a two-pointer walk over the
//       window's cells, O(T) per chord (docs/DC_DESIGN.md section 10);
//       bisection over an O(k) decision is the fallback.
//
// Ordered variant (DcOptions::ordered, docs/DC_DESIGN.md section 9): two
// global ranks of the edges, consistent with "below" and "left of", are
// computed once. Every slab receives its edges in both orders (filtering
// keeps them), so spanning edges, bands, split-line events and profile
// breakpoints come out sorted without sorting, and profiles are painted
// nearest-first with a union-find over the breakpoints.

#include "axis_parallel/divide_conquer.hpp"
#include "axis_parallel/area_cells.hpp"
#include "axis_parallel/laminar_pairs.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <iterator>
#include <limits>
#include <optional>
#include <random>
#include <set>
#include <vector>

#include "lers/geometry/containment.hpp"
#include "lers/geometry/predicates.hpp"

namespace lers::detail {
namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
/// Free aspect, step chords: the walk hands a chord with T cells to the
/// laminar pairs algorithm after kStepBudget * T * log2(T) record steps
/// (ski rental: about the fallback's own cost, measured at ~100 record
/// steps per cell and log level), and only chords with at least
/// kStepMinCells cells are considered (below, the walk is cheap anyway).
#ifndef LERS_STEP_BUDGET
#define LERS_STEP_BUDGET 16
#endif
constexpr std::size_t kStepBudget = LERS_STEP_BUDGET;
constexpr std::size_t kStepMinCells = 64;
constexpr std::uint8_t kDeadAbove = 1;
constexpr std::uint8_t kDeadBelow = 2;

struct Edge {
  Vec2 a, b;   ///< ring direction: interior on the left
  Vec2 lo, hi; ///< endpoints ordered by x (then y)
  std::uint32_t vlo = 0, vhi = 0; ///< vertex ids of lo and hi
  bool vertical = false;
  /// The interior lies above the edge (it points in +x direction).
  bool interior_above() const { return b.x > a.x; }
};

/// y on the (non-vertical) edge at x.
double y_at(const Edge& e, double x) {
  if (x == e.lo.x)
    return e.lo.y;
  if (x == e.hi.x)
    return e.hi.y;
  return e.lo.y + (x - e.lo.x) * ((e.hi.y - e.lo.y) / (e.hi.x - e.lo.x));
}

/// An edge in a subproblem with its dead sides.
struct Ref {
  std::uint32_t id;
  std::uint8_t dead;
};

/// x = x0 + (y - y0) * k.
struct Line {
  double y0 = 0.0;
  double x0 = 0.0;
  double k = 0.0;
  double at(double y) const { return k == 0.0 ? x0 : x0 + (y - y0) * k; }
};

/// Nearest boundary on one side of a vertical line, as a function of y:
/// linear on (ys[t], ys[t + 1]) and with point values pt[t] at ys[t] (the
/// extreme over everything touching that height, e.g. horizontal edges).
/// Outside [ys.front(), ys.back()] and where nothing is hit: the wall.
struct Profile {
  std::vector<double> ys;
  std::vector<Line> f;
  std::vector<double> pt;
  double wall = 0.0;
};

struct Piece {
  Vec2 p, q; ///< p.y <= q.y
  bool horizontal() const { return p.y == q.y; }
  double x_at(double y) const {
    return p.x + (y - p.y) * ((q.x - p.x) / (q.y - p.y));
  }
  Line line() const { return {p.y, p.x, (q.x - p.x) / (q.y - p.y)}; }
};

/// Profile of the edges `ids` clipped to the half slab [x0, x1] seen from
/// the line at x1 (left = true, maximum x) or at x0 (minimum x).
/// O(k log k): sweep over y with the active pieces ordered by x (they do not
/// cross, so the order is the same at every height).
Profile build_profile(const std::vector<Edge>& edges,
                      const std::vector<std::uint32_t>& ids, double x0,
                      double x1, bool left) {
  const double line_x = left ? x1 : x0;
  Profile pr;
  pr.wall = left ? x0 : x1;
  std::vector<Piece> pcs;
  for (std::uint32_t id : ids) {
    const Edge& e = edges[id];
    if (e.vertical) {
      // On the split line it delimits chords; at the wall it is not in the
      // open slab.
      if (e.lo.x > x0 && e.lo.x < x1 && e.lo.x != line_x)
        pcs.push_back({e.lo, e.hi});
      continue;
    }
    const double lo = std::max(e.lo.x, x0);
    const double hi = std::min(e.hi.x, x1);
    if (!(lo < hi))
      continue;
    Vec2 p{lo, y_at(e, lo)};
    Vec2 q{hi, y_at(e, hi)};
    if (p.y > q.y)
      std::swap(p, q);
    pcs.push_back({p, q});
  }
  for (const Piece& pc : pcs) {
    pr.ys.push_back(pc.p.y);
    pr.ys.push_back(pc.q.y);
  }
  std::sort(pr.ys.begin(), pr.ys.end());
  pr.ys.erase(std::unique(pr.ys.begin(), pr.ys.end()), pr.ys.end());

  std::vector<std::uint32_t> by_start(pcs.size());
  for (std::uint32_t i = 0; i < pcs.size(); ++i)
    by_start[i] = i;
  std::sort(by_start.begin(), by_start.end(),
            [&](std::uint32_t i, std::uint32_t j) {
              return pcs[i].p.y < pcs[j].p.y;
            });
  std::vector<std::uint32_t> by_end;
  for (std::uint32_t i = 0; i < pcs.size(); ++i)
    if (!pcs[i].horizontal())
      by_end.push_back(i);
  std::sort(by_end.begin(), by_end.end(), [&](std::uint32_t i, std::uint32_t j) {
    return pcs[i].q.y < pcs[j].q.y;
  });

  double sweep_y = 0.0;
  auto cmp = [&](std::uint32_t i, std::uint32_t j) {
    const double xi = pcs[i].x_at(sweep_y);
    const double xj = pcs[j].x_at(sweep_y);
    if (xi != xj)
      return xi < xj;
    return i < j;
  };
  std::set<std::uint32_t, decltype(cmp)> active(cmp);
  std::vector<decltype(active)::iterator> where(pcs.size());
  std::vector<std::uint32_t> starting;
  std::size_t si = 0;
  std::size_t ei = 0;
  for (std::size_t t = 0; t < pr.ys.size(); ++t) {
    const double y = pr.ys[t];
    double pt = pr.wall;
    auto take = [&](double x) {
      if (left ? x > pt : x < pt)
        pt = x;
    };
    while (ei < by_end.size() && pcs[by_end[ei]].q.y == y) {
      const std::uint32_t i = by_end[ei++];
      take(pcs[i].q.x);
      active.erase(where[i]);
    }
    while (si < by_start.size() && pcs[by_start[si]].p.y == y) {
      const std::uint32_t i = by_start[si++];
      const Piece& pc = pcs[i];
      if (pc.horizontal()) {
        take(left ? std::max(pc.p.x, pc.q.x) : std::min(pc.p.x, pc.q.x));
      } else {
        take(pc.p.x);
        starting.push_back(i);
      }
    }
    if (t > 0)
      take(pr.f.back().at(y));
    if (t + 1 < pr.ys.size()) {
      sweep_y = y + (pr.ys[t + 1] - y) / 2.0;
      for (std::uint32_t i : starting)
        where[i] = active.insert(i).first;
      starting.clear();
      Line l{0.0, pr.wall, 0.0};
      if (!active.empty())
        l = pcs[left ? *active.rbegin() : *active.begin()].line();
      pr.f.push_back(l);
      take(l.at(y));
    }
    pr.pt.push_back(pt);
  }
  return pr;
}

/// Ranks of the edges in a total order that is consistent with "below" at
/// every common x (with `swap`: x and y exchanged, so "left of" at every
/// common y). Non-crossing segments admit such an order. A sweep over x
/// records every pair that becomes adjacent in the sweep structure (on
/// insertion and deletion); these pairs generate the relation, since two
/// segments overlapping in x are joined by a chain of adjacent ones at any
/// common x. A topological sort gives the ranks. Insertions at an x come
/// before deletions, so segments meeting only at one x are related too.
/// O(n log n). Edges left over by a cycle (impossible without crossings)
/// are ranked last and counted.
std::vector<std::uint32_t> edge_ranks(const std::vector<Edge>& edges, bool swap,
                                      std::size_t& cycles) {
  struct Seg {
    Vec2 lo, hi;
    bool vertical;
  };
  const std::size_t n = edges.size();
  std::vector<Seg> sg(n);
  for (std::size_t i = 0; i < n; ++i) {
    Vec2 p = edges[i].a;
    Vec2 q = edges[i].b;
    if (swap) {
      p = Vec2(p.y, p.x);
      q = Vec2(q.y, q.x);
    }
    if (q.x < p.x || (q.x == p.x && q.y < p.y))
      std::swap(p, q);
    sg[i] = {p, q, p.x == q.x};
  }
  struct Event {
    double x;
    int type; // 0 insert, 1 delete
    std::uint32_t id;
    bool operator<(const Event& o) const {
      return x != o.x ? x < o.x : type < o.type;
    }
  };
  std::vector<Event> events;
  events.reserve(2 * n);
  for (std::uint32_t i = 0; i < n; ++i) {
    events.push_back({sg[i].lo.x, 0, i});
    events.push_back({sg[i].hi.x, 1, i});
  }
  std::sort(events.begin(), events.end());

  // +1: p above t at p.x, -1 below, 0 on it.
  auto side = [&](const Seg& t, Vec2 p) {
    if (t.vertical)
      return p.y > t.hi.y ? 1 : (p.y < t.lo.y ? -1 : 0);
    return orientation_sign(t.lo, t.hi, p);
  };
  // Is s (being inserted, at its left end) below the active t?
  auto below = [&](std::uint32_t si, std::uint32_t ti) {
    const Seg& s = sg[si];
    const Seg& t = sg[ti];
    int r = 0;
    if (s.vertical) {
      if (t.vertical) {
        r = s.lo.y >= t.hi.y ? 1 : (s.hi.y <= t.lo.y ? -1 : 0);
      } else {
        const int lo = side(t, s.lo);
        const int hi = side(t, s.hi);
        r = (lo >= 0 && hi > 0) ? 1 : ((hi <= 0 && lo < 0) ? -1 : 0);
      }
    } else if (t.vertical) {
      r = side(t, s.lo);
      if (r == 0)
        r = s.lo.y == t.hi.y ? 1 : -1;
    } else {
      r = side(t, s.lo);
      if (r == 0) // starts on t: the direction decides
        r = orientation_sign(t.lo, t.hi, s.hi);
    }
    if (r == 0)
      r = si < ti ? -1 : 1;
    return r < 0;
  };
  std::uint32_t cur = 0;
  auto cmp = [&](std::uint32_t p, std::uint32_t q) {
    if (p == q)
      return false;
    if (p == cur)
      return below(p, q);
    if (q == cur)
      return !below(q, p);
    return p < q; // not reached: insertion compares the new key only
  };
  std::set<std::uint32_t, decltype(cmp)> active(cmp);
  std::vector<decltype(active)::iterator> where(n);
  std::vector<std::vector<std::uint32_t>> above(n);
  std::vector<std::uint32_t> indeg(n, 0);
  auto relate = [&](std::uint32_t lo, std::uint32_t hi) {
    above[lo].push_back(hi);
    ++indeg[hi];
  };
  for (const Event& ev : events) {
    if (ev.type == 0) {
      cur = ev.id;
      const auto it = active.insert(ev.id).first;
      where[ev.id] = it;
      if (it != active.begin())
        relate(*std::prev(it), ev.id);
      if (const auto nx = std::next(it); nx != active.end())
        relate(ev.id, *nx);
    } else {
      const auto it = where[ev.id];
      const auto nx = std::next(it);
      if (it != active.begin() && nx != active.end())
        relate(*std::prev(it), *nx);
      active.erase(it);
    }
  }
  std::vector<std::uint32_t> rank(n, 0);
  std::vector<std::uint32_t> ready;
  for (std::uint32_t i = 0; i < n; ++i)
    if (indeg[i] == 0)
      ready.push_back(i);
  std::uint32_t next = 0;
  std::vector<char> done(n, 0);
  while (!ready.empty()) {
    const std::uint32_t i = ready.back();
    ready.pop_back();
    rank[i] = next++;
    done[i] = 1;
    for (std::uint32_t j : above[i])
      if (--indeg[j] == 0)
        ready.push_back(j);
  }
  for (std::uint32_t i = 0; i < n; ++i)
    if (!done[i]) {
      rank[i] = next++;
      ++cycles;
    }
  return rank;
}

/// Per-edge and per-vertex scratch indices for build_profile_ordered.
struct ProfileScratch {
  std::vector<std::uint32_t> at_x0, at_x1; ///< breakpoint of the piece end
  std::vector<std::uint32_t> at_vertex;
  std::vector<std::uint32_t> next; ///< union-find: next unpainted interval
};

/// build_profile without sorting. `ids_y` / `ids_x`: the band's edges by the
/// y and x ranks, `verts_y`: the band's vertices by y. Breakpoints are the
/// piece ends: on the wall x0 and on the line x1 (edges crossing it, sorted
/// by the y rank) and vertices strictly inside (sorted by y); a 3-way merge
/// sorts them. Pieces are then painted nearest first (x rank), each
/// covering the intervals of its y-range not yet covered. O(k alpha(k)).
Profile build_profile_ordered(const std::vector<Edge>& edges,
                              const std::vector<Vec2>& vertices,
                              const std::vector<std::uint32_t>& ids_y,
                              const std::vector<std::uint32_t>& ids_x,
                              const std::vector<std::uint32_t>& verts_y,
                              double x0, double x1, bool left,
                              ProfileScratch& sc, std::size_t& fallbacks) {
  Profile pr;
  pr.wall = left ? x0 : x1;
  struct Item {
    double y;
    std::uint32_t id;
  };
  std::vector<Item> lists[3]; // on x0, on x1, vertices inside
  for (std::uint32_t id : ids_y) {
    const Edge& e = edges[id];
    if (e.vertical)
      continue;
    const double lo = std::max(e.lo.x, x0);
    const double hi = std::min(e.hi.x, x1);
    if (!(lo < hi))
      continue;
    if (e.lo.x <= x0)
      lists[0].push_back({y_at(e, x0), id});
    if (e.hi.x >= x1)
      lists[1].push_back({y_at(e, x1), id});
  }
  for (std::uint32_t v : verts_y)
    if (vertices[v].x > x0 && vertices[v].x < x1)
      lists[2].push_back({vertices[v].y, v});
  const auto by_y = [](const Item& p, const Item& q) { return p.y < q.y; };
  for (auto& l : lists)
    if (!std::is_sorted(l.begin(), l.end(), by_y)) {
      std::sort(l.begin(), l.end(), by_y);
      ++fallbacks;
    }
  std::vector<std::uint32_t>* index[3] = {&sc.at_x0, &sc.at_x1, &sc.at_vertex};
  std::size_t head[3] = {0, 0, 0};
  while (true) {
    int pick = -1;
    for (int l = 0; l < 3; ++l)
      if (head[l] < lists[l].size() &&
          (pick < 0 || lists[l][head[l]].y < lists[pick][head[pick]].y))
        pick = l;
    if (pick < 0)
      break;
    const Item& it = lists[pick][head[pick]++];
    if (pr.ys.empty() || pr.ys.back() != it.y)
      pr.ys.push_back(it.y);
    (*index[pick])[it.id] = static_cast<std::uint32_t>(pr.ys.size() - 1);
  }
  const std::size_t T = pr.ys.size();
  if (T == 0)
    return pr;

  const Line wall{0.0, pr.wall, 0.0};
  pr.f.assign(T - 1, wall);
  pr.pt.assign(T, pr.wall);
  auto take = [&](std::size_t t, double x) {
    if (left ? x > pr.pt[t] : x < pr.pt[t])
      pr.pt[t] = x;
  };
  sc.next.resize(T);
  for (std::uint32_t t = 0; t < T; ++t)
    sc.next[t] = t;
  auto find = [&](std::uint32_t t) {
    std::uint32_t r = t;
    while (sc.next[r] != r)
      r = sc.next[r];
    while (sc.next[t] != r) {
      const std::uint32_t up = sc.next[t];
      sc.next[t] = r;
      t = up;
    }
    return r;
  };
  auto paint = [&](std::uint32_t id) {
    const Edge& e = edges[id];
    Vec2 p, q;
    std::uint32_t ip, iq;
    if (e.vertical) {
      if (!(e.lo.x > x0 && e.lo.x < x1))
        return;
      p = e.lo;
      q = e.hi;
      ip = sc.at_vertex[e.vlo];
      iq = sc.at_vertex[e.vhi];
    } else {
      const double lo = std::max(e.lo.x, x0);
      const double hi = std::min(e.hi.x, x1);
      if (!(lo < hi))
        return;
      p = Vec2(lo, y_at(e, lo));
      q = Vec2(hi, y_at(e, hi));
      ip = e.lo.x <= x0 ? sc.at_x0[id] : sc.at_vertex[e.vlo];
      iq = e.hi.x >= x1 ? sc.at_x1[id] : sc.at_vertex[e.vhi];
      if (p.y > q.y) {
        std::swap(p, q);
        std::swap(ip, iq);
      }
    }
    if (p.y == q.y) {
      take(ip, left ? std::max(p.x, q.x) : std::min(p.x, q.x));
      return;
    }
    take(ip, p.x);
    take(iq, q.x);
    const Line l = Piece{p, q}.line();
    for (std::uint32_t t = find(ip); t < iq; t = find(t)) {
      pr.f[t] = l;
      sc.next[t] = t + 1;
    }
  };
  // Nearest first: the line is at x1 (left: largest x first) or at x0.
  if (left)
    for (auto it = ids_x.rbegin(); it != ids_x.rend(); ++it)
      paint(*it);
  else
    for (std::uint32_t id : ids_x)
      paint(id);
  for (std::size_t t = 0; t < T; ++t) {
    if (t > 0)
      take(t, pr.f[t - 1].at(pr.ys[t]));
    if (t + 1 < T)
      take(t, pr.f[t].at(pr.ys[t]));
  }
  return pr;
}

bool same_profile(const Profile& p, const Profile& q) {
  if (p.ys != q.ys || p.pt != q.pt || p.wall != q.wall ||
      p.f.size() != q.f.size())
    return false;
  for (std::size_t t = 0; t < p.f.size(); ++t)
    if (p.f[t].at(p.ys[t]) != q.f[t].at(q.ys[t]) ||
        p.f[t].at(p.ys[t + 1]) != q.f[t].at(q.ys[t + 1]))
      return false;
  return true;
}

/// Linear function of the window position y0: alpha + beta * y0.
struct Affine {
  double alpha;
  double beta;
  double at(double y) const { return beta == 0.0 ? alpha : alpha + beta * y; }
};

Affine shifted(const Line& l, double shift) { // y0 -> l(y0 + shift)
  if (l.k == 0.0)
    return {l.x0, 0.0};
  return {l.x0 + (shift - l.y0) * l.k, l.k};
}

/// The window problem on one chord: both profiles restricted to [c0, c1] on
/// common breakpoints Y[0] = c0 < ... < Y[T] = c1.
class Window {
public:
  /// `fl` / `fr`: index of the first breakpoint of L / R above c0. O(T).
  Window(const Profile& L, const Profile& R, double c0, double c1,
         std::size_t fl, std::size_t fr)
      : c0_(c0), c1_(c1) {
    auto end_of = [&](const Profile& p, std::size_t first) {
      while (first < p.ys.size() && p.ys[first] < c1)
        ++first;
      return static_cast<std::ptrdiff_t>(first);
    };
    const auto at = [](const Profile& p, std::size_t i) {
      return p.ys.begin() + static_cast<std::ptrdiff_t>(i);
    };
    Y_.push_back(c0);
    std::merge(at(L, fl), L.ys.begin() + end_of(L, fl), at(R, fr),
               R.ys.begin() + end_of(R, fr), std::back_inserter(Y_));
    Y_.push_back(c1);
    Y_.erase(std::unique(Y_.begin(), Y_.end()), Y_.end());
    T_ = Y_.size() - 1;
    slice(L, FL_, PL_, true, fl);
    slice(R, FR_, PR_, false, fr);
    AL_.resize(2 * T_ + 1);
    AR_.resize(2 * T_ + 1);
    for (std::size_t t = 0; t <= T_; ++t) {
      AL_[2 * t] = PL_[t];
      AR_[2 * t] = PR_[t];
      if (t < T_) {
        AL_[2 * t + 1] = std::max(FL_[t].at(Y_[t]), FL_[t].at(Y_[t + 1]));
        AR_[2 * t + 1] = std::min(FR_[t].at(Y_[t]), FR_[t].at(Y_[t + 1]));
      }
    }
  }

  /// Is there a window (y0, y0 + s) within the chord with
  /// inf rho - sup lambda >= s? Sets y0 and sup lambda there. O(T).
  ///
  /// The window position y0 runs from c0 to c1 - s. Its combinatorics change
  /// at "start events" (y0 = Y[p]) and "end events" (y0 + s = Y[q]). Which
  /// pieces the window touches is tracked by counting passed events, never
  /// by comparing rounded positions: between events the window starts in
  /// piece i = p - 1 and ends in piece j = q - 1.
  bool decide(double s, double& y0_out, double& left_out) {
    const double lo = c0_;
    const double hi = c1_ - s;
    try_width_ = -kInf;
    if (!(lo <= hi))
      return false;
    std::size_t p = 1; // next start event Y[p], 1 <= p < T
    std::size_t q = 1; // next end event Y[q] - s, 1 <= q < T
    while (q < T_ && Y_[q] - s <= lo)
      ++q;
    pushed_ = 0;
    dl_.clear();
    dr_.clear();
    double u = lo;
    while (true) {
      const double a = p < T_ ? Y_[p] : kInf;
      const double b = q < T_ ? Y_[q] - s : kInf;
      const double v = std::min({a, b, hi});
      if (evaluate(s, std::max(u, lo), std::max(v, u), p - 1, q - 1, y0_out,
                   left_out))
        return true;
      if (v >= hi)
        return false;
      while (p < T_ && Y_[p] <= v)
        ++p;
      while (q < T_ && Y_[q] - s <= v)
        ++q;
      u = v;
    }
  }

  /// Maximise the window width for y0 in [u, v] while the window starts in
  /// piece i and ends in piece j (i <= j). Values at u and v are the limits
  /// from inside, which contain at least what the window at u or v contains.
  bool evaluate(double s, double u, double v, std::size_t i, std::size_t j,
                double& y0_out, double& left_out) {
    if (j < i)
      j = i; // cannot happen (Y[q] - s <= Y[q]); keep the formula sane
    Affine lg[3];
    Affine rg[3];
    int nl = 0;
    int nr = 0;
    lg[nl++] = shifted(FL_[i], 0.0);
    rg[nr++] = shifted(FR_[i], 0.0);
    if (i == j) {
      lg[nl++] = shifted(FL_[i], s);
      rg[nr++] = shifted(FR_[i], s);
    } else {
      lg[nl++] = shifted(FL_[j], s);
      rg[nr++] = shifted(FR_[j], s);
      // Constants: everything strictly between the end pieces (point values
      // Y[i+1..j], full pieces i+1..j-1), maintained as sliding extremes.
      const std::size_t from = 2 * (i + 1);
      const std::size_t to = 2 * j;
      for (; pushed_ <= to; ++pushed_) {
        while (!dl_.empty() && AL_[dl_.back()] <= AL_[pushed_])
          dl_.pop_back();
        dl_.push_back(pushed_);
        while (!dr_.empty() && AR_[dr_.back()] >= AR_[pushed_])
          dr_.pop_back();
        dr_.push_back(pushed_);
      }
      while (dl_.front() < from)
        dl_.pop_front();
      while (dr_.front() < from)
        dr_.pop_front();
      const double cl = std::max(
          {AL_[dl_.front()], FL_[i].at(Y_[i + 1]), FL_[j].at(Y_[j])});
      const double cr = std::min(
          {AR_[dr_.front()], FR_[i].at(Y_[i + 1]), FR_[j].at(Y_[j])});
      lg[nl++] = {cl, 0.0};
      rg[nr++] = {cr, 0.0};
    }
    // The width is concave on [u, v]: its maximum is at an end or a kink.
    auto test = [&](double y) {
      double mx = -kInf;
      double mn = kInf;
      for (int g = 0; g < nl; ++g)
        mx = std::max(mx, lg[g].at(y));
      for (int g = 0; g < nr; ++g)
        mn = std::min(mn, rg[g].at(y));
      const double wd = mn - mx;
      if (std::isfinite(wd) && wd > try_width_) {
        try_width_ = wd;
        try_y0_ = y;
        try_left_ = mx;
      }
      if (std::isfinite(wd) && wd >= s) {
        y0_out = y;
        left_out = mx;
        return true;
      }
      return false;
    };
    bool hit = test(u) || test(v);
    for (const Affine* grp : {lg, rg}) {
      const int n = grp == lg ? nl : nr;
      for (int x = 0; x < n && !hit; ++x)
        for (int z = x + 1; z < n && !hit; ++z) {
          if (grp[x].beta == grp[z].beta)
            continue;
          const double y =
              (grp[z].alpha - grp[x].alpha) / (grp[x].beta - grp[z].beta);
          hit = y > u && y < v && test(y);
        }
    }
    if (hit) { // witness cell, for first_cell()
      wi_ = i;
      wj_ = j;
      wconst_ = i != j;
      wcl_ = i != j ? lg[2].alpha : 0.0;
      wcr_ = i != j ? rg[2].alpha : 0.0;
    }
    return hit;
  }

  /// Result of a cell step: the largest size found and its window.
  struct Cell {
    double s = -kInf;
    double y0 = 0.0;
    double left = 0.0;
  };

  /// The chord's largest window size, exactly, if larger than `threshold`
  /// (else s = -inf). O(T), no bisection (docs/DC_DESIGN.md section 10).
  ///
  /// Two pointers: a window [y0, t] that fits has all its sub-windows fit
  /// (no taller, no narrower), so for each top t the fitting bottoms form
  /// an interval [b(t), t], and b is non-decreasing. Sweeping the top's
  /// piece j upwards, the bottom's piece i only moves up: i advances while
  /// the window [Y[i+1], Y[j+1]] does not fit (then b(Y[j+1]) > Y[i+1]).
  /// Every cell (i, j) on that staircase, O(T) in all, contains the part of
  /// the curve (b(t), t) over it, and its exact optimum is a 2-variable LP.
  /// The constants between i and j are sliding-window extrema with both
  /// ends moving forward: monotone deques, O(1) amortised.
  /// Free aspect: the window (lo, hi) of the chord maximizing
  /// (hi - lo) * (inf rho - sup lambda), if that exceeds `best`
  /// (docs/FREE_ASPECT_DESIGN.md). Every pair of cells (lo in cell i, hi in
  /// cell j) is solved exactly by max_area(CellPair); pairs whose bound
  /// cannot beat the best so far are skipped. O(T^2) pairs in the worst case.
  ///
  /// With `rng` and step profiles (every piece constant, as in orthogonal
  /// polygons) the walk gets a budget of O(T) record steps; if it runs out,
  /// the chord is finished by Chan's laminar pairs algorithm
  /// (laminar_pairs.hpp), O(T 2^O(log* T)) expected, from the best value
  /// found so far.
  AreaCandidate max_area(double best, DcStats& st,
                         std::mt19937_64* rng = nullptr) const {
    AreaCandidate out;
    ++st.area_chords;
    st.area_cells += T_;
    bool step = rng != nullptr && T_ >= kStepMinCells;
    for (std::size_t t = 0; step && t < T_; ++t)
      step = FL_[t].k == 0.0 && FR_[t].k == 0.0;
    // The points at the chord ends are +-inf (never inside a window); the
    // laminar search does not use them.
    for (std::size_t q = 1; step && q + 1 < AL_.size(); ++q)
      step = std::isfinite(AL_[q]) && std::isfinite(AR_[q]);
    const std::size_t budget =
        kStepBudget * T_ * static_cast<std::size_t>(std::bit_width(T_));
    std::size_t work = 0;
    double gR = -kInf;
    double gL = kInf;
    for (std::size_t t = 0; t < T_; ++t) {
      gR = std::max(gR, std::max(FR_[t].at(Y_[t]), FR_[t].at(Y_[t + 1])));
      gL = std::min(gL, std::min(FL_[t].at(Y_[t]), FL_[t].at(Y_[t + 1])));
    }
    if (!std::isfinite(gR) || !std::isfinite(gL))
      return out;
    // Atoms: point t at position 2t, cell t at 2t + 1 (AR_ / AL_). Next
    // strictly smaller atom of R and next strictly larger of L (A if none).
    const std::size_t A = 2 * T_ + 1;
    std::vector<std::size_t> nsR(A), nsL(A), stack;
    for (std::size_t q = A; q-- > 0;) {
      while (!stack.empty() && !(AR_[stack.back()] < AR_[q]))
        stack.pop_back();
      nsR[q] = stack.empty() ? A : stack.back();
      stack.push_back(q);
    }
    stack.clear();
    for (std::size_t q = A; q-- > 0;) {
      while (!stack.empty() && !(AL_[stack.back()] > AL_[q]))
        stack.pop_back();
      nsL[q] = stack.empty() ? A : stack.back();
      stack.push_back(q);
    }
    auto local = [](const Line& f, double y) { return Aff{f.at(y), f.k}; };
    auto take = [&](const CellPair& p) {
      ++st.area_pairs;
      const AreaCandidate c = detail::max_area(p);
      if (c.area > best) {
        best = c.area;
        out = c;
      }
    };
    for (std::size_t i = 0; i < T_; ++i) {
      const double yi = Y_[i];
      const double ye = Y_[i + 1];
      if (!((c1_ - yi) * (gR - gL) > best))
        break; // the bound only decreases with i
      const double maxRi = std::max(FR_[i].at(yi), FR_[i].at(ye));
      const double minLi = std::min(FL_[i].at(yi), FL_[i].at(ye));
      if ((ye - yi) * (maxRi - minLi) > best) {
        CellPair p;
        p.olo = p.ohi = yi;
        p.ulen = p.vlen = ye - yi;
        p.rl = p.rh = local(FR_[i], yi);
        p.ll = p.lh = local(FL_[i], yi);
        p.same = true;
        take(p);
      }
      if (i + 1 >= T_)
        continue;
      // Pairs (i, j), j > i. With the interior constants
      //   vR = min(rho_i(Y[i+1]), atoms of R at positions 2i+2 .. 2j)
      // (points i+1..j and cells i+1..j-1; vL likewise), pair (i, j) needs
      // solving only if a record (an atom below vR, or above vL) lies at
      // cell j, point j, cell j+1 or point j+1, or j = T-1: otherwise its
      // best value, at hi = Y[j+1], is also the value of pair (i, j+1) at
      // its lower end (docs/FREE_ASPECT_DESIGN.md). Records are reached by
      // jumping along next-smaller / next-larger pointers.
      double vR = FR_[i].at(ye);
      double vL = FL_[i].at(ye);
      const std::size_t p0 = 2 * (i + 1);
      std::size_t qR = p0;
      while (qR < A && !(AR_[qR] < vR))
        qR = nsR[qR];
      std::size_t qL = p0;
      while (qL < A && !(AL_[qL] > vL))
        qL = nsL[qL];
      std::size_t done = i; // largest j solved
      auto pair = [&](std::size_t j) {
        if (j <= done || j >= T_)
          return;
        done = j;
        ++st.area_visits;
        const double yj = Y_[j];
        const double yf = Y_[j + 1];
        const double N = std::min(vR, FR_[j].at(yj));
        const double M = std::max(vL, FL_[j].at(yj));
        const double maxRj = std::max(FR_[j].at(yj), FR_[j].at(yf));
        const double minLj = std::min(FL_[j].at(yj), FL_[j].at(yf));
        const double bound = (yf - yi) * (std::min({N, maxRi, maxRj}) -
                                          std::max({M, minLi, minLj}));
        if (!(bound > best))
          return;
        CellPair p;
        p.olo = yi;
        p.ulen = ye - yi;
        p.ohi = yj;
        p.vlen = yf - yj;
        p.rl = local(FR_[i], yi);
        p.rh = local(FR_[j], yj);
        p.ll = local(FL_[i], yi);
        p.lh = local(FL_[j], yj);
        p.N = N;
        p.M = M;
        take(p);
      };
      bool stopped = false;
      while (std::min(qR, qL) < A) {
        if (step && ++work > budget)
          return step_fallback(best, out, st, *rng);
        const std::size_t q = std::min(qR, qL);
        const std::size_t t = q / 2;
        // Pairs whose interior ends before q (2j < q) use the values now.
        if (t >= 1)
          pair(t - 1);
        if (q % 2 == 1)
          pair(t);
        if (q == qR) {
          vR = AR_[q];
          qR = nsR[q];
        }
        if (q == qL) {
          vL = AL_[q];
          qL = nsL[q];
        }
        if (q % 2 == 0)
          pair(t); // point t is interior to pair (i, t)
        if (!((c1_ - yi) * (vR - vL) > best)) {
          stopped = true;
          break;
        }
      }
      if (!stopped)
        pair(T_ - 1);
    }
    return out;
  }

  /// Finish a step chord with the laminar pairs algorithm.
  AreaCandidate step_fallback(double best, AreaCandidate out, DcStats& st,
                              std::mt19937_64& rng) const {
    ++st.area_step_chords;
    laminar::Stats ls;
    const laminar::StepResult r =
        laminar::step_chord(Y_, AL_, AR_, best, rng, &ls);
    st.area_step_decisions += ls.decisions;
    if (r.area > best)
      out = {r.area, r.lo, r.hi, r.left, r.right};
    return out;
  }

  Cell optimum(double threshold) {
    cell_ = Cell{};
    cell_.s = threshold;
    struct Extrema { // max of AL_, min of AR_ over a sliding atom range
      std::deque<std::size_t> l, r;
      std::size_t next = 0;
    };
    // Atoms [2i+2, 2j] (cell (i, j)), [2i+3, 2j+1] (pointer test) and
    // [2i+4, 2j] (cell (i+1, j)); all three ranges only move forward.
    Extrema inner, test, ahead;
    auto range = [&](Extrema& e, std::size_t from, std::size_t to) {
      for (; e.next <= to; ++e.next) {
        while (!e.l.empty() && AL_[e.l.back()] <= AL_[e.next])
          e.l.pop_back();
        e.l.push_back(e.next);
        while (!e.r.empty() && AR_[e.r.back()] >= AR_[e.next])
          e.r.pop_back();
        e.r.push_back(e.next);
      }
      while (e.l.front() < from)
        e.l.pop_front();
      while (e.r.front() < from)
        e.r.pop_front();
      return std::pair{AL_[e.l.front()], AR_[e.r.front()]};
    };
    std::size_t i = 0;
    for (std::size_t j = 0; j < T_; ++j) {
      while (true) {
        if (i == j) {
          cell_optimum(i, j, false, 0.0, 0.0);
          break;
        }
        // Skipping a cell that cannot win only saves the LP; the deques
        // must still be advanced in order, so compute the constants.
        const auto [al, ar] = range(inner, 2 * i + 2, 2 * j);
        const double cl = std::max({al, FL_[i].at(Y_[i + 1]), FL_[j].at(Y_[j])});
        const double cr = std::min({ar, FR_[i].at(Y_[i + 1]), FR_[j].at(Y_[j])});
        cell_optimum(i, j, true, cl, cr);
        const auto [tl, tr] = range(test, 2 * i + 3, 2 * j + 1);
        if (tr - tl >= Y_[j + 1] - Y_[i + 1]) {
          // [Y[i+1], Y[j+1]] fits: b(Y[j+1]) <= Y[i+1]. A bottom exactly at
          // Y[i+1] lies in the closed cell (i+1, j) only: there the point
          // value at Y[i+1] is the window's end, not inside it (in cell
          // (i, j) it counts as inside, which is only conservative).
          if (i + 1 == j) {
            cell_optimum(j, j, false, 0.0, 0.0);
          } else {
            const auto [bl, br] = range(ahead, 2 * i + 4, 2 * j);
            cell_optimum(
                i + 1, j, true,
                std::max({bl, FL_[i + 1].at(Y_[i + 2]), FL_[j].at(Y_[j])}),
                std::min({br, FR_[i + 1].at(Y_[i + 2]), FR_[j].at(Y_[j])}));
          }
          break;
        }
        ++i;
      }
    }
    if (!(cell_.s > threshold))
      cell_.s = -kInf;
    return cell_;
  }

  /// decide(s) with an early exit; if feasible, the optimum of the cell
  /// of the window it found (at least s). O(T) and one LP.
  Cell first_cell(double s) {
    double y0 = 0.0;
    double left = 0.0;
    cell_ = Cell{};
    if (!decide(s, y0, left))
      return cell_;
    cell_ = {s, y0, left};
    cell_optimum(wi_, wj_, wconst_, wcl_, wcr_);
    return cell_;
  }

  /// Largest s over the cell (i, j): inside it the window's start lies in
  /// piece i and its end in piece j, so every bound is affine in (y0, s):
  ///   rho_term(y0, s) - lambda_term(y0, s) >= s   for all term pairs,
  ///   Y[i] <= y0 <= Y[i+1],  Y[j] <= y0 + s <= Y[j+1].
  /// A 2-variable LP with at most 13 constraints, solved by enumerating
  /// vertices. Pieces between i and j are covered fully: constants cl, cr.
  void cell_optimum(std::size_t i, std::size_t j, bool constants, double cl,
                    double cr) {
    // The window lies within [Y[i], Y[j+1]] and covers the pieces between
    // i and j: a cell this short or this narrow cannot win.
    if (!(Y_[j + 1] - Y_[i] > cell_.s))
      return;
    {
      // The window also meets pieces i and j: their least lambda and
      // largest rho bound its width.
      auto lmin = [&](std::size_t t) {
        return std::min(FL_[t].at(Y_[t]), FL_[t].at(Y_[t + 1]));
      };
      auto rmax = [&](std::size_t t) {
        return std::max(FR_[t].at(Y_[t]), FR_[t].at(Y_[t + 1]));
      };
      double lb = std::max(lmin(i), lmin(j));
      double rb = std::min(rmax(i), rmax(j));
      if (constants) {
        lb = std::max(lb, cl);
        rb = std::min(rb, cr);
      }
      if (!(rb - lb > cell_.s))
        return;
    }
    ++lps_;
    struct Con { // a + by * y0 + bs * s >= 0
      double a, by, bs;
    };
    auto term = [](const Line& l, bool shifted) { // l at y0 (+ s)
      if (l.k == 0.0)
        return Con{l.x0, 0.0, 0.0};
      return Con{l.x0 - l.y0 * l.k, l.k, shifted ? l.k : 0.0};
    };
    Con lt[3], rt[3];
    int n = 0;
    lt[n] = term(FL_[i], false);
    rt[n++] = term(FR_[i], false);
    lt[n] = term(FL_[j], true);
    rt[n++] = term(FR_[j], true);
    if (constants) {
      lt[n] = {cl, 0.0, 0.0};
      rt[n++] = {cr, 0.0, 0.0};
    }
    Con cs[13];
    int m = 0;
    for (int x = 0; x < n; ++x)
      for (int z = 0; z < n; ++z) {
        // An infinite wall never binds (nothing there).
        if (!std::isfinite(lt[x].a) || !std::isfinite(rt[z].a))
          continue;
        cs[m++] = {rt[z].a - lt[x].a, rt[z].by - lt[x].by,
                   rt[z].bs - lt[x].bs - 1.0};
      }
    cs[m++] = {-Y_[i], 1.0, 0.0};
    cs[m++] = {Y_[i + 1], -1.0, 0.0};
    cs[m++] = {-Y_[j], 1.0, 1.0};
    cs[m++] = {Y_[j + 1], -1.0, -1.0};
    auto feasible = [&](double y, double sz) {
      for (int k = 0; k < m; ++k) {
        const double v = cs[k].a + cs[k].by * y + cs[k].bs * sz;
        const double scale =
            std::abs(cs[k].a) + std::abs(cs[k].by * y) + std::abs(cs[k].bs * sz);
        if (v < -1e-12 * scale)
          return false;
      }
      return true;
    };
    for (int p = 0; p < m; ++p)
      for (int q = p + 1; q < m; ++q) {
        const double det = cs[p].by * cs[q].bs - cs[p].bs * cs[q].by;
        if (det == 0.0)
          continue;
        const double y = (cs[p].bs * cs[q].a - cs[p].a * cs[q].bs) / det;
        const double sz = (cs[p].a * cs[q].by - cs[p].by * cs[q].a) / det;
        if (!(sz > cell_.s) || !std::isfinite(y) || !feasible(y, sz))
          continue;
        double left = -kInf;
        for (int x = 0; x < n; ++x)
          left = std::max(left, lt[x].a + lt[x].by * y + lt[x].bs * sz);
        cell_ = {sz, y, left};
      }
  }

  /// The widest window seen by the last decide() (its position and sup
  /// lambda); false if it saw none.
  bool last_try(double& y0, double& left) const {
    if (!(try_width_ > -kInf))
      return false;
    y0 = try_y0_;
    left = try_left_;
    return true;
  }

  /// Profile as a polyline from c0 to c1 (with horizontal spikes).
  std::vector<Vec2> polyline(bool left) const {
    const auto& f = left ? FL_ : FR_;
    const auto& pt = left ? PL_ : PR_;
    std::vector<Vec2> out;
    for (std::size_t t = 0; t < T_; ++t) {
      if (t > 0) {
        const double before = f[t - 1].at(Y_[t]);
        if (pt[t] != before && std::isfinite(pt[t]))
          out.push_back({pt[t], Y_[t]});
      }
      out.push_back({f[t].at(Y_[t]), Y_[t]});
      out.push_back({f[t].at(Y_[t + 1]), Y_[t + 1]});
    }
    return out;
  }

private:
  void slice(const Profile& p, std::vector<Line>& f, std::vector<double>& pt,
             bool left, std::size_t first) {
    const Line wall{0.0, p.wall, 0.0};
    // p.ys[k] <= mid < p.ys[k + 1]; p.ys[first - 1] <= c0.
    std::size_t k = first > 0 ? first - 1 : 0;
    for (std::size_t t = 0; t < T_; ++t) {
      const double mid = Y_[t] + (Y_[t + 1] - Y_[t]) / 2.0;
      while (k + 1 < p.ys.size() && p.ys[k + 1] <= mid)
        ++k;
      const bool inside =
          !p.ys.empty() && p.ys[k] <= mid && k + 1 < p.ys.size();
      f.push_back(inside ? p.f[k] : wall);
    }
    pt.assign(T_ + 1, left ? -kInf : kInf); // ends are never inside a window
    std::size_t j = first;
    for (std::size_t t = 1; t < T_; ++t) {
      while (j < p.ys.size() && p.ys[j] < Y_[t])
        ++j;
      if (j < p.ys.size() && p.ys[j] == Y_[t])
        pt[t] = p.pt[j];
      else
        pt[t] = f[t].at(Y_[t]); // continuous there
    }
  }

  double c0_;
  double c1_;
  std::vector<double> Y_;
  std::size_t T_ = 0;
  std::vector<Line> FL_, FR_;
  std::vector<double> PL_, PR_;
  std::vector<double> AL_, AR_; ///< atoms: point values and full intervals
  std::size_t pushed_ = 0;
  double try_width_ = -kInf;
  double try_y0_ = 0.0;
  double try_left_ = 0.0;
  std::deque<std::size_t> dl_, dr_;
  Cell cell_;
  std::size_t wi_ = 0, wj_ = 0; ///< witness cell of the last hit
  bool wconst_ = false;
  double wcl_ = 0.0, wcr_ = 0.0;

public:
  std::size_t lps_ = 0; ///< cell LPs solved (statistics)
};

class Solver {
public:
  Solver(const Polygon& stretched, double aspect, double precision,
         AxisParallelObserver* observer, double best_size,
         const DcOptions& options)
      : P_(stretched), aspect_(aspect), precision_(precision),
        observer_(observer), best_(best_size), ordered_(options.ordered),
        cell_step_(options.cell_step), exact_size_(options.exact_size),
        lazy_(options.lazy_certify && observer == nullptr),
        threshold_(best_size),
        check_(options.check), free_(options.free_aspect),
        step_merge_(options.step_merge), stats_(options.stats) {
    for (const Ring& ring : rings(P_)) {
      if (ring.size() < 3)
        continue;
      const auto base = static_cast<std::uint32_t>(vertices_.size());
      const auto size = static_cast<std::uint32_t>(ring.size());
      for (std::uint32_t i = 0; i < size; ++i) {
        Edge e;
        e.a = ring[i];
        e.b = ring[(i + 1) % size];
        e.lo = e.a;
        e.hi = e.b;
        e.vlo = base + i;
        e.vhi = base + (i + 1) % size;
        if (e.hi.x < e.lo.x || (e.hi.x == e.lo.x && e.hi.y < e.lo.y)) {
          std::swap(e.lo, e.hi);
          std::swap(e.vlo, e.vhi);
        }
        e.vertical = e.a.x == e.b.x;
        edges_.push_back(e); // edge i starts at vertex i
        vertices_.push_back(ring[i]);
      }
    }
    if (!stats_)
      stats_ = &own_stats_;
  }

  void run() {
    if (edges_.empty())
      return;
    std::vector<Ref> all(edges_.size());
    for (std::uint32_t i = 0; i < all.size(); ++i)
      all[i] = {i, 0};
    std::vector<std::uint32_t> vs(vertices_.size());
    for (std::uint32_t i = 0; i < vs.size(); ++i)
      vs[i] = i;
    if (!ordered_) {
      solve(-kInf, kInf, all, std::move(vs), 0);
      return;
    }
    const auto t0 = std::chrono::steady_clock::now();
    rank_y_ = edge_ranks(edges_, false, stats_->rank_cycles);
    rank_x_ = edge_ranks(edges_, true, stats_->rank_cycles);
    stats_->rank_seconds += std::chrono::duration<double>(
                                std::chrono::steady_clock::now() - t0)
                                .count();
    std::vector<Ref> ex = all;
    std::sort(all.begin(), all.end(), [&](const Ref& p, const Ref& q) {
      return rank_y_[p.id] < rank_y_[q.id];
    });
    std::sort(ex.begin(), ex.end(), [&](const Ref& p, const Ref& q) {
      return rank_x_[p.id] < rank_x_[q.id];
    });
    std::sort(vs.begin(), vs.end(), [&](std::uint32_t p, std::uint32_t q) {
      const Vec2 a = vertices_[p];
      const Vec2 b = vertices_[q];
      return a.y != b.y ? a.y < b.y : a.x < b.x;
    });
    band_.assign(edges_.size(), 0);
    span_index_.assign(edges_.size(), 0);
    scratch_.at_x0.assign(edges_.size(), 0);
    scratch_.at_x1.assign(edges_.size(), 0);
    scratch_.at_vertex.assign(vertices_.size(), 0);
    solve_ordered(-kInf, kInf, all, ex, std::move(vs), 0);
  }

  /// Lazy certification: check the final square exactly (shrinking it on
  /// rounding-level violations). False if it fails by more: then earlier
  /// pruning may have relied on a wrong size, and the caller reruns with
  /// eager certification.
  bool certify_final() {
    if (!lazy_ || !found_)
      return true;
    if (contains(P_, square_))
      return true;
    const double factor = containment_factor(P_, square_);
    if (factor < 1.0 - 1e-9)
      return false;
    const Vec2 c = square_.center();
    for (Vec2& v : square_.corners)
      v = c + (v - c) * factor;
    best_ *= free_ ? factor * factor : factor;
    if (!(best_ > threshold_))
      found_ = false;
    return true;
  }

  bool improved() const { return found_; }
  double best_size() const { return best_; }
  double raw_best_size() const { return raw_best_; }
  const Rectangle& best_square() const { return square_; }

private:
  Vec2 out(Vec2 v) const { return {v.x, v.y / aspect_}; }
  Rectangle out(const Rectangle& r) const {
    Rectangle o;
    for (std::size_t i = 0; i < 4; ++i)
      o.corners[i] = out(r.corners[i]);
    return o;
  }
  static Rectangle square(double l, double y, double s) {
    return Rectangle{{{{l, y}, {l + s, y}, {l + s, y + s}, {l, y + s}}}};
  }
  double start() const {
    return best_ > 0.0 ? best_ * (1.0 + 4.0 * precision_) : 0.0;
  }

  /// Accept a candidate after an exact containment check (shrinking it
  /// about its centre on rounding-level violations).
  bool offer(Rectangle r, double s) {
    if (!(s > best_))
      return false;
    const double raw = s;
    if (lazy_) { // certified once, at the end (certify_final)
      best_ = s;
      raw_best_ = std::max(raw_best_, raw);
      square_ = r;
      found_ = true;
      return true;
    }
    if (!contains(P_, r)) {
      const double factor = containment_factor(P_, r);
      if (factor < 1.0 - 1e-9)
        return false;
      const Vec2 c = r.center();
      for (Vec2& v : r.corners)
        v = c + (v - c) * factor;
      s *= free_ ? factor * factor : factor;
      if (!(s > best_))
        return false;
    }
    best_ = s;
    raw_best_ = std::max(raw_best_, raw);
    square_ = r;
    found_ = true;
    if (observer_)
      observer_->new_best(out(r));
    return true;
  }

  /// Free aspect: can the slab hold a rectangle larger than the best? Its
  /// rectangles lie within the y-range of the edges meeting it.
  bool area_possible(double a, double b, const std::vector<Ref>& es) const {
    double lo = kInf;
    double hi = -kInf;
    for (const Ref& r : es) {
      const Edge& e = edges_[r.id];
      lo = std::min({lo, e.a.y, e.b.y});
      hi = std::max({hi, e.a.y, e.b.y});
    }
    return (b - a) * (hi - lo) > best_;
  }

  void solve(double a, double b, const std::vector<Ref>& es,
             std::vector<std::uint32_t> vs, std::size_t depth) {
    // Every square left to find lies within [a, b] and must be larger than
    // start(): a slab that narrow holds none.
    if (!free_ && best_ > 0.0 && b - a <= start())
      return;
    if (free_ && best_ > 0.0 && !area_possible(a, b, es))
      return;
    if (observer_)
      observer_->begin_slab(a, b, depth, es.size(), vs.size());

    // Spanning edges bottom to top (they do not cross inside the slab).
    std::vector<Ref> span;
    std::vector<Ref> rest;
    for (const Ref& r : es) {
      const Edge& e = edges_[r.id];
      (e.lo.x <= a && e.hi.x >= b ? span : rest).push_back(r);
    }
    if (!span.empty()) {
      const double xm = a + (b - a) / 2.0;
      std::sort(span.begin(), span.end(), [&](const Ref& p, const Ref& q) {
        return y_at(edges_[p.id], xm) < y_at(edges_[q.id], xm);
      });
    }
    const std::size_t K = span.size();
    auto band_of = [&](Vec2 v) { // number of spanning edges below v
      std::size_t lo = 0;
      std::size_t hi = K;
      while (lo < hi) {
        const std::size_t mid = lo + (hi - lo) / 2;
        const Edge& e = edges_[span[mid].id];
        if (orientation(e.lo, e.hi, v) != Orientation::clockwise)
          lo = mid + 1;
        else
          hi = mid;
      }
      return lo;
    };
    std::vector<std::size_t> verts(K + 1, 0);
    for (std::uint32_t v : vs)
      ++verts[band_of(vertices_[v])];
    std::vector<std::vector<Ref>> inner(K + 1);
    for (const Ref& r : rest) {
      const Edge& e = edges_[r.id];
      const Vec2 inside = (e.a.x > a && e.a.x < b) ? e.a : e.b;
      inner[band_of(inside)].push_back(r);
    }

    // Vertex-free bands between two spanning edges: quadrilaterals.
    for (std::size_t i = 1; i < K; ++i) {
      if (verts[i] != 0 || (span[i - 1].dead & kDeadAbove) ||
          (span[i].dead & kDeadBelow))
        continue;
      const Edge& lower = edges_[span[i - 1].id];
      if (lower.interior_above())
        solve_quad(a, b, lower, edges_[span[i].id]);
    }

    if (!vs.empty()) {
      const auto median = vs.begin() + static_cast<std::ptrdiff_t>(vs.size() / 2);
      std::nth_element(vs.begin(), median, vs.end(),
                       [&](std::uint32_t p, std::uint32_t q) {
                         return vertices_[p].x < vertices_[q].x;
                       });
      const double m = vertices_[*median].x;
      if (observer_)
        observer_->split(m);
      for (std::size_t i = 0; i <= K; ++i)
        if (verts[i] != 0)
          merge(a, m, b, inner[i], i >= 1 ? &span[i - 1] : nullptr,
                i < K ? &span[i] : nullptr);

      // Kept: everything in bands with vertices, plus their spanning
      // boundaries with the dropped side marked dead.
      std::vector<Ref> kept;
      for (std::size_t i = 0; i <= K; ++i)
        if (verts[i] != 0)
          kept.insert(kept.end(), inner[i].begin(), inner[i].end());
      for (std::size_t j = 0; j < K; ++j) {
        if (verts[j] == 0 && verts[j + 1] == 0)
          continue;
        Ref r = span[j];
        if (verts[j + 1] == 0)
          r.dead |= kDeadAbove;
        if (verts[j] == 0)
          r.dead |= kDeadBelow;
        kept.push_back(r);
      }
      std::vector<std::uint32_t> lv;
      std::vector<std::uint32_t> rv;
      for (std::uint32_t v : vs)
        if (vertices_[v].x < m)
          lv.push_back(v);
        else if (vertices_[v].x > m)
          rv.push_back(v);
      std::vector<Ref> le;
      std::vector<Ref> re;
      for (const Ref& r : kept) {
        const Edge& e = edges_[r.id];
        if (e.hi.x > a && e.lo.x < m)
          le.push_back(r);
        if (e.hi.x > m && e.lo.x < b)
          re.push_back(r);
      }
      vs.clear();
      vs.shrink_to_fit();
      kept.clear();
      kept.shrink_to_fit();
      solve(a, m, le, std::move(lv), depth + 1);
      solve(m, b, re, std::move(rv), depth + 1);
    }
    if (observer_)
      observer_->end_slab();
  }

  /// Largest square between two spanning edges within [a, b]. The slack
  /// min(g(l), g(l+s)) - max(f(l), f(l+s)) is linear in l, so l = a or
  /// l = b - s suffices.
  void solve_quad(double a, double b, const Edge& lower, const Edge& upper) {
    if (observer_)
      observer_->band({out({a, y_at(lower, a)}), out({b, y_at(lower, b)}),
                       out({b, y_at(upper, b)}), out({a, y_at(upper, a)})});
    if (free_) {
      // One cell, with x in the role of the height: the largest
      // (x1 - x0) * (min upper - max lower) over a <= x0 < x1 <= b.
      auto local = [&](const Edge& e) {
        return Aff{y_at(e, a), (e.hi.y - e.lo.y) / (e.hi.x - e.lo.x)};
      };
      CellPair p;
      p.olo = p.ohi = a;
      p.ulen = p.vlen = b - a;
      p.rl = p.rh = local(upper);
      p.ll = p.lh = local(lower);
      p.same = true;
      const AreaCandidate c = detail::max_area(p);
      if (c.area > best_)
        offer(Rectangle{{{{c.lo, c.left},
                          {c.hi, c.left},
                          {c.hi, c.right},
                          {c.lo, c.right}}}},
              c.area);
      return;
    }
    auto fits = [&](double s, double& l, double& y) {
      double best_slack = -kInf;
      double try_l = a;
      double try_y = 0.0;
      for (double l0 : {a, b - s}) {
        const double y0 = std::max(y_at(lower, l0), y_at(lower, l0 + s));
        const double slack =
            std::min(y_at(upper, l0), y_at(upper, l0 + s)) - y0;
        if (slack > best_slack) {
          best_slack = slack;
          try_l = l0;
          try_y = y0;
        }
      }
      const bool ok = best_slack >= s;
      if (ok) {
        l = try_l;
        y = try_y;
      }
      if (observer_)
        observer_->try_square(s, out(square(try_l, try_y, s)), ok);
      return ok;
    };
    double l = a;
    double y = 0.0;
    double hi = b - a;
    double lo = start();
    if (hi > lo && fits(lo, l, y)) {
      double bl = l;
      double by = y;
      if (fits(hi, l, y)) {
        lo = hi;
        bl = l;
        by = y;
      }
      while (hi - lo > precision_ * hi) {
        const double mid = lo + (hi - lo) / 2.0;
        if (mid <= lo || mid >= hi)
          break;
        if (fits(mid, l, y)) {
          lo = mid;
          bl = l;
          by = y;
        } else {
          hi = mid;
        }
      }
      if (lo > 0.0)
        offer(square(bl, by, lo), lo);
    }
  }

  /// Squares crossing x = m inside one band.
  void merge(double a, double m, double b, const std::vector<Ref>& inner,
             const Ref* lower, const Ref* upper) {
    const std::vector<std::pair<double, double>> chords =
        chords_of(m, inner, lower, upper);
    // Chords too short to beat the best cannot hold a better square.
    const double need = free_ ? 0.0 : start();
    const bool any = std::any_of(chords.begin(), chords.end(), [&](auto ch) {
      return free_ ? (ch.second - ch.first) * (b - a) > best_
                   : ch.second - ch.first > need;
    });
    if (!any && !observer_)
      return;

    std::vector<std::uint32_t> ids;
    for (const Ref& r : inner)
      ids.push_back(r.id);
    if (lower)
      ids.push_back(lower->id);
    if (upper)
      ids.push_back(upper->id);
    const Profile L = build_profile(edges_, ids, a, m, true);
    const Profile R = build_profile(edges_, ids, m, b, false);
    search_chords(a, m, b, chords, L, R);
  }

  /// The band's chords of x = m inside the polygon, bottom to top.
  std::vector<std::pair<double, double>> chords_of(double m,
                                                   const std::vector<Ref>& inner,
                                                   const Ref* lower,
                                                   const Ref* upper) const {
    // Where the boundary meets the line, and the crossings for the parity
    // (half-open rule: the line is taken at m - epsilon).
    std::vector<double> events;
    std::vector<double> crossings;
    for (const Ref& r : inner) {
      const Edge& e = edges_[r.id];
      if (e.lo.x <= m && m <= e.hi.x) {
        if (e.vertical) {
          events.push_back(e.lo.y);
          events.push_back(e.hi.y);
        } else {
          events.push_back(y_at(e, m));
        }
      }
      if ((e.a.x < m) != (e.b.x < m))
        crossings.push_back(y_at(e, m));
    }
    if (lower)
      events.push_back(y_at(edges_[lower->id], m));
    if (upper)
      events.push_back(y_at(edges_[upper->id], m));
    std::sort(events.begin(), events.end());
    events.erase(std::unique(events.begin(), events.end()), events.end());
    std::sort(crossings.begin(), crossings.end());
    const bool inside_at_bottom =
        lower != nullptr && edges_[lower->id].interior_above();

    std::vector<std::pair<double, double>> chords;
    std::size_t c = 0;
    for (std::size_t j = 0; j + 1 < events.size(); ++j) {
      const double mid = events[j] + (events[j + 1] - events[j]) / 2.0;
      while (c < crossings.size() && crossings[c] < mid)
        ++c;
      if (inside_at_bottom != (c % 2 == 1))
        chords.emplace_back(events[j], events[j + 1]);
    }
    return chords;
  }

  void search_chords(double a, double m, double b,
                     const std::vector<std::pair<double, double>>& chords,
                     const Profile& L, const Profile& R) {
    std::size_t fl = 0;
    std::size_t fr = 0;
    for (const auto& [c0, c1] : chords) {
      while (fl < L.ys.size() && L.ys[fl] <= c0)
        ++fl;
      while (fr < R.ys.size() && R.ys[fr] <= c0)
        ++fr;
      search_chord(a, m, b, c0, c1, L, R, fl, fr);
    }
  }

  void search_chord(double a, double m, double b, double c0, double c1,
                    const Profile& L, const Profile& R, std::size_t fl,
                    std::size_t fr) {
    if (free_) {
      if (!((c1 - c0) * (b - a) > best_))
        return;
      const auto t0 = std::chrono::steady_clock::now();
      Window w(L, R, c0, c1, fl, fr);
      if (observer_)
        observer_->chord(Segment(out({m, c0}), out({m, c1})),
                         polyline(w, true), polyline(w, false));
      const AreaCandidate c =
          w.max_area(best_, *stats_, step_merge_ ? &rng_ : nullptr);
      stats_->area_seconds += std::chrono::duration<double>(
                                  std::chrono::steady_clock::now() - t0)
                                  .count();
      if (c.area > best_)
        offer(Rectangle{{{{c.left, c.lo},
                          {c.right, c.lo},
                          {c.right, c.hi},
                          {c.left, c.hi}}}},
              c.area);
      return;
    }
    double hi = std::min(c1 - c0, b - a);
    double lo = start();
    const Segment seg(out({m, c0}), out({m, c1}));
    if (hi > lo) {
      Window w(L, R, c0, c1, fl, fr);
      if (observer_)
        observer_->chord(seg, polyline(w, true), polyline(w, false));
      double y0 = 0.0;
      double left = 0.0;
      // One size decision, reported with the square it tried.
      auto decide = [&](double s) {
        ++stats_->decisions;
        const bool ok = w.decide(s, y0, left);
        double ty = y0;
        double tl = left;
        if (observer_ && (ok || w.last_try(ty, tl)))
          observer_->try_square(
              s, out(square(std::max(tl, m - s), ty, s)), ok);
        return ok;
      };
      if (exact_size_) {
        // Most chords cannot beat the best: one decision rejects them
        // (cheaper than a walk); the others get the exact walk.
        ++stats_->decisions;
        if (lo > 0.0 && !w.decide(lo, y0, left)) {
          ++stats_->first_rejections;
          if (observer_ && w.last_try(y0, left))
            observer_->try_square(lo, out(square(std::max(left, m - lo), y0, lo)),
                                  false);
          return;
        }
        ++stats_->decisions;
        const Window::Cell c = w.optimum(lo);
        stats_->cell_lps += w.lps_;
        if (!(c.s > lo)) {
          ++stats_->first_rejections;
          return;
        }
        const Rectangle r = square(std::max(c.left, m - c.s), c.y0, c.s);
        if (observer_)
          observer_->try_square(c.s, out(r), true);
        ++stats_->cell_searches;
        offer(r, c.s);
        return;
      }
      if (cell_step_) {
        cell_search(w, m, lo, hi);
        return;
      }
      bool feasible = false;
      if (lo > 0.0) {
        feasible = decide(lo);
        stats_->first_rejections += feasible ? 0 : 1;
      } else {
        // No best yet: halve until feasible.
        lo = hi;
        for (int it = 0; it < 64 && !(feasible = decide(lo)); ++it) {
          hi = lo;
          lo /= 2.0;
        }
      }
      if (feasible) {
        double best_y = y0;
        double best_left = left;
        if (lo < hi && decide(hi)) {
          lo = hi;
          best_y = y0;
          best_left = left;
        }
        while (hi - lo > precision_ * hi) {
          const double mid = lo + (hi - lo) / 2.0;
          if (mid <= lo || mid >= hi)
            break;
          if (decide(mid)) {
            lo = mid;
            best_y = y0;
            best_left = left;
          } else {
            hi = mid;
          }
        }
        const double s = lo;
        offer(square(std::max(best_left, m - s), best_y, s), s);
      }
    } else if (observer_) {
      observer_->chord(seg, {}, {});
    }
  }

  /// Size search by cell steps (docs/DC_DESIGN.md 9.7): a feasible
  /// decision at s also yields the exact optimum s_cell of the cell of its
  /// window (a 2-variable LP). If nothing of size s_cell (1 + precision)
  /// fits, s_cell is within the precision of the chord's optimum. Usually
  /// two or three scans: the threshold, the finishing test, and bisection
  /// tests in between when the optimum lies in another cell.
  void cell_search(Window& w, double m, double lo, double hi) {
    auto step = [&](double s) {
      ++stats_->decisions;
      const Window::Cell c = w.first_cell(s);
      const bool ok = c.s >= s;
      if (observer_) {
        double ty = c.y0;
        double tl = c.left;
        if (ok || w.last_try(ty, tl))
          observer_->try_square(
              ok ? c.s : s,
              out(square(std::max(tl, m - (ok ? c.s : s)), ty, ok ? c.s : s)),
              ok);
      }
      return c;
    };
    Window::Cell c;
    if (lo > 0.0) {
      c = step(lo);
      if (!(c.s >= lo)) {
        ++stats_->first_rejections;
        return;
      }
    } else {
      // No best yet: halve until feasible.
      double s = hi;
      for (int it = 0; it < 64; ++it, s /= 2.0) {
        c = step(s);
        if (c.s >= s)
          break;
      }
      if (!(c.s > 0.0))
        return;
    }
    // Bracket: c.s is feasible (with its window), nothing above H is.
    // Alternate a finishing test just above the cell optimum (it fails if
    // the optimum lies in that cell, which ends the search) with a
    // bisection test (halves the bracket), so the number of scans is at
    // most about twice that of bisection.
    double H = hi;
    bool finish = true;
    for (int it = 0; it < 256; ++it) { // ~2 per halving of [c.s, H]
      c.s = std::min(c.s, H);
      if (!(H - c.s > precision_ * H))
        break;
      const double t =
          finish ? std::min(c.s * (1.0 + precision_), H)
                 : c.s + (H - c.s) / 2.0;
      if (!(t > c.s))
        break;
      const Window::Cell n = step(t);
      if (n.s >= t) {
        c = n;
      } else {
        if (finish)
          break; // nothing of size c.s (1 + precision): done
        H = t;
      }
      finish = !finish;
    }
    ++stats_->cell_searches;
    stats_->cell_lps += w.lps_;
    offer(square(std::max(c.left, m - c.s), c.y0, c.s), c.s);
  }

  // --- ordered variant ------------------------------------------------------

  static constexpr std::uint32_t kSpanning = 0xffffffffu;

  /// solve() with the orders inherited: `es` by the y rank, `ex` by the x
  /// rank, `vs` (vertex ids) by y. Nothing is sorted per slab, except as a
  /// counted fallback where rounding breaks an assumed order.
  void solve_ordered(double a, double b, const std::vector<Ref>& es,
                     const std::vector<Ref>& ex, std::vector<std::uint32_t> vs,
                     std::size_t depth) {
    if (!free_ && best_ > 0.0 && b - a <= start())
      return;
    if (free_ && best_ > 0.0 && !area_possible(a, b, es))
      return;
    if (observer_)
      observer_->begin_slab(a, b, depth, es.size(), vs.size());
    ++stats_->slabs;

    // Spanning edges in y-rank order cut the list into bands.
    std::vector<Ref> span;
    for (const Ref& r : es) {
      const Edge& e = edges_[r.id];
      if (e.lo.x <= a && e.hi.x >= b) {
        band_[r.id] = kSpanning;
        span_index_[r.id] = static_cast<std::uint32_t>(span.size());
        span.push_back(r);
      } else {
        band_[r.id] = static_cast<std::uint32_t>(span.size());
      }
    }
    const std::size_t K = span.size();
    const double xm = a + (b - a) / 2.0;
    bool sorted = true;
    for (std::size_t j = 1; j < K && sorted; ++j)
      sorted = y_at(edges_[span[j - 1].id], xm) <= y_at(edges_[span[j].id], xm);
    auto band_of = [&](Vec2 v) { // as in solve()
      std::size_t lo = 0;
      std::size_t hi = K;
      while (lo < hi) {
        const std::size_t mid = lo + (hi - lo) / 2;
        const Edge& e = edges_[span[mid].id];
        if (orientation(e.lo, e.hi, v) != Orientation::clockwise)
          lo = mid + 1;
        else
          hi = mid;
      }
      return static_cast<std::uint32_t>(lo);
    };
    auto inside_point = [&](const Edge& e) {
      return (e.a.x > a && e.a.x < b) ? e.a : e.b;
    };
    if (!sorted) {
      ++stats_->span_fallbacks;
      std::sort(span.begin(), span.end(), [&](const Ref& p, const Ref& q) {
        return y_at(edges_[p.id], xm) < y_at(edges_[q.id], xm);
      });
      for (std::uint32_t j = 0; j < K; ++j)
        span_index_[span[j].id] = j;
      for (const Ref& r : es)
        if (band_[r.id] != kSpanning)
          band_[r.id] = band_of(inside_point(edges_[r.id]));
    } else if (check_) {
      for (const Ref& r : es)
        if (band_[r.id] != kSpanning) {
          const std::uint32_t want = band_of(inside_point(edges_[r.id]));
          if (want != band_[r.id]) {
            ++stats_->band_mismatches;
            band_[r.id] = want;
          }
        }
    }
    // A vertex strictly inside lies in the band of its outgoing edge.
    std::vector<std::size_t> verts(K + 1, 0);
    for (std::uint32_t v : vs)
      ++verts[band_[v]];

    for (std::size_t i = 1; i < K; ++i) {
      if (verts[i] != 0 || (span[i - 1].dead & kDeadAbove) ||
          (span[i].dead & kDeadBelow))
        continue;
      const Edge& lower = edges_[span[i - 1].id];
      if (lower.interior_above())
        solve_quad(a, b, lower, edges_[span[i].id]);
    }
    if (vs.empty()) {
      if (observer_)
        observer_->end_slab();
      return;
    }

    std::vector<double> xs(vs.size());
    for (std::size_t i = 0; i < vs.size(); ++i)
      xs[i] = vertices_[vs[i]].x;
    const auto median = xs.begin() + static_cast<std::ptrdiff_t>(xs.size() / 2);
    std::nth_element(xs.begin(), median, xs.end());
    const double m = *median;
    if (observer_)
      observer_->split(m);

    // Distribute (keeping the orders) to the bands with vertices.
    std::vector<std::vector<std::uint32_t>> in_y(K + 1), in_x(K + 1),
        in_v(K + 1);
    for (const Ref& r : es)
      if (band_[r.id] != kSpanning && verts[band_[r.id]] != 0)
        in_y[band_[r.id]].push_back(r.id);
    for (const Ref& r : ex)
      if (band_[r.id] != kSpanning && verts[band_[r.id]] != 0)
        in_x[band_[r.id]].push_back(r.id);
    for (std::uint32_t v : vs)
      in_v[band_[v]].push_back(v);
    for (std::size_t i = 0; i <= K; ++i)
      if (verts[i] != 0)
        merge_ordered(a, m, b, in_y[i], in_x[i], in_v[i],
                      i >= 1 ? &span[i - 1] : nullptr,
                      i < K ? &span[i] : nullptr);
    in_y.clear();
    in_x.clear();
    in_v.clear();

    // Kept edges (as in solve()), filtered in both orders.
    auto kept = [&](Ref r, Ref& out) {
      if (band_[r.id] != kSpanning) {
        out = r;
        return verts[band_[r.id]] != 0;
      }
      const std::size_t j = span_index_[r.id];
      if (verts[j] == 0 && verts[j + 1] == 0)
        return false;
      out = r;
      if (verts[j + 1] == 0)
        out.dead |= kDeadAbove;
      if (verts[j] == 0)
        out.dead |= kDeadBelow;
      return true;
    };
    auto split_list = [&](const std::vector<Ref>& list, std::vector<Ref>& l,
                          std::vector<Ref>& r) {
      for (const Ref& ref : list) {
        Ref k;
        if (!kept(ref, k))
          continue;
        const Edge& e = edges_[k.id];
        if (e.hi.x > a && e.lo.x < m)
          l.push_back(k);
        if (e.hi.x > m && e.lo.x < b)
          r.push_back(k);
      }
    };
    std::vector<Ref> le, re, lx, rx;
    split_list(es, le, re);
    split_list(ex, lx, rx);
    std::vector<std::uint32_t> lv, rv;
    for (std::uint32_t v : vs)
      if (vertices_[v].x < m)
        lv.push_back(v);
      else if (vertices_[v].x > m)
        rv.push_back(v);
    vs.clear();
    vs.shrink_to_fit();
    solve_ordered(a, m, le, lx, std::move(lv), depth + 1);
    le.clear();
    le.shrink_to_fit();
    lx.clear();
    lx.shrink_to_fit();
    solve_ordered(m, b, re, rx, std::move(rv), depth + 1);
    if (observer_)
      observer_->end_slab();
  }

  /// merge() for the ordered variant: `in_y`, `in_x`, `in_v` are the band's
  /// edges by y rank and x rank and its vertices by y.
  void merge_ordered(double a, double m, double b,
                     const std::vector<std::uint32_t>& in_y,
                     const std::vector<std::uint32_t>& in_x,
                     const std::vector<std::uint32_t>& in_v, const Ref* lower,
                     const Ref* upper) {
    std::vector<std::uint32_t> ids_y;
    ids_y.reserve(in_y.size() + 2);
    if (lower)
      ids_y.push_back(lower->id);
    ids_y.insert(ids_y.end(), in_y.begin(), in_y.end());
    if (upper)
      ids_y.push_back(upper->id);

    // As in merge(); the band's boundaries are events, not crossings (the
    // parity starts from inside_at_bottom).
    std::vector<double> events;
    std::vector<double> crossings;
    for (std::size_t k = 0; k < ids_y.size(); ++k) {
      const Edge& e = edges_[ids_y[k]];
      if (e.lo.x <= m && m <= e.hi.x) {
        if (e.vertical) {
          events.push_back(e.lo.y);
          events.push_back(e.hi.y);
        } else {
          events.push_back(y_at(e, m));
        }
      }
      const bool boundary =
          (lower && k == 0) || (upper && k + 1 == ids_y.size());
      if (!boundary && (e.a.x < m) != (e.b.x < m))
        crossings.push_back(y_at(e, m));
    }
    for (auto* list : {&events, &crossings})
      if (!std::is_sorted(list->begin(), list->end())) {
        std::sort(list->begin(), list->end());
        ++stats_->event_fallbacks;
      }
    events.erase(std::unique(events.begin(), events.end()), events.end());
    const bool inside_at_bottom =
        lower != nullptr && edges_[lower->id].interior_above();
    std::vector<std::pair<double, double>> chords;
    std::size_t c = 0;
    for (std::size_t j = 0; j + 1 < events.size(); ++j) {
      const double mid = events[j] + (events[j + 1] - events[j]) / 2.0;
      while (c < crossings.size() && crossings[c] < mid)
        ++c;
      if (inside_at_bottom != (c % 2 == 1))
        chords.emplace_back(events[j], events[j + 1]);
    }
    if (check_) {
      std::vector<Ref> inner;
      for (std::uint32_t id : in_y)
        inner.push_back({id, 0});
      if (chords != chords_of(m, inner, lower, upper))
        ++stats_->chord_mismatches;
    }
    const double need = free_ ? 0.0 : start();
    const bool any = std::any_of(chords.begin(), chords.end(), [&](auto ch) {
      return free_ ? (ch.second - ch.first) * (b - a) > best_
                   : ch.second - ch.first > need;
    });
    if (!any && !observer_)
      return;

    // The band's boundaries join the x order by a linear merge.
    std::vector<std::uint32_t> bounds;
    for (const Ref* r : {lower, upper})
      if (r)
        bounds.push_back(r->id);
    std::sort(bounds.begin(), bounds.end(), [&](std::uint32_t p, std::uint32_t q) {
      return rank_x_[p] < rank_x_[q];
    });
    std::vector<std::uint32_t> ids_x;
    ids_x.reserve(in_x.size() + 2);
    std::merge(in_x.begin(), in_x.end(), bounds.begin(), bounds.end(),
               std::back_inserter(ids_x), [&](std::uint32_t p, std::uint32_t q) {
                 return rank_x_[p] < rank_x_[q];
               });
    const Profile L =
        build_profile_ordered(edges_, vertices_, ids_y, ids_x, in_v, a, m,
                              true, scratch_, stats_->breakpoint_fallbacks);
    const Profile R =
        build_profile_ordered(edges_, vertices_, ids_y, ids_x, in_v, m, b,
                              false, scratch_, stats_->breakpoint_fallbacks);
    stats_->profiles += 2;
    if (check_) {
      if (!same_profile(L, build_profile(edges_, ids_y, a, m, true)))
        ++stats_->profile_mismatches;
      if (!same_profile(R, build_profile(edges_, ids_y, m, b, false)))
        ++stats_->profile_mismatches;
    }
    search_chords(a, m, b, chords, L, R);
  }

  std::vector<Vec2> polyline(const Window& w, bool left) const {
    std::vector<Vec2> pts = w.polyline(left);
    for (Vec2& v : pts)
      v = out(v);
    return pts;
  }

  const Polygon& P_;
  double aspect_;
  double precision_;
  AxisParallelObserver* observer_;
  std::vector<Edge> edges_;
  std::vector<Vec2> vertices_;
  double best_;
  double raw_best_ = 0.0;
  Rectangle square_;
  bool found_ = false;
  bool ordered_ = false;
  bool cell_step_ = false;
  bool exact_size_ = true;
  bool lazy_ = false;
  double threshold_ = 0.0;
  bool check_ = false;
  bool free_ = false; ///< maximize the area (free aspect ratio)
  bool step_merge_ = true; ///< free aspect: laminar pairs on step chords
  std::mt19937_64 rng_{0x6c657273}; ///< fixed seed: runs are reproducible
  DcStats* stats_ = nullptr;
  DcStats own_stats_;
  std::vector<std::uint32_t> rank_y_, rank_x_;
  std::vector<std::uint32_t> band_, span_index_;
  ProfileScratch scratch_;
};

} // namespace

void divide_and_conquer_square(const Polygon& stretched, double aspect,
                               double precision,
                               AxisParallelObserver* observer,
                               double& best_size, Rectangle& best_square,
                               double* raw_size, const DcOptions& dc_options) {
  Solver lazy(stretched, aspect, precision, observer, best_size, dc_options);
  lazy.run();
  std::optional<Solver> eager;
  if (!lazy.certify_final()) {
    DcOptions options = dc_options;
    options.lazy_certify = false;
    if (options.stats)
      ++options.stats->lazy_reruns;
    eager.emplace(stretched, aspect, precision, observer, best_size, options);
    eager->run();
  }
  const Solver& solver = eager ? *eager : lazy;
  if (raw_size)
    *raw_size = solver.improved() ? solver.raw_best_size() : 0.0;
  if (solver.improved()) {
    best_size = solver.best_size();
    best_square = solver.best_square();
  }
}

} // namespace lers::detail
