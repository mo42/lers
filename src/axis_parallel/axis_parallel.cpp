// Algorithm `ap`: largest axis-parallel rectangle inside a polygon with holes.
//
// The polygon is stretched vertically by the aspect ratio, which turns the
// rectangle into a square. Let S* be a largest square inside the polygon. It
// touches the boundary, and every contact point is either
//
//   (A) a square corner lying on a polygon edge, or
//   (B) a polygon vertex lying on a square side (a reflex vertex, or a chain
//       of collinear edges that ends in a reflex vertex or reaches a corner).
//
// Fixing such a contact leaves a one-parameter family of squares S(tau, s):
//
//   (A) the corner slides along the edge, p(tau) = a + tau (b - a), and the
//       square extends from the corner into the polygon interior;
//   (B) the square slides along its side past the vertex: the vertex divides
//       the side in the ratio tau : (1 - tau).
//
// In both cases S(tau, s) grows homothetically in s about the contact, so the
// set of feasible tau shrinks with s, and for fixed s the positions where a
// given edge enters the open square form one open interval of tau (a line
// meeting a convex Minkowski sum). Hence
//
//   s_family = max { s : [0, 1] is not covered by the forbidden intervals }
//
// is found by bisection over s with an interval sweep per step, and the
// largest family value is the optimum: S* belongs to the family of any of its
// contacts, and every family member is a valid square.
//
// Families that cannot beat the current best are rejected by a single test.
// No bounding box and no "retry if outside" loop is needed: squares grow from
// the boundary into the interior and stop at the first edge they would cross.

#include "lers/axis_parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

#include "lers/geometry/containment.hpp"
#include "lers/geometry/predicates.hpp"
#include "axis_parallel/divide_conquer.hpp"

namespace lers {
namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

struct Edge {
  Vec2 a;
  Vec2 b;
  double xmin = 0, xmax = 0, ymin = 0, ymax = 0;
  Vec2 n;        ///< normal of the edge (left of b - a)
  double c = 0;  ///< dot(n, a)
  bool axis_parallel = false;
};

Edge make_edge(Vec2 a, Vec2 b) {
  Edge e;
  e.a = a;
  e.b = b;
  e.xmin = std::min(a.x, b.x);
  e.xmax = std::max(a.x, b.x);
  e.ymin = std::min(a.y, b.y);
  e.ymax = std::max(a.y, b.y);
  e.n = perpendicular(b - a);
  e.c = dot(e.n, a);
  e.axis_parallel = a.x == b.x || a.y == b.y;
  return e;
}

/// Uniform grid over the edges' bounding boxes for range queries.
class EdgeGrid {
public:
  explicit EdgeGrid(const std::vector<Edge>& edges) : stamp_(edges.size(), 0) {
    double x0 = kInf, y0 = kInf, x1 = -kInf, y1 = -kInf;
    for (const Edge& e : edges) {
      x0 = std::min(x0, e.xmin);
      y0 = std::min(y0, e.ymin);
      x1 = std::max(x1, e.xmax);
      y1 = std::max(y1, e.ymax);
    }
    const double w = std::max(x1 - x0, 1e-300);
    const double h = std::max(y1 - y0, 1e-300);
    const double n = static_cast<double>(std::max<std::size_t>(edges.size(), 1));
    nx_ = static_cast<std::size_t>(std::clamp(std::sqrt(n * w / h), 1.0, 4096.0));
    ny_ = static_cast<std::size_t>(std::clamp(n / static_cast<double>(nx_), 1.0, 4096.0));
    x0_ = x0;
    y0_ = y0;
    cw_ = w / static_cast<double>(nx_);
    ch_ = h / static_cast<double>(ny_);
    cells_.resize(nx_ * ny_);
    for (std::size_t i = 0; i < edges.size(); ++i) {
      const Edge& e = edges[i];
      for (std::size_t y = cell_y(e.ymin); y <= cell_y(e.ymax); ++y)
        for (std::size_t x = cell_x(e.xmin); x <= cell_x(e.xmax); ++x)
          cells_[y * nx_ + x].push_back(static_cast<std::uint32_t>(i));
    }
  }

  /// Call f(index) once for every edge whose box may meet the query box.
  template <class F>
  void query(double xlo, double ylo, double xhi, double yhi, F&& f) const {
    if (++epoch_ == 0) {
      std::fill(stamp_.begin(), stamp_.end(), 0);
      epoch_ = 1;
    }
    const std::size_t cx0 = cell_x(xlo), cx1 = cell_x(xhi);
    const std::size_t cy0 = cell_y(ylo), cy1 = cell_y(yhi);
    for (std::size_t y = cy0; y <= cy1; ++y) {
      for (std::size_t x = cx0; x <= cx1; ++x) {
        for (std::uint32_t i : cells_[y * nx_ + x]) {
          if (stamp_[i] != epoch_) {
            stamp_[i] = epoch_;
            f(static_cast<std::size_t>(i));
          }
        }
      }
    }
  }

private:
  std::size_t cell(double v, double origin, double size, std::size_t n) const {
    const double c = std::floor((v - origin) / size);
    if (!(c > 0.0))
      return 0;
    return std::min(static_cast<std::size_t>(c), n - 1);
  }
  std::size_t cell_x(double x) const { return cell(x, x0_, cw_, nx_); }
  std::size_t cell_y(double y) const { return cell(y, y0_, ch_, ny_); }

  double x0_ = 0, y0_ = 0, cw_ = 1, ch_ = 1;
  std::size_t nx_ = 1, ny_ = 1;
  std::vector<std::vector<std::uint32_t>> cells_;
  mutable std::vector<std::uint32_t> stamp_;
  mutable std::uint32_t epoch_ = 0;
};

/// Squares of a family: lower left corner
///   L(tau, s) = base + s * off + tau * (dbase + s * dscale),  side s.
/// The sliding contact (a corner on the touching side) is at
///   track(tau, s) = track0 + tau * (dbase + s * dscale).
struct Family {
  SweepFamily info; ///< in stretched coordinates
  Vec2 base, off, dbase, dscale, track0;
  std::size_t own_edge = kNone; ///< edge that can never block (family A)
  /// Whether tau = 0 / tau = 1 are admissible on their own. For family A the
  /// corner quadrant at an edge endpoint may leave the polygon without any
  /// edge entering it (convex vertex), so the endpoint must be excluded.
  bool allow_start = true;
  bool allow_end = true;
  /// Edges meeting the family's edge at its start / end vertex (family A).
  std::size_t prev_edge = kNone;
  std::size_t next_edge = kNone;
  double priority = 0.0;
};

struct Interval {
  double lo;
  double hi;
};

/// Interval of tau with alpha < beta + tau * gamma < delta (open).
bool solve_open(double alpha, double beta, double gamma, double delta,
                Interval& out) {
  if (gamma == 0.0) {
    if (alpha < beta && beta < delta) {
      out = {-kInf, kInf};
      return true;
    }
    return false;
  }
  double t1 = (alpha - beta) / gamma;
  double t2 = (delta - beta) / gamma;
  if (gamma < 0.0)
    std::swap(t1, t2);
  out = {t1, t2};
  return t1 < t2;
}

/// Positions tau where edge g meets the open square [L, L + (s, s)] with
/// L = L0 + tau * D. Separating axes: x, y and the edge normal.
bool forbidden_interval(const Edge& g, Vec2 L0, Vec2 D, double s,
                        Interval& out) {
  Interval r{-kInf, kInf};
  Interval c{};
  if (!solve_open(g.xmin - s, L0.x, D.x, g.xmax, c))
    return false;
  r = {std::max(r.lo, c.lo), std::min(r.hi, c.hi)};
  if (!solve_open(g.ymin - s, L0.y, D.y, g.ymax, c))
    return false;
  r = {std::max(r.lo, c.lo), std::min(r.hi, c.hi)};
  if (!g.axis_parallel) {
    // Projection of the square's corners onto n: n.L + {0, s nx, s ny, ...}.
    const double px = s * g.n.x;
    const double py = s * g.n.y;
    const double mn = std::min({0.0, px, py, px + py});
    const double mx = std::max({0.0, px, py, px + py});
    if (!solve_open(g.c - mx, dot(g.n, L0), dot(g.n, D), g.c - mn, c))
      return false;
    r = {std::max(r.lo, c.lo), std::min(r.hi, c.hi)};
  }
  out = r;
  return r.lo < r.hi;
}

Ring oriented(Ring ring, bool counterclockwise) {
  ring = normalized(std::move(ring));
  if ((signed_area(ring) > 0.0) != counterclockwise)
    std::reverse(ring.begin(), ring.end());
  return ring;
}

/// Stretched copy with the interior to the left of every edge.
Polygon prepare(const Polygon& polygon, double aspect) {
  auto stretch = [&](Ring ring) {
    for (Vec2& v : ring)
      v.y *= aspect;
    return ring;
  };
  Polygon p;
  p.outer = stretch(oriented(polygon.outer, true));
  for (const Ring& hole : polygon.holes) {
    Ring h = stretch(oriented(hole, false));
    if (h.size() >= 3)
      p.holes.push_back(std::move(h));
  }
  return p;
}

class Searcher {
public:
  Searcher(const Polygon& polygon, double aspect, double precision,
           AxisParallelObserver* observer)
      : aspect_(aspect), precision_(precision), observer_(observer) {
    std::vector<Ring> rings;
    rings.push_back(stretch(oriented(polygon.outer, true)));
    for (const Ring& hole : polygon.holes)
      rings.push_back(stretch(oriented(hole, false)));
    stretched_.outer = rings.front();
    stretched_.holes.assign(rings.begin() + 1, rings.end());
    for (const Ring& ring : rings) {
      if (ring.size() < 3)
        continue;
      const BoundingBox box = bounding_box(ring);
      extent_ = std::max({extent_, box.width(), box.height()});
      for (std::size_t i = 0; i < ring.size(); ++i)
        edges_.push_back(make_edge(ring[i], ring[(i + 1) % ring.size()]));
    }
    for (const Ring& ring : rings)
      if (ring.size() >= 3)
        add_families(ring);
    std::stable_sort(families_.begin(), families_.end(),
                     [](const Family& a, const Family& b) {
                       return a.priority > b.priority;
                     });
  }

  /// Search all families; updates best_size / best_square (stretched).
  void run(double& best_size, Rectangle& best_square) {
    if (edges_.empty())
      return;
    const EdgeGrid grid(edges_);
    grid_ = &grid;
    for (const Family& f : families_)
      search(f, best_size, best_square);
    grid_ = nullptr;
  }

  Vec2 unstretch(Vec2 v) const { return {v.x, v.y / aspect_}; }

  Rectangle unstretch(const Rectangle& r) const {
    Rectangle out;
    for (std::size_t i = 0; i < 4; ++i)
      out.corners[i] = unstretch(r.corners[i]);
    return out;
  }

private:
  Ring stretch(Ring ring) const {
    for (Vec2& v : ring)
      v.y *= aspect_;
    return ring;
  }

  /// Edges were added ring by ring in the same order, so the running
  /// own_edge_index_ matches the edge (ring[i], ring[i + 1]).
  void add_families(const Ring& ring) {
    const std::size_t n = ring.size();
    ring_first_edge_ = own_edge_index_;
    ring_size_ = n;
    for (std::size_t i = 0; i < n; ++i) {
      const Vec2 u = ring[(i + n - 1) % n];
      const Vec2 v = ring[i];
      const Vec2 w = ring[(i + 1) % n];
      add_edge_families(u, v, w, ring[(i + 2) % n]);
      add_vertex_families(u, v, w);
    }
  }

  /// True if the open quadrant at v spanned by the rays (sx, 0) and (0, sy)
  /// lies inside the interior cone at v (ring u -> v -> w, interior left).
  static bool quadrant_in_cone(Vec2 u, Vec2 v, Vec2 w, int sx, int sy) {
    if (orientation(u, v, w) == Orientation::clockwise)
      return true; // reflex: the cone contains each incident half-plane
    // Convex or straight: the cone is the intersection of the half-planes
    // left of both edges; both rays must lie in their closures (exact: the
    // cross products with axis rays are sign flips of coordinates).
    const Vec2 rays[2] = {{static_cast<double>(sx), 0.0},
                          {0.0, static_cast<double>(sy)}};
    for (const Vec2 d : {v - u, w - v})
      for (const Vec2 ray : rays)
        if (cross(d, ray) < 0.0)
          return false;
    return true;
  }

  /// Family A: a corner slides along edge (a, b); interior is to the left.
  /// u precedes a and w follows b on the ring.
  void add_edge_families(Vec2 u, Vec2 a, Vec2 b, Vec2 w) {
    const Vec2 d = b - a;
    // Corner directions pointing into the interior half-plane: the square
    // extends by (sx, sy) * s from the corner; n = (-d.y, d.x).
    const int nx = (d.y < 0) - (d.y > 0);
    const int ny = (d.x > 0) - (d.x < 0);
    const std::size_t own = own_edge_index_++;
    const std::size_t local = own - ring_first_edge_;
    const std::size_t prev =
        ring_first_edge_ + (local + ring_size_ - 1) % ring_size_;
    const std::size_t next = ring_first_edge_ + (local + 1) % ring_size_;
    for (int sx : {-1, 1}) {
      if (nx != 0 && sx != nx)
        continue;
      for (int sy : {-1, 1}) {
        if (ny != 0 && sy != ny)
          continue;
        Family f;
        f.info.kind = SweepFamily::Kind::edge_corner;
        f.info.edge = Segment(a, b);
        // Touching corner: the square lies at (+sx, +sy) of it.
        f.info.which = sx > 0 ? (sy > 0 ? 0 : 3) : (sy > 0 ? 1 : 2);
        f.base = a;
        f.off = {sx < 0 ? -1.0 : 0.0, sy < 0 ? -1.0 : 0.0};
        f.dbase = d;
        f.dscale = {0.0, 0.0};
        f.track0 = a;
        f.own_edge = own;
        f.allow_start = quadrant_in_cone(u, a, b, sx, sy);
        f.allow_end = quadrant_in_cone(a, b, w, sx, sy);
        f.prev_edge = prev;
        f.next_edge = next;
        f.priority = length(d);
        f.info.id = families_.size();
        families_.push_back(f);
      }
    }
  }

  /// Family B: the square slides along a side past reflex vertex v.
  void add_vertex_families(Vec2 u, Vec2 v, Vec2 w) {
    if (orientation(u, v, w) != Orientation::clockwise)
      return; // only reflex vertices (interior is to the left)
    const Vec2 d_in = v - u;
    const Vec2 d_out = w - v;
    // Inward normal of the touching side, and the square layout.
    struct Side {
      Vec2 normal, off, dscale;
    };
    const Side sides[4] = {
        {{1, 0}, {0, 0}, {0, -1}},  // left side touches v
        {{-1, 0}, {-1, 0}, {0, -1}}, // right side
        {{0, 1}, {0, 0}, {-1, 0}},  // bottom side
        {{0, -1}, {0, -1}, {-1, 0}}, // top side
    };
    for (int k = 0; k < 4; ++k) {
      const Vec2 nrm = sides[k].normal;
      // The square must open towards the interior cone at v (reflex cone:
      // union of the half-planes left of both incident edges).
      if (!(cross(d_in, nrm) > 0.0 || cross(d_out, nrm) > 0.0))
        continue;
      Family f;
      f.info.kind = SweepFamily::Kind::vertex_side;
      f.info.vertex = v;
      f.info.which = k;
      f.base = v;
      f.off = sides[k].off;
      f.dbase = {0.0, 0.0};
      f.dscale = sides[k].dscale;
      f.track0 = v;
      f.priority = 0.5 * (length(d_in) + length(d_out));
      f.info.id = families_.size();
      families_.push_back(f);
    }
  }

  struct ProbeResult {
    bool feasible = false;
    double tau = 0.0;
  };

  static Vec2 lower_left(const Family& f, double s, double tau) {
    return f.base + f.off * s + (f.dbase + f.dscale * s) * tau;
  }

  static Rectangle square(const Family& f, double s, double tau) {
    const Vec2 l = lower_left(f, s, tau);
    return Rectangle{{{l, {l.x + s, l.y}, {l.x + s, l.y + s}, {l.x, l.y + s}}}};
  }

  ProbeResult probe(const Family& f, double s) {
    const Vec2 L0 = f.base + f.off * s;
    const Vec2 D = f.dbase + f.dscale * s;
    const double xlo = std::min(L0.x, L0.x + D.x);
    const double xhi = std::max(L0.x, L0.x + D.x) + s;
    const double ylo = std::min(L0.y, L0.y + D.y);
    const double yhi = std::max(L0.y, L0.y + D.y) + s;

    intervals_.clear();
    grid_->query(xlo, ylo, xhi, yhi, [&](std::size_t i) {
      if (i == f.own_edge)
        return;
      const Edge& g = edges_[i];
      if (g.xmax <= xlo || g.xmin >= xhi || g.ymax <= ylo || g.ymin >= yhi)
        return;
      Interval iv{};
      if (!forbidden_interval(g, L0, D, s, iv))
        return;
      // At an inadmissible endpoint the adjacent edge provably blocks every
      // position right after it (its exact interval starts at or before the
      // endpoint); snap rounding errors so no sliver of a gap survives.
      constexpr double snap = 1e-9;
      if (i == f.prev_edge && !f.allow_start && iv.lo < snap)
        iv.lo = -kInf;
      if (i == f.next_edge && !f.allow_end && iv.hi > 1.0 - snap)
        iv.hi = kInf;
      if (iv.hi > 0.0 && iv.lo < 1.0)
        intervals_.push_back(iv);
    });
    std::sort(intervals_.begin(), intervals_.end(),
              [](const Interval& a, const Interval& b) { return a.lo < b.lo; });

    // Sweep for uncovered points of [0, 1]; keep the widest gap.
    ProbeResult result;
    double widest = -1.0;
    double cur = 0.0;
    auto gap = [&](double from, double to) {
      if (from == to && ((from == 0.0 && !f.allow_start) ||
                         (from == 1.0 && !f.allow_end)))
        return; // an inadmissible endpoint on its own
      if (to - from > widest) {
        widest = to - from;
        result.tau = from + (to - from) / 2.0;
      }
    };
    for (const Interval& iv : intervals_) {
      if (iv.lo >= cur)
        gap(cur, std::min(iv.lo, 1.0));
      cur = std::max(cur, iv.hi);
      if (cur > 1.0)
        break;
    }
    if (cur <= 1.0)
      gap(cur, 1.0);
    result.feasible = widest >= 0.0;

    if (observer_) {
      const Vec2 t0 = f.track0;
      auto track = [&](double tau) { return unstretch(t0 + D * tau); };
      // Report the union of the (sorted) intervals, clipped to [0, 1].
      std::vector<Segment> blocked;
      for (std::size_t i = 0; i < intervals_.size();) {
        double lo = intervals_[i].lo;
        double hi = intervals_[i].hi;
        for (++i; i < intervals_.size() && intervals_[i].lo < hi; ++i)
          hi = std::max(hi, intervals_[i].hi);
        blocked.emplace_back(track(std::max(lo, 0.0)),
                             track(std::min(hi, 1.0)));
      }
      std::optional<Rectangle> r;
      if (result.feasible)
        r = unstretch(square(f, s, result.tau));
      observer_->probe(s, Segment(track(0.0), track(1.0)), blocked, r);
    }
    return result;
  }

  void search(const Family& f, double& best_size, Rectangle& best_square) {
    if (observer_) {
      SweepFamily info = f.info;
      info.edge = Segment(unstretch(info.edge.start()),
                          unstretch(info.edge.target()));
      info.vertex = unstretch(info.vertex);
      observer_->begin_family(info);
    }
    // Lower end of the search: beat the current best. Without a best yet,
    // start at a fraction of the extent and halve until feasible.
    double lo = best_size > 0.0 ? best_size * (1.0 + 4.0 * precision_)
                                : extent_ / 64.0;
    ProbeResult p = probe(f, lo);
    while (!p.feasible && best_size == 0.0 && lo > extent_ * 1e-12) {
      lo /= 2.0;
      p = probe(f, lo);
    }
    if (!p.feasible) {
      if (observer_)
        observer_->reject_family(best_size);
      return;
    }
    double tau = p.tau;
    // Exponential search for an infeasible size (a square inside the polygon
    // cannot be larger than its extent), then bisection.
    double hi = lo;
    while (true) {
      hi = std::min(hi * 2.0, extent_ * 1.000001);
      p = probe(f, hi);
      if (!p.feasible)
        break;
      lo = hi;
      tau = p.tau;
      if (hi >= extent_)
        break; // numerically degenerate; keep what we have
    }
    while (hi - lo > precision_ * hi) {
      const double mid = lo + (hi - lo) / 2.0;
      if (mid <= lo || mid >= hi)
        break;
      p = probe(f, mid);
      if (p.feasible) {
        lo = mid;
        tau = p.tau;
      } else {
        hi = mid;
      }
    }
    Rectangle r = square(f, lo, tau);
    if (observer_)
      observer_->family_result(unstretch(r));
    if (lo > best_size && certify(r, lo)) {
      best_size = lo;
      best_square = r;
      if (observer_)
        observer_->new_best(unstretch(r));
    }
  }

  /// Exact check against the (stretched) polygon. Rounding-level violations
  /// are repaired by shrinking about the centre; anything worse is refused,
  /// so a numerically broken candidate can never prune correct ones.
  bool certify(Rectangle& r, double& size) const {
    if (contains(stretched_, r))
      return true;
    const double factor = containment_factor(stretched_, r);
    if (factor < 1.0 - 1e-9)
      return false;
    const Vec2 c = r.center();
    for (Vec2& v : r.corners)
      v = c + (v - c) * factor;
    size *= factor;
    return true;
  }

  double aspect_;
  double precision_;
  Polygon stretched_;
  std::size_t ring_first_edge_ = 0;
  std::size_t ring_size_ = 0;
  AxisParallelObserver* observer_;
  double extent_ = 0.0;
  std::vector<Edge> edges_;
  std::vector<Family> families_;
  std::size_t own_edge_index_ = 0;
  const EdgeGrid* grid_ = nullptr;
  std::vector<Interval> intervals_;
};

} // namespace

Polygon detail::prepare_stretched(const Polygon& polygon, double aspect) {
  return prepare(polygon, aspect);
}

std::optional<Rectangle>
largest_axis_parallel_rectangle(const MultiPolygon& polygons,
                                const AxisParallelOptions& options) {
  if (!(options.aspect_ratio > 0.0) || !std::isfinite(options.aspect_ratio))
    throw std::invalid_argument("aspect_ratio must be positive and finite");
  if (!(options.relative_precision > 0.0) || options.relative_precision >= 1.0)
    throw std::invalid_argument("relative_precision must be in (0, 1)");

  double best_size = 0.0;
  std::optional<Rectangle> best;
  for (const Polygon& polygon : polygons) {
    if (polygon.outer.size() < 3)
      continue;
    if (options.observer)
      options.observer->begin_polygon(polygon);
    const double before = best_size;
    Rectangle square;
    if (options.method == AxisParallelMethod::divide_and_conquer) {
      detail::divide_and_conquer_square(
          prepare(polygon, options.aspect_ratio), options.aspect_ratio,
          options.relative_precision, options.observer, best_size, square);
    } else {
      Searcher searcher(polygon, options.aspect_ratio,
                        options.relative_precision, options.observer);
      searcher.run(best_size, square);
    }
    if (best_size > before) {
      Rectangle r;
      for (std::size_t i = 0; i < 4; ++i)
        r.corners[i] = {square.corners[i].x,
                        square.corners[i].y / options.aspect_ratio};
      // Constructions are rounded: certify with exact predicates and shrink
      // about the centre in the (rare) case of a rounding-level violation.
      if (!contains(polygon, r)) {
        const double factor = containment_factor(polygon, r);
        const Vec2 c = r.center();
        for (Vec2& v : r.corners)
          v = c + (v - c) * factor;
      }
      best = r;
    }
  }
  if (best && !(best->area() > 0.0))
    return std::nullopt;
  return best;
}

std::optional<Rectangle>
largest_axis_parallel_rectangle(const Polygon& polygon,
                                const AxisParallelOptions& options) {
  return largest_axis_parallel_rectangle(MultiPolygon{polygon}, options);
}

std::optional<Rectangle>
largest_axis_parallel_rectangle_free_aspect(const MultiPolygon& polygons,
                                           AxisParallelObserver* observer) {
  double best_area = 0.0;
  std::optional<Rectangle> best;
  detail::DcOptions options;
  options.free_aspect = true;
  for (const Polygon& polygon : polygons) {
    if (polygon.outer.size() < 3)
      continue;
    if (observer)
      observer->begin_polygon(polygon);
    const double before = best_area;
    Rectangle r;
    detail::divide_and_conquer_square(prepare(polygon, 1.0), 1.0, 1e-12,
                                      observer, best_area, r, nullptr,
                                      options);
    if (best_area > before) {
      // Certified inside the solver; re-check against the input polygon.
      if (!contains(polygon, r)) {
        const double factor = containment_factor(polygon, r);
        const Vec2 c = r.center();
        for (Vec2& v : r.corners)
          v = c + (v - c) * factor;
      }
      best = r;
    }
  }
  if (best && !(best->area() > 0.0))
    return std::nullopt;
  return best;
}

std::optional<Rectangle>
largest_axis_parallel_rectangle_free_aspect(const Polygon& polygon,
                                           AxisParallelObserver* observer) {
  return largest_axis_parallel_rectangle_free_aspect(MultiPolygon{polygon},
                                                    observer);
}

} // namespace lers
