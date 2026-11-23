#include "linf_cgal.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include <CGAL/Segment_Delaunay_graph_Linf_2.h>
#include <CGAL/Segment_Delaunay_graph_Linf_filtered_traits_2.h>
#include <CGAL/Simple_cartesian.h>

#include "lers/geometry/predicates.hpp"
#include "linf_distance.hpp"

namespace lers::bench {
namespace {

using CK = CGAL::Simple_cartesian<double>;
// Polygon edges meet only at shared endpoints.
using Gt = CGAL::Segment_Delaunay_graph_Linf_filtered_traits_without_intersections_2<
    CK, CGAL::Field_with_sqrt_tag>;
using SDG = CGAL::Segment_Delaunay_graph_Linf_2<Gt>;

struct VecHash {
  std::size_t operator()(Vec2 v) const {
    const std::size_t a = std::hash<double>()(v.x);
    const std::size_t b = std::hash<double>()(v.y);
    return a ^ (b + 0x9e3779b97f4a7c15ULL + (a << 6) + (a >> 2));
  }
};

struct Boundary {
  // For every vertex: its predecessor and successor along the boundary,
  // oriented with the interior of the polygon on the left.
  struct Corner {
    Vec2 prev, next;
    bool unique = true;
  };
  std::unordered_map<Vec2, Corner, VecHash> corners;
};

/// Is the open L-infinity disk centred at c, whose nearest boundary point is
/// the vertex v, inside the polygon? It is iff the direction from v to c
/// points into the interior angle at v. Returns -1 if undecided.
int inside_at_vertex(const Boundary::Corner& k, Vec2 v, Vec2 c) {
  const int left_in = orientation_sign(k.prev, v, c);
  const int left_out = orientation_sign(v, k.next, c);
  if (left_in == 0 || left_out == 0)
    return -1;
  const bool convex = orientation_sign(k.prev, v, k.next) > 0;
  return convex ? (left_in > 0 && left_out > 0) : (left_in > 0 || left_out > 0);
}

} // namespace

std::optional<Rectangle> linf_voronoi_rectangle(const Polygon& input,
                                                double aspect,
                                                LinfStats* stats) {
  using clock = std::chrono::steady_clock;
  const auto t0 = clock::now();

  // Stretch, orient (outer counterclockwise, holes clockwise), and collect
  // the sites.
  Polygon polygon = input;
  for (Ring* ring : [&] {
         std::vector<Ring*> r{&polygon.outer};
         for (Ring& h : polygon.holes)
           r.push_back(&h);
         return r;
       }()) {
    for (Vec2& v : *ring)
      v.y *= aspect;
  }
  auto orient = [](Ring& r, bool ccw) {
    if ((signed_area(r) > 0.0) != ccw)
      std::reverse(r.begin(), r.end());
  };
  orient(polygon.outer, true);
  for (Ring& h : polygon.holes)
    orient(h, false);
  // The local inside test below assumes that holes lie in the outer ring;
  // some real inputs have "holes" outside it, which are irrelevant.
  std::erase_if(polygon.holes, [&](const Ring& h) {
    return h.empty() || locate(h.front(), polygon.outer) == Location::outside;
  });

  Boundary boundary;
  std::vector<CK::Point_2> points;
  std::vector<std::pair<std::size_t, std::size_t>> segments;
  auto add_ring = [&](const Ring& r) {
    const std::size_t base = points.size();
    const std::size_t k = r.size();
    for (std::size_t i = 0; i < k; ++i) {
      points.emplace_back(r[i].x, r[i].y);
      segments.emplace_back(base + i, base + (i + 1) % k);
      auto [it, fresh] = boundary.corners.try_emplace(
          r[i], Boundary::Corner{r[(i + k - 1) % k], r[(i + 1) % k]});
      if (!fresh)
        it->second.unique = false;
    }
  };
  add_ring(polygon.outer);
  for (const Ring& h : polygon.holes)
    add_ring(h);

  SDG sdg;
  sdg.insert_segments(points, segments.begin(), segments.end());
  const auto t1 = clock::now();

  // Scan the Voronoi vertices.
  double best_r = 0.0;
  Vec2 best_c{};
  std::size_t located = 0;
  std::size_t count = 0;
  for (auto f = sdg.finite_faces_begin(); f != sdg.finite_faces_end(); ++f) {
    ++count;
    const CK::Point_2 pc = sdg.primal(f);
    const Vec2 c{CGAL::to_double(pc.x()), CGAL::to_double(pc.y())};
    if (!std::isfinite(c.x) || !std::isfinite(c.y))
      continue;
    // Radius and a nearest site.
    double r = std::numeric_limits<double>::infinity();
    Vec2 a{}, b{};
    double t = 0.0;
    bool segment = false;
    for (int i = 0; i < 3; ++i) {
      const auto& site = f->vertex(i)->site();
      if (site.is_point()) {
        const auto p = site.point();
        const Vec2 q{CGAL::to_double(p.x()), CGAL::to_double(p.y())};
        const double d = std::max(std::abs(q.x - c.x), std::abs(q.y - c.y));
        if (d < r) {
          r = d;
          a = q;
          segment = false;
        }
      } else {
        const auto s = site.segment();
        const Vec2 sa{CGAL::to_double(s.source().x()),
                      CGAL::to_double(s.source().y())};
        const Vec2 sb{CGAL::to_double(s.target().x()),
                      CGAL::to_double(s.target().y())};
        const auto [d, ts] = linf_to_segment(c, sa, sb);
        if (d < r) {
          r = d;
          a = sa;
          b = sb;
          t = ts;
          segment = true;
        }
      }
    }
    if (!(r > best_r))
      continue;
    // Inside or outside? Decide from the nearest boundary feature.
    int inside = -1;
    if (segment && t > 0.0 && t < 1.0) {
      // Orient the site like the polygon edge (interior on the left).
      const auto ka = boundary.corners.find(a);
      if (ka != boundary.corners.end() && ka->second.unique) {
        const bool forward = ka->second.next == b;
        const int o = forward ? orientation_sign(a, b, c)
                              : orientation_sign(b, a, c);
        inside = o == 0 ? -1 : (o > 0 ? 1 : 0);
      }
    } else {
      const Vec2 v = segment ? (t <= 0.0 ? a : b) : a;
      const auto k = boundary.corners.find(v);
      if (k != boundary.corners.end() && k->second.unique)
        inside = inside_at_vertex(k->second, v, c);
    }
    if (inside < 0) {
      ++located;
      inside = locate(c, polygon) == Location::inside ? 1 : 0;
    }
    if (inside == 1) {
      best_r = r;
      best_c = c;
    }
  }
  const auto t2 = clock::now();
  if (stats) {
    stats->build_seconds += std::chrono::duration<double>(t1 - t0).count();
    stats->scan_seconds += std::chrono::duration<double>(t2 - t1).count();
    stats->voronoi_vertices += count;
    stats->located += located;
  }
  if (stats && best_r > 0.0) {
    // Self-check by brute force: the chosen disk must be empty and inside.
    double true_r = std::numeric_limits<double>::infinity();
    auto scan = [&](const Ring& ring) {
      for (std::size_t i = 0; i < ring.size(); ++i)
        true_r = std::min(
            true_r,
            linf_to_segment(best_c, ring[i], ring[(i + 1) % ring.size()]).first);
    };
    scan(polygon.outer);
    for (const Ring& h : polygon.holes)
      scan(h);
    stats->check_distance_ratio = best_r / true_r;
    stats->check_inside = locate(best_c, polygon) == Location::inside;
  }
  if (!(best_r > 0.0))
    return std::nullopt;
  const double x0 = best_c.x - best_r, x1 = best_c.x + best_r;
  const double y0 = (best_c.y - best_r) / aspect, y1 = (best_c.y + best_r) / aspect;
  return Rectangle{{{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}}};
}

} // namespace lers::bench
