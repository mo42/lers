#include "polylabel_linf.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <vector>

#include "linf_distance.hpp"

namespace lers::bench {
namespace {

struct Cell {
  Vec2 c;
  double h;   // half the cell side
  double d;   // signed L-infinity distance of the centre (> 0 inside)
  double max; // upper bound of the distance within the cell: d + h
  bool operator<(const Cell& o) const { return max < o.max; }
};

/// Signed L-infinity distance to the boundary (positive inside), with the
/// even-odd crossing test of polylabel. O(n).
double signed_distance(Vec2 p, const std::vector<const Ring*>& rings) {
  bool inside = false;
  double best = std::numeric_limits<double>::infinity();
  for (const Ring* ring : rings) {
    const std::size_t k = ring->size();
    for (std::size_t i = 0, j = k - 1; i < k; j = i++) {
      const Vec2 a = (*ring)[i], b = (*ring)[j];
      if ((a.y > p.y) != (b.y > p.y) &&
          p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x)
        inside = !inside;
      best = std::min(best, linf_to_segment(p, a, b).first);
    }
  }
  return inside ? best : -best;
}

} // namespace

std::optional<Rectangle> polylabel_linf_rectangle(const Polygon& input,
                                                  double aspect,
                                                  double epsilon,
                                                  PolylabelStats* stats) {
  Polygon polygon = input;
  for (Vec2& v : polygon.outer)
    v.y *= aspect;
  for (Ring& h : polygon.holes)
    for (Vec2& v : h)
      v.y *= aspect;
  std::vector<const Ring*> rings{&polygon.outer};
  for (const Ring& h : polygon.holes)
    rings.push_back(&h);

  const BoundingBox box = bounding_box(polygon.outer);
  const double size = std::min(box.width(), box.height());
  if (!(size > 0.0))
    return std::nullopt;
  const double extent = std::max(box.width(), box.height());
  std::size_t evaluations = 0;
  auto make = [&](Vec2 c, double h) {
    ++evaluations;
    const double d = signed_distance(c, rings);
    return Cell{c, h, d, d + h};
  };

  std::priority_queue<Cell> queue;
  const double h0 = size / 2.0;
  for (double x = box.min.x; x < box.max.x; x += size)
    for (double y = box.min.y; y < box.max.y; y += size)
      queue.push(make({x + h0, y + h0}, h0));

  // Initial guesses: the area centroid of the outer ring and the box centre.
  Cell best = make((box.min + box.max) * 0.5, 0.0);
  {
    double a = 0.0, cx = 0.0, cy = 0.0;
    const Ring& r = polygon.outer;
    for (std::size_t i = 0, j = r.size() - 1; i < r.size(); j = i++) {
      const double f = r[i].x * r[j].y - r[j].x * r[i].y;
      cx += (r[i].x + r[j].x) * f;
      cy += (r[i].y + r[j].y) * f;
      a += 3.0 * f;
    }
    if (a != 0.0) {
      const Cell centroid = make({cx / a, cy / a}, 0.0);
      if (centroid.d > best.d)
        best = centroid;
    }
  }

  // Refine best-first until no cell can beat the best by more than the
  // relative precision.
  const double min_h = extent * 1e-15;
  while (!queue.empty()) {
    const Cell cell = queue.top();
    queue.pop();
    if (cell.d > best.d)
      best = cell;
    if (best.d > 0.0 && cell.max - best.d <= epsilon * best.d)
      continue;
    if (cell.h <= min_h)
      continue;
    const double h = cell.h / 2.0;
    queue.push(make({cell.c.x - h, cell.c.y - h}, h));
    queue.push(make({cell.c.x + h, cell.c.y - h}, h));
    queue.push(make({cell.c.x - h, cell.c.y + h}, h));
    queue.push(make({cell.c.x + h, cell.c.y + h}, h));
  }
  if (stats)
    stats->cells += evaluations;
  if (!(best.d > 0.0))
    return std::nullopt;
  const double r = best.d;
  const double x0 = best.c.x - r, x1 = best.c.x + r;
  const double y0 = (best.c.y - r) / aspect, y1 = (best.c.y + r) / aspect;
  return Rectangle{{{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}}};
}

} // namespace lers::bench
