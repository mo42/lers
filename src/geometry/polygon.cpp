#include "lers/geometry/polygon.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "lers/geometry/predicates.hpp"

namespace lers {

std::vector<Ring> rings(const Polygon& polygon) {
  std::vector<Ring> result;
  result.reserve(polygon.holes.size() + 1);
  result.push_back(polygon.outer);
  result.insert(result.end(), polygon.holes.begin(), polygon.holes.end());
  return result;
}

std::size_t vertex_count(const Polygon& polygon) {
  std::size_t n = polygon.outer.size();
  for (const Ring& hole : polygon.holes)
    n += hole.size();
  return n;
}

double signed_area(const Ring& ring) {
  double twice_area = 0.0;
  for (std::size_t i = 0, n = ring.size(); i < n; ++i)
    twice_area += cross(ring[i], ring[(i + 1) % n]);
  return twice_area / 2.0;
}

double area(const Polygon& polygon) {
  double a = std::fabs(signed_area(polygon.outer));
  for (const Ring& hole : polygon.holes)
    a -= std::fabs(signed_area(hole));
  return a;
}

BoundingBox bounding_box(const Ring& ring) {
  constexpr double inf = std::numeric_limits<double>::infinity();
  BoundingBox box{{inf, inf}, {-inf, -inf}};
  for (Vec2 v : ring) {
    box.min.x = std::min(box.min.x, v.x);
    box.min.y = std::min(box.min.y, v.y);
    box.max.x = std::max(box.max.x, v.x);
    box.max.y = std::max(box.max.y, v.y);
  }
  return box;
}

BoundingBox bounding_box(const Polygon& polygon) {
  // Holes lie inside the outer ring, but be defensive about invalid input.
  BoundingBox box = bounding_box(polygon.outer);
  for (const Ring& hole : polygon.holes) {
    const BoundingBox h = bounding_box(hole);
    box.min.x = std::min(box.min.x, h.min.x);
    box.min.y = std::min(box.min.y, h.min.y);
    box.max.x = std::max(box.max.x, h.max.x);
    box.max.y = std::max(box.max.y, h.max.y);
  }
  return box;
}

Ring normalized(Ring ring) {
  ring.erase(std::unique(ring.begin(), ring.end()), ring.end());
  while (ring.size() > 1 && ring.front() == ring.back())
    ring.pop_back();
  return ring;
}

Location locate(Vec2 p, const Ring& ring) {
  bool inside = false;
  for (std::size_t i = 0, n = ring.size(); i < n; ++i) {
    const Vec2 a = ring[i];
    const Vec2 b = ring[(i + 1) % n];
    if (on_segment(a, b, p))
      return Location::boundary;
    // Edge straddles the horizontal line through p (half-open rule).
    if ((a.y > p.y) != (b.y > p.y)) {
      // The crossing is to the right of p iff p is left of the upward edge.
      const Orientation o = orientation(a, b, p);
      if (b.y > a.y ? o == Orientation::counterclockwise
                    : o == Orientation::clockwise)
        inside = !inside;
    }
  }
  return inside ? Location::inside : Location::outside;
}

Location locate(Vec2 p, const Polygon& polygon) {
  const Location outer = locate(p, polygon.outer);
  if (outer != Location::inside)
    return outer;
  for (const Ring& hole : polygon.holes) {
    const Location h = locate(p, hole);
    if (h == Location::boundary)
      return Location::boundary;
    if (h == Location::inside)
      return Location::outside;
  }
  return Location::inside;
}

} // namespace lers
