#pragma once

#include <cstddef>
#include <vector>

#include "lers/geometry/segment.hpp"
#include "lers/geometry/vec2.hpp"

namespace lers {

/// A closed polygonal chain stored *open*: the last vertex is connected back
/// to the first one and is not repeated.
using Ring = std::vector<Vec2>;

/// A polygon with an outer boundary and any number of holes.
struct Polygon {
  Ring outer;
  std::vector<Ring> holes;
};

using MultiPolygon = std::vector<Polygon>;

struct BoundingBox {
  Vec2 min;
  Vec2 max;
  constexpr double width() const { return max.x - min.x; }
  constexpr double height() const { return max.y - min.y; }
};

enum class Location { outside, boundary, inside };

/// i-th edge of a ring, from ring[i] to ring[(i + 1) % n].
inline Segment edge(const Ring& ring, std::size_t i) {
  return Segment(ring[i], ring[(i + 1) % ring.size()]);
}

/// Call f(Segment) for every edge of the ring.
template <class F> void for_each_edge(const Ring& ring, F&& f) {
  for (std::size_t i = 0; i < ring.size(); ++i)
    f(edge(ring, i));
}

/// All rings of the polygon, the outer ring first.
std::vector<Ring> rings(const Polygon& polygon);

/// Total number of vertices over all rings.
std::size_t vertex_count(const Polygon& polygon);

/// Shoelace formula; positive for counterclockwise rings.
double signed_area(const Ring& ring);

/// Area of the outer ring minus the holes.
double area(const Polygon& polygon);

BoundingBox bounding_box(const Ring& ring);
BoundingBox bounding_box(const Polygon& polygon);

/// Remove a repeated closing vertex and consecutive duplicate vertices.
Ring normalized(Ring ring);

/// Exact point location with respect to a ring (even-odd rule).
Location locate(Vec2 p, const Ring& ring);

/// Exact point location with respect to a polygon with holes. Points on a
/// hole boundary are reported as `boundary`.
Location locate(Vec2 p, const Polygon& polygon);

/// Closed containment: inside or on the boundary.
inline bool contains(const Ring& ring, Vec2 p) {
  return locate(p, ring) != Location::outside;
}

} // namespace lers
