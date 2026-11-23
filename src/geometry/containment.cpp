#include "lers/geometry/containment.hpp"

#include "lers/geometry/predicates.hpp"

namespace lers {
namespace {

/// +1 for counterclockwise, -1 for clockwise, 0 for degenerate quads.
int quad_orientation(const Rectangle& r) {
  int sign = 0;
  for (int i = 0; i < 4; ++i) {
    const int o = orientation_sign(r.corners[static_cast<std::size_t>(i)],
                                   r.corners[static_cast<std::size_t>((i + 1) % 4)],
                                   r.corners[static_cast<std::size_t>((i + 2) % 4)]);
    if (o == 0 || (sign != 0 && o != sign))
      return 0; // degenerate or not convex
    sign = o;
  }
  return sign;
}

} // namespace

bool meets_interior(const Rectangle& r, const Segment& s) {
  const int orient = quad_orientation(r);
  if (orient == 0)
    return false; // empty interior
  // Separating axis theorem for a segment and an open convex polygon: they
  // are disjoint iff the segment lies in the closed outer half-plane of some
  // edge, or all corners lie in one closed half-plane of the segment's line.
  for (std::size_t i = 0; i < 4; ++i) {
    const Vec2 a = r.corners[i];
    const Vec2 b = r.corners[(i + 1) % 4];
    if (orientation_sign(a, b, s.start()) * orient <= 0 &&
        orientation_sign(a, b, s.target()) * orient <= 0)
      return false;
  }
  if (s.start() == s.target())
    return true; // a point not separated by any edge is interior
  bool any_left = false;
  bool any_right = false;
  for (Vec2 c : r.corners) {
    const int o = orientation_sign(s.start(), s.target(), c);
    any_left = any_left || o > 0;
    any_right = any_right || o < 0;
  }
  return any_left && any_right;
}

bool contains(const Polygon& polygon, const Rectangle& r) {
  if (quad_orientation(r) == 0)
    return false;
  bool edge_inside = false;
  auto check = [&](const Segment& e) {
    edge_inside = edge_inside || meets_interior(r, e);
  };
  for_each_edge(polygon.outer, check);
  for (const Ring& hole : polygon.holes)
    for_each_edge(hole, check);
  if (edge_inside)
    return false;
  // No boundary inside the open rectangle, so its interior lies entirely
  // inside or entirely outside the polygon; the centre decides.
  return locate(r.center(), polygon) == Location::inside;
}

double containment_factor(const Polygon& polygon, const Rectangle& r,
                          double tolerance) {
  auto scaled = [&](double f) {
    const Vec2 c = r.center();
    Rectangle s = r;
    for (Vec2& v : s.corners)
      v = c + (v - c) * f;
    return s;
  };
  if (contains(polygon, r))
    return 1.0;
  double lo = 0.0;
  double hi = 1.0;
  while (hi - lo > tolerance) {
    const double mid = (lo + hi) / 2.0;
    (contains(polygon, scaled(mid)) ? lo : hi) = mid;
  }
  return lo;
}

} // namespace lers
