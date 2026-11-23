#pragma once

// Internal: exact certification of constructed rectangles.

#include <optional>

#include "lers/geometry/containment.hpp"
#include "lers/geometry/polygon.hpp"
#include "lers/geometry/rectangle.hpp"

namespace lers::detail {

/// The rectangle, shrunk about its centre if necessary, such that exactly the
/// returned coordinates lie within the polygon; nullopt if none does.
/// (Scaling by 1 is not the identity in floating point, so a rectangle is
/// only rescaled when it is not contained, and every result is re-checked.)
inline std::optional<Rectangle> certified(const Polygon& polygon,
                                          Rectangle r) {
  auto shrink = [](Rectangle q, double f) {
    const Vec2 c = q.center();
    for (Vec2& v : q.corners)
      v = c + (v - c) * f;
    return q;
  };
  if (contains(polygon, r))
    return r;
  // Usually a rounding-level overhang: try small shrinks before bisecting.
  for (double f : {1.0 - 1e-13, 1.0 - 1e-11, 1.0 - 1e-9}) {
    const Rectangle q = shrink(r, f);
    if (contains(polygon, q))
      return q;
  }
  for (int attempt = 0; attempt < 4; ++attempt) {
    const double f = containment_factor(polygon, r);
    if (!(f > 0.0))
      return std::nullopt;
    r = shrink(r, f);
    if (contains(polygon, r))
      return r;
  }
  return std::nullopt;
}

} // namespace lers::detail
