#pragma once

#include <array>
#include <ostream>

#include "lers/geometry/vec2.hpp"

namespace lers {

/// A (possibly rotated) rectangle given by its four corners in boundary order.
struct Rectangle {
  std::array<Vec2, 4> corners{};

  double width() const { return distance(corners[0], corners[1]); }
  double height() const { return distance(corners[1], corners[2]); }
  double area() const { return width() * height(); }
  Vec2 center() const { return (corners[0] + corners[2]) * 0.5; }
};

inline std::ostream& operator<<(std::ostream& os, const Rectangle& r) {
  return os << '[' << r.corners[0] << ", " << r.corners[1] << ", "
            << r.corners[2] << ", " << r.corners[3] << ']';
}

} // namespace lers
