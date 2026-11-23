#include "lers/geometry/segment.hpp"

#include <algorithm>
#include <cmath>

namespace lers {

bool Segment::approx_contains(Vec2 v, double tolerance) const {
  const Vec2 sv = v - start_;
  const Vec2 tv = v - target_;
  if (std::fabs(cross(sv, tv)) > tolerance)
    return false;
  return v.x >= std::min(start_.x, target_.x) &&
         v.x <= std::max(start_.x, target_.x) &&
         v.y >= std::min(start_.y, target_.y) &&
         v.y <= std::max(start_.y, target_.y);
}

} // namespace lers
