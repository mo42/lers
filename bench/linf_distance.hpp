// L-infinity distance helpers shared by the baselines.
#pragma once

#include <algorithm>
#include <cmath>
#include <utility>

#include "lers/geometry/vec2.hpp"

namespace lers::bench {

/// L-infinity distance from p to the segment ab and the parameter t in
/// [0, 1] of a nearest point. The distance along the segment is convex and
/// piecewise linear in t, so its minimum is at an end or at a kink.
inline std::pair<double, double> linf_to_segment(Vec2 p, Vec2 a, Vec2 b) {
  const Vec2 d = b - a;
  const Vec2 o = a - p;
  auto value = [&](double t) {
    return std::max(std::abs(o.x + t * d.x), std::abs(o.y + t * d.y));
  };
  double best_t = 0.0;
  double best = value(0.0);
  auto consider = [&](double t) {
    if (!(t >= 0.0 && t <= 1.0))
      return;
    const double v = value(t);
    if (v < best) {
      best = v;
      best_t = t;
    }
  };
  consider(1.0);
  if (d.x != 0.0)
    consider(-o.x / d.x);
  if (d.y != 0.0)
    consider(-o.y / d.y);
  if (d.x - d.y != 0.0)
    consider((o.y - o.x) / (d.x - d.y));
  if (d.x + d.y != 0.0)
    consider(-(o.x + o.y) / (d.x + d.y));
  return {best, best_t};
}

} // namespace lers::bench
