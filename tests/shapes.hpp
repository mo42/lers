#pragma once

// Test polygons shared by several test files.

#include <cmath>
#include <numbers>

#include "lers/geometry/polygon.hpp"

namespace shapes {

inline lers::Ring rect(double x0, double y0, double x1, double y1) {
  return {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}};
}

/// Regular n-gon with circumradius r.
inline lers::Ring regular(int n, double r, lers::Vec2 c = {0, 0},
                           double phase = 0.0) {
  lers::Ring ring;
  for (int i = 0; i < n; ++i) {
    const double a = phase + 2.0 * std::numbers::pi * i / n;
    ring.push_back({c.x + r * std::cos(a), c.y + r * std::sin(a)});
  }
  return ring;
}

/// L-shaped polygon: 10x10 square with the upper right 6x6 removed.
inline lers::Polygon l_shape() {
  return {{{0, 0}, {10, 0}, {10, 4}, {4, 4}, {4, 10}, {0, 10}}, {}};
}

/// The irregular 9-gon used by the original test suite.
inline lers::Polygon nonagon() {
  return {{{0, 0}, {2, 0}, {6, 1}, {9, 4}, {9, 8}, {4, 11}, {3, 10}, {2, 8},
           {0, 5}},
          {}};
}

/// 100x100 square with a 20x20 hole in the middle.
inline lers::Polygon frame() {
  return {rect(0, 0, 100, 100), {rect(40, 40, 60, 60)}};
}

/// Five-pointed star (non-convex, many reflex vertices).
inline lers::Polygon star() {
  lers::Ring ring;
  for (int i = 0; i < 10; ++i) {
    const double r = i % 2 == 0 ? 10.0 : 4.0;
    const double a = std::numbers::pi / 2 + std::numbers::pi * i / 5;
    ring.push_back({r * std::cos(a), r * std::sin(a)});
  }
  return {ring, {}};
}

} // namespace shapes
