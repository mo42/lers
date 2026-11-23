#pragma once

#include "lers/geometry/vec2.hpp"

namespace lers {

enum class Orientation : int {
  clockwise = -1,
  collinear = 0,
  counterclockwise = 1,
};

/// Fast, non-robust orientation determinant det(b - a, c - a).
/// Positive if a, b, c are in counterclockwise order.
double orient2d_fast(Vec2 a, Vec2 b, Vec2 c);

/// Exact orientation of the triangle (a, b, c) for the given double inputs.
///
/// Uses a floating-point filter (Shewchuk's error bound) and falls back to
/// exact expansion arithmetic only when the filter cannot certify the sign.
/// The result is the sign of the *exact* real-valued determinant, i.e. it is
/// never wrong because of rounding.
Orientation orientation(Vec2 a, Vec2 b, Vec2 c);

/// Integer sign of orientation(): -1, 0, +1.
inline int orientation_sign(Vec2 a, Vec2 b, Vec2 c) {
  return static_cast<int>(orientation(a, b, c));
}

/// Exact test whether p lies on the closed segment [a, b].
bool on_segment(Vec2 a, Vec2 b, Vec2 p);

/// Exact test whether the closed segments [a, b] and [c, d] share at least one
/// point (touching and collinear overlap count as intersection).
bool segments_intersect(Vec2 a, Vec2 b, Vec2 c, Vec2 d);

/// Exact test whether the segments [a, b] and [c, d] cross at a single point
/// interior to both of them.
bool segments_cross_properly(Vec2 a, Vec2 b, Vec2 c, Vec2 d);

} // namespace lers
