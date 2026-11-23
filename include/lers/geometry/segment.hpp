#pragma once

#include <limits>

#include "lers/geometry/predicates.hpp"
#include "lers/geometry/vec2.hpp"

namespace lers {

/// A directed segment from start() to target(), which also stands for its
/// supporting line.
///
/// Methods named `line_*` operate on the supporting (infinite) lines and are
/// numeric constructions. Side tests (`is_left`, `same_side`) are exact.
class Segment {
public:
  /// Absolute tolerance of approx_contains(); matches earlier versions.
  static constexpr double default_tolerance =
      64.0 * std::numeric_limits<double>::epsilon();

  constexpr Segment() = default;
  constexpr Segment(Vec2 start, Vec2 target) : start_(start), target_(target) {}

  constexpr Vec2 start() const { return start_; }
  constexpr Vec2 target() const { return target_; }
  constexpr Vec2 dir() const { return target_ - start_; }

  /// Point at parameter a: start + a * dir.
  constexpr Vec2 at(double a) const { return start_ + dir() * a; }

  double length() const { return lers::length(start_ - target_); }

  constexpr bool has_endpoint(Vec2 v) const {
    return v == start_ || v == target_;
  }

  /// Parameter on this segment where the supporting lines of this and other
  /// intersect. Non-finite if the lines are parallel.
  double line_intersection_parameter(const Segment& other) const {
    const double det_m = cross(other.dir(), -dir());
    const double det_r = cross(other.dir(), start_ - other.start_);
    return det_r / det_m;
  }

  /// Intersection point of the supporting lines.
  Vec2 line_intersection(const Segment& other) const {
    return at(line_intersection_parameter(other));
  }

  /// True if the supporting line of `other` meets this (closed) segment,
  /// computed numerically via the intersection parameter.
  bool meets_line_of(const Segment& other) const {
    const double a = line_intersection_parameter(other);
    return 0.0 <= a && a <= 1.0;
  }

  /// Exact: v lies strictly to the left of the directed supporting line.
  bool is_left(Vec2 v) const {
    return orientation(start_, target_, v) == Orientation::counterclockwise;
  }

  /// Exact: both endpoints of other get the same is_left() answer.
  bool same_side(const Segment& other) const {
    return is_left(other.start_) == is_left(other.target_);
  }

  /// Approximate test whether v lies on the closed segment, using an
  /// *absolute* tolerance on the cross product (semantics of earlier versions).
  bool approx_contains(Vec2 v, double tolerance = default_tolerance) const;

private:
  Vec2 start_{};
  Vec2 target_{};
};

/// Numeric (parametric) test: each segment meets the other's supporting line.
/// Kept for compatibility; prefer the exact lers::segments_intersect().
inline bool segments_meet_parametric(const Segment& a, const Segment& b) {
  return a.meets_line_of(b) && b.meets_line_of(a);
}

inline bool segments_intersect(const Segment& a, const Segment& b) {
  return segments_intersect(a.start(), a.target(), b.start(), b.target());
}

} // namespace lers
