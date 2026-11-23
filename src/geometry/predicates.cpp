// Robust geometric predicates.
//
// The orientation test follows J. R. Shewchuk, "Adaptive Precision
// Floating-Point Arithmetic and Fast Robust Geometric Predicates" (1997):
// a cheap floating-point evaluation is accepted when its magnitude exceeds a
// proven error bound; otherwise the determinant is evaluated exactly with
// floating-point expansions.
//
// Requirements: IEEE-754 binary64 with round-to-nearest, and no contraction
// of a*b+c into FMA (the build passes -ffp-contract=off for this reason).

#include "lers/geometry/predicates.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace lers {
namespace {

// Unit roundoff for binary64: 2^-53.
constexpr double kEpsilon = std::numeric_limits<double>::epsilon() / 2.0;
// Shewchuk's ccwerrboundA.
constexpr double kOrientErrBound = (3.0 + 16.0 * kEpsilon) * kEpsilon;

/// Knuth's TwoSum: a + b == hi + lo exactly.
inline void two_sum(double a, double b, double& hi, double& lo) {
  hi = a + b;
  const double b_virtual = hi - a;
  const double a_virtual = hi - b_virtual;
  const double b_round = b - b_virtual;
  const double a_round = a - a_virtual;
  lo = a_round + b_round;
}

/// a * b == hi + lo exactly (relies on a correctly rounded fma).
inline void two_product(double a, double b, double& hi, double& lo) {
  hi = a * b;
  lo = std::fma(a, b, -hi);
}

/// Exact expansion accumulator. Components are non-overlapping and sorted by
/// increasing magnitude; zero components are eliminated.
template <std::size_t N> class Expansion {
public:
  void add(double b) {
    // Shewchuk's GROW-EXPANSION with zero elimination.
    double q = b;
    std::size_t out = 0;
    for (std::size_t i = 0; i < size_; ++i) {
      double hi = 0.0;
      double lo = 0.0;
      two_sum(q, c_[i], hi, lo);
      q = hi;
      if (lo != 0.0)
        c_[out++] = lo;
    }
    if (q != 0.0)
      c_[out++] = q;
    size_ = out;
  }

  void add_product(double a, double b) {
    double hi = 0.0;
    double lo = 0.0;
    two_product(a, b, hi, lo);
    add(lo);
    add(hi);
  }

  /// Sign of the exact sum: sign of the most significant component.
  int sign() const {
    if (size_ == 0)
      return 0;
    return c_[size_ - 1] > 0.0 ? 1 : -1;
  }

private:
  std::array<double, N> c_{};
  std::size_t size_ = 0;
};

int orient2d_exact_sign(Vec2 a, Vec2 b, Vec2 c) {
  // det(b - a, c - a) expanded into products of the raw inputs:
  //   bx*cy - bx*ay - ax*cy - by*cx + by*ax + ay*cx
  Expansion<16> e;
  e.add_product(b.x, c.y);
  e.add_product(-b.x, a.y);
  e.add_product(-a.x, c.y);
  e.add_product(-b.y, c.x);
  e.add_product(b.y, a.x);
  e.add_product(a.y, c.x);
  return e.sign();
}

inline Orientation to_orientation(int sign) {
  if (sign > 0)
    return Orientation::counterclockwise;
  if (sign < 0)
    return Orientation::clockwise;
  return Orientation::collinear;
}

inline Orientation to_orientation(double det) {
  return to_orientation(det > 0.0 ? 1 : (det < 0.0 ? -1 : 0));
}

} // namespace

double orient2d_fast(Vec2 a, Vec2 b, Vec2 c) {
  return (a.x - c.x) * (b.y - c.y) - (a.y - c.y) * (b.x - c.x);
}

Orientation orientation(Vec2 a, Vec2 b, Vec2 c) {
  const double det_left = (a.x - c.x) * (b.y - c.y);
  const double det_right = (a.y - c.y) * (b.x - c.x);
  const double det = det_left - det_right;

  double det_sum = 0.0;
  if (det_left > 0.0) {
    if (det_right <= 0.0)
      return to_orientation(det);
    det_sum = det_left + det_right;
  } else if (det_left < 0.0) {
    if (det_right >= 0.0)
      return to_orientation(det);
    det_sum = -det_left - det_right;
  } else {
    return to_orientation(det);
  }

  const double err_bound = kOrientErrBound * det_sum;
  if (det >= err_bound || -det >= err_bound)
    return to_orientation(det);

  return to_orientation(orient2d_exact_sign(a, b, c));
}

bool on_segment(Vec2 a, Vec2 b, Vec2 p) {
  if (orientation(a, b, p) != Orientation::collinear)
    return false;
  return std::min(a.x, b.x) <= p.x && p.x <= std::max(a.x, b.x) &&
         std::min(a.y, b.y) <= p.y && p.y <= std::max(a.y, b.y);
}

bool segments_intersect(Vec2 a, Vec2 b, Vec2 c, Vec2 d) {
  const int o1 = orientation_sign(a, b, c);
  const int o2 = orientation_sign(a, b, d);
  const int o3 = orientation_sign(c, d, a);
  const int o4 = orientation_sign(c, d, b);
  if (o1 * o2 < 0 && o3 * o4 < 0)
    return true; // proper crossing
  // Otherwise the segments can only meet at an endpoint lying on the other
  // segment (this also covers collinear overlaps).
  return (o1 == 0 && on_segment(a, b, c)) || (o2 == 0 && on_segment(a, b, d)) ||
         (o3 == 0 && on_segment(c, d, a)) || (o4 == 0 && on_segment(c, d, b));
}

bool segments_cross_properly(Vec2 a, Vec2 b, Vec2 c, Vec2 d) {
  const int o1 = orientation_sign(a, b, c);
  const int o2 = orientation_sign(a, b, d);
  const int o3 = orientation_sign(c, d, a);
  const int o4 = orientation_sign(c, d, b);
  return o1 * o2 < 0 && o3 * o4 < 0;
}

} // namespace lers
