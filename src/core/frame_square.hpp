#pragma once

// Internal: a square living in a locally transformed coordinate frame.
// From an earlier version of the library (`rot_square`).

#include <array>
#include <vector>

#include "lers/geometry/polygon.hpp"
#include "lers/geometry/rectangle.hpp"
#include "lers/geometry/segment.hpp"
#include "lers/geometry/vec2.hpp"

namespace lers::detail {

/// Map v into the frame: translate, rotate clockwise by `angle`, scale
/// component-wise, rotate back and undo the translation.
inline Vec2 frame_transform(Vec2 v, Vec2 translation, Vec2 scale,
                            double angle) {
  Vec2 u = rotate_cw(v + translation, angle);
  u.x *= scale.x;
  u.y *= scale.y;
  return rotate_ccw(u, angle) - translation;
}

inline Segment frame_transform(const Segment& s, Vec2 translation, Vec2 scale,
                               double angle) {
  return {frame_transform(s.start(), translation, scale, angle),
          frame_transform(s.target(), translation, scale, angle)};
}

/// A square given by four corners in boundary order. Corners are expressed in
/// the frame (translation, scale, angle) of the instance it was computed in.
struct FrameSquare {
  std::array<Vec2, 4> corners{};
  /// Side length (distance corner 0 -> corner 1); 0 marks "no square".
  double size = 0.0;
  double angle = 0.0;
  Vec2 translation{};
  Vec2 scale{1.0, 1.0};

  FrameSquare() = default;
  /// The four points must be given in boundary order.
  FrameSquare(Vec2 p, Vec2 q, Vec2 r, Vec2 s)
      : corners{p, q, r, s}, size(distance(p, q)) {}

  bool operator<(const FrameSquare& o) const { return size < o.size; }
  bool operator>(const FrameSquare& o) const { return size > o.size; }

  /// Relative tolerance of the approximate tests below: penetrations and
  /// distances below `touch_tolerance * size` count as touching. Results are
  /// certified exactly afterwards (see rotated.cpp).
  static constexpr double touch_tolerance = 1e-9;

  /// p lies in the open interior (shrunk by the touch tolerance). Points on
  /// the boundary are outside, independent of the corner orientation; a
  /// degenerate square contains nothing.
  bool contains(Vec2 p) const;

  /// The closed segment meets the open interior (shrunk by the touch
  /// tolerance). Touching the boundary does not count.
  bool contains(const Segment& l) const;

  /// A corner lies on l or an endpoint of l lies on an edge, up to the touch
  /// tolerance (relative to the square size).
  bool attached(const Segment& l) const;

  /// All corners are finite and the size is positive.
  bool valid() const;

  /// Shrink the square such that l no longer lies inside.
  void adapt(const Segment& l);

  /// Map v into this square's frame.
  Vec2 transform(Vec2 v) const {
    return frame_transform(v, translation, scale, angle);
  }

  /// Map the corners back from the frame into world coordinates.
  void transform_to_world();

  Vec2 mid_point() const { return corners[0] + (corners[2] - corners[0]) * 0.5; }

  Segment edge(int i) const {
    return {corners[static_cast<std::size_t>(i)],
            corners[static_cast<std::size_t>((i + 1) % 4)]};
  }

  Rectangle to_rectangle() const { return Rectangle{corners}; }

  /// The corners scaled by f about the centre.
  Rectangle scaled(double f) const;

private:
  /// Largest corner-anchored sub-square that does not contain p.
  FrameSquare shrink_away_from(Vec2 p, const Segment& l) const;
};

/// Adapt the square to every edge of a ring (edges mapped into its frame).
/// Stops (size 0) as soon as the square is not larger than `min_size`:
/// shrinking only makes it smaller.
void adapt(FrameSquare& s, const Ring& ring, double min_size = 0.0);

/// Adapt the square to every edge of all rings.
void adapt(FrameSquare& s, const std::vector<Ring>& rings,
           double min_size = 0.0);

} // namespace lers::detail
