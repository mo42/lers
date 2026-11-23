#include "core/frame_square.hpp"

#include <algorithm>
#include <cmath>

#include "lers/geometry/containment.hpp"

namespace lers::detail {

namespace {

double point_segment_distance(Vec2 p, const Segment& s) {
  const Vec2 d = s.target() - s.start();
  const double len2 = dot(d, d);
  double t = len2 > 0.0 ? dot(p - s.start(), d) / len2 : 0.0;
  t = std::clamp(t, 0.0, 1.0);
  return distance(p, s.start() + d * t);
}

} // namespace

Rectangle FrameSquare::scaled(double f) const {
  const Vec2 c = mid_point();
  Rectangle r{corners};
  for (Vec2& v : r.corners)
    v = c + (v - c) * f;
  return r;
}

bool FrameSquare::valid() const {
  if (!(size > 0.0) || !std::isfinite(size))
    return false;
  return std::all_of(corners.begin(), corners.end(), [](Vec2 c) {
    return std::isfinite(c.x) && std::isfinite(c.y);
  });
}

bool FrameSquare::contains(Vec2 p) const {
  return valid() && meets_interior(scaled(1.0 - touch_tolerance), Segment(p, p));
}

bool FrameSquare::contains(const Segment& l) const {
  return valid() && meets_interior(scaled(1.0 - touch_tolerance), l);
}

bool FrameSquare::attached(const Segment& l) const {
  if (!valid())
    return false;
  const double tol = touch_tolerance * size;
  for (Vec2 c : corners)
    if (point_segment_distance(c, l) <= tol)
      return true;
  for (int i = 0; i < 4; ++i) {
    const Segment e = edge(i);
    if (point_segment_distance(l.start(), e) <= tol ||
        point_segment_distance(l.target(), e) <= tol)
      return true;
  }
  return false;
}

FrameSquare FrameSquare::shrink_away_from(Vec2 p, const Segment& l) const {
  FrameSquare best;
  for (std::size_t i = 0; i < 4; ++i) {
    const Segment l1(corners[i], corners[(i + 1) % 4]);
    const Segment l2(corners[i], corners[(i + 3) % 4]);
    const Segment li1(p, p + l2.dir());
    const Segment li2(p, p + l1.dir());
    const Vec2 i1 = l1.line_intersection(li1);
    const Vec2 i2 = l2.line_intersection(li2);
    Vec2 s;
    if (distance(p, i2) > distance(p, i1)) {
      s = perpendicular(p - i2);
    } else {
      s = p - i1;
    }
    Vec2 sp = perpendicular(s);
    if (l1.is_left(l1.start() + s) != l1.is_left(p))
      s *= -1.0;
    if (l2.is_left(l2.start() + sp) != l2.is_left(p))
      sp *= -1.0;
    FrameSquare candidate(corners[i], corners[i] + s, corners[i] + s + sp,
                          corners[i] + sp);
    if (candidate.contains(l))
      candidate.size = 0.0;
    best = std::max(best, candidate);
  }
  return best;
}

void FrameSquare::adapt(const Segment& l) {
  if (!contains(l))
    return;
  FrameSquare best;
  // Squares anchored at a corner whose diagonal ends on l.
  for (std::size_t i = 0; i < 4; ++i) {
    const Segment diagonal(corners[i], corners[(i + 2) % 4]);
    if (l.meets_line_of(diagonal)) {
      const Vec2 ip = l.line_intersection(diagonal);
      const Vec2 hd = (ip - corners[i]) * 0.5;
      const Vec2 hdp = perpendicular(hd);
      FrameSquare candidate(corners[i], corners[i] + hd + hdp, ip,
                            corners[i] + hd - hdp);
      // The edge passes through the far corner but may still cut the square.
      if (candidate.contains(l))
        candidate.size = 0.0;
      best = std::max(best, candidate);
    }
  }
  if (contains(l.start()))
    best = std::max(best, shrink_away_from(l.start(), l));
  if (contains(l.target()))
    best = std::max(best, shrink_away_from(l.target(), l));
  corners = best.corners;
  size = best.size;
}

void FrameSquare::transform_to_world() {
  scale.x = 1.0 / scale.x;
  scale.y = 1.0 / scale.y;
  for (Vec2& c : corners)
    c = transform(c);
}

namespace {

/// The square in world coordinates (slightly larger than the frame test's
/// shrunk square, so the filter never rejects an edge that test accepts),
/// with its bounding box.
struct WorldFilter {
  Rectangle rect{};
  double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0;

  explicit WorldFilter(const FrameSquare& s) {
    FrameSquare w = s;
    w.transform_to_world();
    rect = w.scaled(1.0 - FrameSquare::touch_tolerance / 2.0);
    x0 = x1 = rect.corners[0].x;
    y0 = y1 = rect.corners[0].y;
    for (Vec2 c : rect.corners) {
      x0 = std::min(x0, c.x);
      x1 = std::max(x1, c.x);
      y0 = std::min(y0, c.y);
      y1 = std::max(y1, c.y);
    }
  }

  /// False only if the edge cannot meet the square's interior.
  bool may_meet(const Segment& l) const {
    if (std::max(l.start().x, l.target().x) <= x0 ||
        std::min(l.start().x, l.target().x) >= x1 ||
        std::max(l.start().y, l.target().y) <= y0 ||
        std::min(l.start().y, l.target().y) >= y1)
      return false;
    return meets_interior(rect, l);
  }
};

} // namespace

// Edges are first tested against the square in world coordinates (one
// transform of the square instead of one per edge); only edges that may cross
// it are mapped into its frame and shrink it.
void adapt(FrameSquare& s, const Ring& ring, double min_size) {
  if (!s.valid() || !(s.size > min_size)) {
    s.size = 0.0;
    return;
  }
  WorldFilter filter(s);
  for (std::size_t i = 0; i < ring.size(); ++i) {
    const Segment l = edge(ring, i);
    if (!filter.may_meet(l))
      continue;
    const double before = s.size;
    s.adapt(frame_transform(l, s.translation, s.scale, s.angle));
    if (!s.valid() || !(s.size > min_size)) {
      s.size = 0.0;
      return;
    }
    if (s.size != before)
      filter = WorldFilter(s);
  }
}

void adapt(FrameSquare& s, const std::vector<Ring>& rings, double min_size) {
  for (const Ring& ring : rings) {
    adapt(s, ring, min_size);
    if (!s.valid())
      return;
  }
}

} // namespace lers::detail
