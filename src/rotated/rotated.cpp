// Algorithm `rr`: approximate largest rotated rectangle (randomized).
//
// From an earlier version of the library. For a rectangle of aspect ratio a, the plane is
// scaled by 1/a along (or across) a reference direction, which turns the
// rectangle into a square. Every sampling round picks three polygon edges and
// evaluates, for all permutations, three families of constructions of a
// square touching all three edges:
//
//  - sliding_point:  one side lies on the first edge's supporting line,
//  - fixed_points:   two sides pass through the closest endpoint pair,
//  - sliding_points: the square inscribed in the triangle of the three lines.
//
// All candidates of a round that beat the current best are shrunk against
// all edges (adapt), largest first, and certified exactly against the polygon
// (shrunk about the centre if they stick out by rounding).
//
// The constructions are those of the earlier version, with its bugs fixed
// (marked "Fix" below).

#include "lers/rotated.hpp"

#include <algorithm>
#include <functional>
#include <cmath>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include "lers/geometry/containment.hpp"
#include "core/certify.hpp"
#include "core/frame_square.hpp"
#include "rotated/exact.hpp"

namespace lers {
namespace {

using detail::frame_transform;
using detail::FrameSquare;
using VecPair = std::pair<Vec2, Vec2>;

/**
 * Return the pair with minimal distance.
 */
VecPair min_pair(const Segment& l, const Segment& m) {
  VecPair pairs[4];
  pairs[0] = VecPair(l.start(), m.start());
  pairs[1] = VecPair(l.start(), m.target());
  pairs[2] = VecPair(l.target(), m.start());
  pairs[3] = VecPair(l.target(), m.target());
  size_t min = 0;
  for (size_t i = 0; i < 4; ++i)
    if (distance(pairs[i].first, pairs[i].second) < distance(pairs[min].first, pairs[min].second))
      min = i;
  return pairs[min];
}

/**
 * Return the distance of the minimal pair.
 */
double min_pair_dist(const Segment& l, const Segment& m) { const VecPair p = min_pair(l, m);
  return distance(p.first, p.second); }

/**
 * Largest square constraint by 3 fixed points
 * return largest square
 * attachment of segments is guaranteed by construction
 */
FrameSquare fixed_points_construction(const Segment& top, const VecPair& pair) {
  Vec2 d = pair.first - pair.second;
  Vec2 perpd = perpendicular(d);
  Segment t1 = Segment(pair.first, pair.first + perpendicular(d));
  Segment t2 = Segment(pair.second, pair.second + perpendicular(d));
  if (top.meets_line_of(t1) && top.meets_line_of(t2)) {
    Vec2 i1 = t1.line_intersection(top);
    Vec2 i2 = t2.line_intersection(top);
    Segment top_line = Segment(i1, i1 + d);
    if (top_line.is_left(i2) == top_line.is_left(pair.first))
      top_line = Segment(i2, i2 + d);
    i1 = t1.line_intersection(top_line);
    if (t1.is_left(i1 + d) != t1.is_left(pair.second))
      d *= -1.0;
    if (top_line.is_left(i1 + perpd) != top_line.is_left(pair.first))
      perpd *= -1.0;
    return FrameSquare(i1, i1 + perpd, i1 + perpd + d, i1 + d);
  } else if (top.meets_line_of(t1)) {
    Vec2 i = t1.line_intersection(top);
    Vec2 p;
    if (t1.is_left(top.start()) == t1.is_left(pair.second)) {
      p = top.start();
    } else {
      p = top.target();
    }
    Segment top_line = Segment(i, i + d);
    if (top_line.is_left(p) == top_line.is_left(pair.first))
      top_line = Segment(p, p + d);
    i = t1.line_intersection(top_line);
    if (t1.is_left(i + d) != t1.is_left(pair.second))
      d *= -1.0;
    if (top_line.is_left(i + perpd) != top_line.is_left(pair.first))
      perpd *= -1.0;
    return FrameSquare(i, i + perpd, i + perpd + d, i + d);
  } else if (top.meets_line_of(t2)) {
    Vec2 i = t2.line_intersection(top);
    Vec2 p;
    if (t2.is_left(top.start()) == t2.is_left(pair.first)) {
      p = top.start();
    } else {
      p = top.target();
    }
    Segment top_line = Segment(i, i + d);
    if (top_line.is_left(p) == top_line.is_left(pair.first))
      top_line = Segment(p, p + d);
    i = t2.line_intersection(top_line);
    if (t2.is_left(i + d) != t2.is_left(pair.first))
      d *= -1.0;
    if (top_line.is_left(i + perpd) != top_line.is_left(pair.second))
      perpd *= -1.0;
    return FrameSquare(i, i + perpd, i + perpd + d, i + d);
  } else {
    if (t1.is_left(top.start()) == t1.is_left(t2.start()) &&
        t2.is_left(top.start()) == t2.is_left(t1.start())) {
      Segment top_line = Segment(top.start(), top.start() + d);
      if (top_line.is_left(top.target()) == top_line.is_left(pair.first))
        top_line = Segment(top.target(), top.target() + d);
      Vec2 i1 = t1.line_intersection(top_line);
      if (t1.is_left(i1 + d) != t1.is_left(pair.second))
        d *= -1.0;
      if (top_line.is_left(i1 + perpd) != top_line.is_left(pair.first))
        perpd *= -1.0;
      return FrameSquare(i1, i1 + perpd, i1 + perpd + d, i1 + d);
    } else {
      return FrameSquare();
    }
  }
}

/**
 * Largest square constraint by 3 fixed points
 *
 * Return largest square
 * Attachment of segments is guaranteed by construction
 * Square contains no segments
 */
FrameSquare fixed_points(const Segment& l, const Segment& m, const Segment& n,
                         const Segment& top, const VecPair& pair) {
  FrameSquare s = fixed_points_construction(top, pair);
  if (s.contains(l.start()) || s.contains(l.target()) || s.contains(m.start()) ||
      s.contains(m.target()) || s.contains(n.start()) || s.contains(n.target()))
    s.size = 0.0;
  if (s.contains(l) || s.contains(m) || s.contains(n))
    s.size = 0.0;
  return s;
}

bool exists_other_side(const Segment& s, Vec2 p, const Segment& l) {
  return s.is_left(p) != s.is_left(l.start()) || s.is_left(p) != s.is_left(l.target());
}

/**
 * Largest square parallel to Segment l
 *
 * p is on the right side of the corner
 * Corner has right angle
 *
 * Return largest square
 * Attachment to p is guaranteed by construction
 */
FrameSquare corner(const Segment& c1, const Segment& c2, Vec2 p) {
  Vec2 i = c1.line_intersection(c2);
  Segment l1 = Segment(p, p + c1.dir());
  Segment l2 = Segment(p, p + c2.dir());
  Vec2 i21 = l2.line_intersection(c1);
  Vec2 i12 = l1.line_intersection(c2);
  if (distance(p, i12) > distance(p, i21)) {
    Vec2 d = i12 - p;
    d = perpendicular(d);
    if (c1.is_left(i + d) != c1.is_left(p))
      d *= -1.0;
    return FrameSquare(i, i21, i21 + d, i + d);
  } else {
    Vec2 d = i21 - p;
    d = perpendicular(d);
    if (c2.is_left(i + d) != c2.is_left(p))
      d *= -1.0;
    return FrameSquare(i, i12, i12 + d, i + d);
  }
}

/**
 * Largest square parallel to Segment l
 *
 * l and s are a corner
 * n is on both sides of s
 * s_side is the side of the corner
 *
 * Return largest square
 * Attachment to n is guaranteed by construction
 */
FrameSquare corner_overlap(const Segment& l, const Segment& s, const Segment& n, bool s_side) {
  Vec2 i = l.line_intersection(s);
  Vec2 j = s.line_intersection(n);
  Vec2 d = perpendicular(s.dir());
  if (s.is_left(i + d) != s_side)
    d *= -1.0;
  Vec2 p;
  if (s.is_left(n.start()) == s_side)
    p = n.start();
  else
    p = n.target();
  Segment pl = Segment(j, j + l.dir());
  if (pl.is_left(p) == pl.is_left(l.start())) {
    pl = Segment(p, p + l.dir());
    j = s.line_intersection(pl);
  }
  d = i - j;
  d = perpendicular(d);
  if (s.is_left(i + d) != s.is_left(p))
    d *= -1.0;
  return FrameSquare(i, j, j + d, i + d);
}

/**
 * Largest square parallel to Segment l
 *
 * s is on the right side of the corner
 *
 * Return largest square
 * Attachment to s is guaranteed by construction
 *
 */
FrameSquare corner(const Segment& c1, const Segment& c2, const Segment& s) {
  FrameSquare ss = corner(c1, c2, s.start());
  FrameSquare st = corner(c1, c2, s.target());
  if (ss.contains(s.target()) || ss.contains(s))
    ss.size = 0.0;
  if (st.contains(s.start()) || st.contains(s))
    st.size = 0.0;
  Vec2 d1 = c1.dir();
  Vec2 i = c1.line_intersection(c2);
  if (c2.is_left(i + d1) != c2.is_left(s.start()))
    d1 *= -1.0;
  Vec2 d2 = c2.dir();
  if (c1.is_left(i + d2) != c1.is_left(s.start()))
    d2 *= -1.0;
  Segment d = Segment(i, i + d1 + d2);
  double a = s.line_intersection_parameter(d);
  FrameSquare sd;
  if (a >= 0.0 && a <= 1.0) {
    Vec2 j = s.line_intersection(d);
    Segment t = Segment(j, j + d1);
    Vec2 p = t.line_intersection(c2);
    t = Segment(j, j + d2);
    Vec2 q = t.line_intersection(c1);
    sd = FrameSquare(i, p, j, q);
  }
  if (sd.contains(s.start()) || sd.contains(s.target()) || sd.contains(s))
    sd.size = 0.0;
  return std::max(std::max(ss, st), sd);
}

/**
 * Largest square parallel to Segment l
 *
 * m and n are on the same side of l
 *
 * Return largest square
 * Zero square if l, m or n aren't attached to the square
 */
FrameSquare single_side(const Segment& l, const Segment& m, const Segment& n) {
  Vec2 d = perpendicular(l.dir());
  Segment s1 = Segment(m.start(), m.start() + d);
  Segment s2 = Segment(m.target(), m.target() + d);
  FrameSquare sq1, sq2;
  // Handle s1
  if (exists_other_side(s1, m.target(), l) &&
      exists_other_side(s1, m.target(), n)) {
    if (s1.same_side(n) && s1.is_left(m.target()) != s1.is_left(n.start()))
      sq1 = corner(l, s1, n);
    else
      sq1 = corner_overlap(l, s1, n, !s1.is_left(m.target()));
  }
  // Handle s2
  if (exists_other_side(s2, m.start(), l) &&
      exists_other_side(s2, m.start(), n)) {
    if (s2.same_side(n) && s2.is_left(m.start()) != s2.is_left(n.start()))
      sq2 = corner(l, s2, n);
    else
      sq2 = corner_overlap(l, s2, n, !s2.is_left(m.start()));
  }
  if (!sq1.attached(l) || !sq1.attached(m) || !sq1.attached(n))
    sq1.size = 0.0;
  if (!sq2.attached(l) || !sq2.attached(m) || !sq2.attached(n))
    sq2.size = 0.0;
  return sq1 > sq2 ? sq1 : sq2;
}

/**
 * Largest square parallel to Segment l
 *
 * m is on both sides of l
 * n is on one side of l
 *
 * Return largest square
 * Attachment to n is guaranteed
 */
FrameSquare single_overlap(const Segment& l, const Segment& m, const Segment& n) {
  Vec2 i = l.line_intersection(m);
  Vec2 d = perpendicular(l.dir());
  Segment s = Segment(i, i + d);
  Vec2 p;
  if (l.is_left(m.start()) == l.is_left(n.start()))
    p = m.start();
  else
    p = m.target();
  if (s.is_left(p) == s.is_left(l.start()))
    s = Segment(p, p + d);
  if (s.is_left(l.start()) == s.is_left(n.start()) && s.same_side(n))
    return corner(l, s, n);
  else if (s.is_left(l.start()) == s.is_left(n.start()) ||
           s.is_left(l.start()) == s.is_left(n.target()))
    return corner_overlap(l, s, n, s.is_left(l.start()));
  return FrameSquare();
}

/**
 * Largest square parallel to Segment l
 *
 * m and n are on both sides of l
 * l is between m and n
 *
 * Return largest square
 * l, m and n are attached to the square
 */
FrameSquare double_overlap(const Segment& l, const Segment& m, const Segment& n) {
  const Vec2 i1 = l.line_intersection(m);
  const Vec2 i2 = l.line_intersection(n);
  Vec2 s1, s2, s3, s4;
  if (l.is_left(m.start()) == l.is_left(n.start())) {
    s1 = m.start();
    s3 = n.start();

    s2 = m.target();
    s4 = n.target();
  } else {
    s1 = m.start();
    s3 = n.target();

    s2 = m.target();
    s4 = n.start();
  }
  const Vec2 d = perpendicular(l.dir());
  Segment l1 = Segment(i1, i1 + d);
  if (l1.is_left(s1) == l1.is_left(s3))
    l1 = Segment(s1, s1 + d);
  Segment l2 = Segment(i2, i2 + d);
  if (l2.is_left(s3) == l2.is_left(s1))
    l2 = Segment(s3, s3 + d);
  Vec2 i1t = l.line_intersection(l1);
  Vec2 i2t = l.line_intersection(l2);
  Vec2 s = i1t - i2t;
  s = perpendicular(s);
  if (l.is_left(i1t + s) != l.is_left(s1))
    s *= -1.0;
  FrameSquare sq1 = FrameSquare(i1t, i1t + s, i2t + s, i2t);

  l1 = Segment(i1, i1 + d);
  if (l1.is_left(s2) == l1.is_left(s4))
    l1 = Segment(s2, s2 + d);
  l2 = Segment(i2, i2 + d);
  if (l2.is_left(s4) == l2.is_left(s2))
    l2 = Segment(s4, s4 + d);
  i1t = l.line_intersection(l1);
  i2t = l.line_intersection(l2);
  s = i1t - i2t;
  s = perpendicular(s);
  if (l.is_left(i1t + s) != l.is_left(s2))
    s *= -1.0;
  FrameSquare sq2 = FrameSquare(i1t, i1t + s, i2t + s, i2t);
  if (!sq1.attached(l) || !sq1.attached(m) || !sq1.attached(n))
    sq1.size = 0.0;
  if (!sq2.attached(l) || !sq2.attached(m) || !sq2.attached(n))
    sq2.size = 0.0;
  return sq1 > sq2 ? sq1 : sq2;
}

/**
 * Largest square parallel to Segment l
 *
 * Return largest square
 * l, m and n are attached to the square
 */
FrameSquare sliding_point(const Segment& l, const Segment& m, const Segment& n) {
  if (l.is_left(m.start()) == l.is_left(n.start()) && l.same_side(m) && l.same_side(n))
    return single_side(l, m, n);
  else if (l.is_left(m.start()) != l.is_left(n.start()) && l.same_side(m) && l.same_side(n))
    return FrameSquare();
  else if (l.is_left(m.start()) != l.is_left(m.target()) && l.same_side(n))
    return single_overlap(l, m, n);
  else if (l.is_left(m.start()) != l.is_left(m.target()) &&
           l.is_left(n.start()) != l.is_left(n.target()))
    return double_overlap(l, m, n);
  else
    return FrameSquare();
}

/**
 * Largest square in triangle
 *
 * l, m, n are a triangle
 *
 * Return largest square
 */
FrameSquare sliding_points(const Segment& bc, const Segment& ba, const Segment& ac) {
  Vec2 a = ba.line_intersection(ac);
  Vec2 b = bc.line_intersection(ba);
  Vec2 c = bc.line_intersection(ac);
  Vec2 dbc = b - c;
  dbc = perpendicular(dbc);
  Segment l1 = Segment(b, b + dbc);
  Segment l2 = Segment(c, c + dbc);
  if (l1.is_left(a) != l2.is_left(a)) {
    if (bc.is_left(b + dbc) == bc.is_left(a))
      dbc *= -1.0;
    l1 = Segment(a, b + dbc);
    l2 = Segment(a, c + dbc);
    Vec2 c1 = l1.line_intersection(bc);
    Vec2 c2 = l2.line_intersection(bc);
    Vec2 s = c1 - c2;
    s = perpendicular(s);
    if (bc.is_left(b + s) != bc.is_left(a))
      s *= -1.0;
    return FrameSquare(c1, c1 + s, c2 + s, c2);
  } else {
    return FrameSquare();
  }
}

using Candidates = std::vector<FrameSquare>;

/**
 * Add the squares of the three constructions for one specific permutation of
 * l, m and n. All are kept: the largest may lie outside the polygon (a
 * construction does not know the interior side) and must not shadow the
 * others.
 */
void largest_square(const Segment& l, const Segment& m, const Segment& n, Vec2 scale,
                    Candidates& out) {
  // Transform according to l
  double angle = std::acos(l.dir().x / length(l.dir()));
  if (l.dir().y < 0.0)
    angle = -angle;
  Vec2 translation = -l.start();
  Segment nl = frame_transform(l, translation, scale, angle);
  Segment nm = frame_transform(m, translation, scale, angle);
  Segment nn = frame_transform(n, translation, scale, angle);
  FrameSquare sp = sliding_point(nl, nm, nn);
  // Save transform within the square
  sp.angle = angle;
  sp.scale = scale;
  sp.translation = translation;
  // Transform according to d
  Segment l1, l2;
  Segment top;
  if (min_pair_dist(l, m) > min_pair_dist(l, n)) {
    if (min_pair_dist(l, m) > min_pair_dist(m, n)) {
      l1 = l;
      l2 = m;
      top = n;
    } else {
      l1 = m;
      l2 = n;
      top = l;
    }
  } else {
    if (min_pair_dist(l, n) > min_pair_dist(m, n)) {
      l1 = l;
      l2 = n;
      top = m;
    } else {
      l1 = m;
      l2 = n;
      top = l;
    }
  }
  VecPair pair = min_pair(l1, l2);
  Vec2 d = pair.first - pair.second;
  double angle_fixed = std::acos(d.x / length(d));
  if (d.y < 0.0)
    angle_fixed = -angle_fixed;
  Vec2 translation_fixed = -pair.first;
  Segment fl = frame_transform(l, translation_fixed, scale, angle_fixed);
  Segment fm = frame_transform(m, translation_fixed, scale, angle_fixed);
  Segment fn = frame_transform(n, translation_fixed, scale, angle_fixed);
  // The pair is chosen here, in world coordinates, and only transformed:
  // choosing it again in the frame (where distances are scaled) can select
  // another pair, whose direction is not a frame axis, and the square then
  // maps back to a parallelogram.
  const Segment ftop = frame_transform(top, translation_fixed, scale, angle_fixed);
  const VecPair fpair(
      frame_transform(pair.first, translation_fixed, scale, angle_fixed),
      frame_transform(pair.second, translation_fixed, scale, angle_fixed));
  // Save transform within the square
  FrameSquare fp = fixed_points(fl, fm, fn, ftop, fpair);
  fp.angle = angle_fixed;
  fp.scale = scale;
  fp.translation = translation_fixed;
  if (!fp.attached(fl) || !fp.attached(fm) || !fp.attached(fn))
    fp.size = 0.0;
  // Transform according to l
  // Save transform within the square
  FrameSquare sps = sliding_points(nl, nm, nn);
  sps.angle = angle;
  sps.scale = scale;
  sps.translation = translation;
  if (!sps.attached(nl) || !sps.attached(nm) || !sps.attached(nn))
    sps.size = 0.0;
  for (const FrameSquare& c : {sp, fp, sps})
    if (c.valid())
      out.push_back(c);
}

/**
 * Add the squares for all permutations of l, m and n.
 */
void largest_square_permutation(const Segment& l, const Segment& m, const Segment& n,
                                Vec2 scale, Candidates& out) {
  largest_square(l, m, n, scale, out);
  largest_square(l, n, m, scale, out);
  largest_square(m, l, n, scale, out);
  largest_square(m, n, l, scale, out);
  largest_square(n, l, m, scale, out);
  largest_square(n, m, l, scale, out);
}


using Sampler = std::function<std::size_t(std::size_t)>;

/// Draw one edge uniformly at random over all edges of all rings.
Segment sample_edge(const std::vector<Ring>& polygon, std::size_t total,
                    const Sampler& sample) {
  std::size_t index = sample(total);
  for (const Ring& ring : polygon) {
    if (index < ring.size())
      return edge(ring, index); // Fix: wrap-around was out of bounds.
    index -= ring.size();
  }
  return Segment(); // unreachable for index < total
}

/// Sample three edges once and add their candidate squares.
void sample_squares(const std::vector<Ring>& polygon, std::size_t total,
                    Vec2 scale, const Sampler& sample, Candidates& out) {
  const Segment l0 = sample_edge(polygon, total, sample);
  const Segment l1 = sample_edge(polygon, total, sample);
  const Segment l2 = sample_edge(polygon, total, sample);
  largest_square_permutation(l0, l1, l2, scale, out);
}

using detail::certified;

/// Width / height (or its inverse) matches the aspect ratio and the corners
/// form a rectangle: guards against constructions that are not squares in
/// their frame.
bool rectangular(const Rectangle& r, double aspect) {
  const Vec2 e0 = r.corners[1] - r.corners[0];
  const Vec2 e1 = r.corners[2] - r.corners[1];
  const Vec2 e2 = r.corners[3] - r.corners[2];
  const double w = length(e0);
  const double h = length(e1);
  constexpr double tol = 1e-9;
  if (!(w > 0.0 && h > 0.0))
    return false;
  if (std::fabs(dot(e0, e1)) > tol * w * h || length(e0 + e2) > tol * w)
    return false;
  const double ratio = w / h;
  return std::fabs(ratio - aspect) <= tol * aspect ||
         std::fabs(1.0 / ratio - aspect) <= tol * aspect;
}

/// Best certified square so far, in the normalized world frame.
struct Best {
  double size = 0.0; // frame size, comparable between candidates
  Rectangle rectangle{};
};

/// Certify a candidate exactly against the polygon (in world coordinates):
/// shrink it about its centre until it lies within the polygon. Constructed
/// squares touch edges and may stick out by rounding errors; adapt() may also
/// have missed a violation (it uses a tolerance). Returns false if nothing of
/// it is valid.
bool certify(FrameSquare s, const Polygon& polygon, double aspect,
             Best& best) {
  s.transform_to_world();
  const Rectangle world = s.to_rectangle();
  if (!rectangular(world, aspect))
    return false;
  const std::optional<Rectangle> r = certified(polygon, world);
  if (!r)
    return false;
  const double size = s.size * std::sqrt(r->area() / world.area());
  if (!(size > best.size))
    return false;
  best.size = size;
  best.rectangle = *r;
  return true;
}

/// Sample the polygon k times and return the largest certified square.
Best sample_loop(std::size_t k, const Polygon& polygon, double scale,
                 const Sampler& sample) {
  const std::vector<Ring> all = rings(polygon);
  std::size_t total = 0;
  for (const Ring& ring : all)
    total += ring.size();
  Best best;
  if (total == 0)
    return best;
  Candidates candidates;
  std::vector<std::pair<Vec2, double>> centers; // processed this round
  for (std::size_t i = 0; i < k; ++i) {
    candidates.clear();
    sample_squares(all, total, Vec2(1.0, scale), sample, candidates);
    sample_squares(all, total, Vec2(scale, 1.0), sample, candidates);
    // Largest first: once one is certified, smaller ones are skipped.
    std::sort(candidates.begin(), candidates.end(), std::greater<>());
    centers.clear();
    for (FrameSquare& s : candidates) {
      if (!(s.size > best.size))
        break;
      // Permutations often construct the same square: skip duplicates (same
      // world centre and frame size; sorted by size, so they are adjacent).
      FrameSquare world = s;
      world.transform_to_world();
      const Vec2 c = world.to_rectangle().center();
      const double tol = 1e-9 * s.size;
      bool duplicate = false;
      for (auto it = centers.rbegin(); it != centers.rend() && !duplicate;
           ++it) {
        if (it->second - s.size > tol)
          break;
        duplicate = distance(it->first, c) <= tol;
      }
      if (duplicate)
        continue;
      centers.emplace_back(c, s.size);
      detail::adapt(s, all, best.size);
      if (!(s.valid() && s.size > best.size))
        continue;
      // After adapt no edge crosses the square (up to the tolerance), so it
      // lies inside or outside as a whole: the centre decides. Constructions
      // do not know the interior side, so many candidates lie outside.
      world = s;
      world.transform_to_world();
      if (locate(world.to_rectangle().center(), polygon) != Location::inside)
        continue;
      certify(s, polygon, 1.0 / scale, best);
    }
  }
  return best;
}

/// Translate to the bounding-box centre and scale by a power of two to unit
/// extent, so tolerances are relative and intersections well conditioned.
struct Normalization {
  Vec2 center{};
  double factor = 1.0;
  Vec2 to(Vec2 v) const { return (v - center) * factor; }
  Vec2 from(Vec2 v) const { return v / factor + center; }
};

Normalization normalization(const Polygon& polygon) {
  double x0 = INFINITY, y0 = INFINITY, x1 = -INFINITY, y1 = -INFINITY;
  for (Vec2 v : polygon.outer) {
    x0 = std::min(x0, v.x);
    y0 = std::min(y0, v.y);
    x1 = std::max(x1, v.x);
    y1 = std::max(y1, v.y);
  }
  Normalization n;
  n.center = Vec2((x0 + x1) / 2.0, (y0 + y1) / 2.0);
  const double extent = std::max(x1 - x0, y1 - y0);
  if (extent > 0.0 && std::isfinite(extent))
    n.factor = std::ldexp(1.0, -std::ilogb(extent));
  return n;
}

} // namespace

std::optional<Rectangle>
largest_rotated_rectangle(const MultiPolygon& polygons,
                          const RotatedOptions& options) {
  if (!(options.aspect_ratio > 0.0) || !std::isfinite(options.aspect_ratio))
    throw std::invalid_argument("aspect_ratio must be positive and finite");
  if (options.method == RotatedMethod::exact)
    return detail::exact_rotated_rectangle(polygons, options);

  Sampler sample = options.sampler;
  std::mt19937_64 rng(options.seed);
  if (!sample) {
    sample = [&rng](std::size_t n) {
      return std::uniform_int_distribution<std::size_t>(0, n - 1)(rng);
    };
  }

  const double scale = 1.0 / options.aspect_ratio;
  std::optional<Rectangle> best;
  for (const Polygon& polygon : polygons) {
    const std::size_t n = vertex_count(polygon);
    if (polygon.outer.size() < 3)
      continue;
    const Normalization norm = normalization(polygon);
    Polygon local = polygon;
    for (Vec2& v : local.outer)
      v = norm.to(v);
    for (Ring& hole : local.holes)
      for (Vec2& v : hole)
        v = norm.to(v);
    const std::size_t k = options.iterations.value_or(n * n);
    const Best s = sample_loop(k, local, scale, sample);
    if (!(s.size > 0.0))
      continue;
    Rectangle world = s.rectangle;
    for (Vec2& v : world.corners)
      v = norm.from(v);
    // Mapping back rounds again: certify in the caller's coordinates.
    const std::optional<Rectangle> r = certified(polygon, world);
    if (r && (!best || r->area() > best->area()))
      best = r;
  }
  return best;
}

std::optional<Rectangle>
largest_rotated_rectangle(const Polygon& polygon,
                          const RotatedOptions& options) {
  return largest_rotated_rectangle(MultiPolygon{polygon}, options);
}

} // namespace lers
