// Exact `rr`: certified branch and bound over the rotation angle.
//
// S(theta) = size of the largest rectangle (aspect a) with sides along
// theta = the exact `ap` (D&C) of the polygon rotated by -theta. "Size" is
// the side of the square in the stretched frame (y multiplied by a), so all
// sizes scale linearly with the rectangle.
//
// Rotation lemma (docs/RR_DESIGN.md, 4.1): a rectangle that fits at theta,
// rotated by delta about its centre and scaled by
//     g(delta) = 1 / (cos delta + rho sin |delta|),  rho = max(a, 1/a),
// lies inside the original rectangle. Hence for I = [m - d, m + d]:
//     max over I of S <= S(m) / g(d).
// Intervals are refined best-bound first until every remaining bound is at
// most best * (1 + epsilon), or the evaluation budget runs out.
//
// Threshold evaluations: an interval is pruned if S(m) is small enough, so
// the D&C is started with that threshold as its best size and rejects most
// intervals quickly. If it finds nothing, S(m) <= threshold * (1 + 4p).

#include "rotated/exact.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <queue>
#include <stdexcept>
#include <vector>

#include "axis_parallel/divide_conquer.hpp"
#include "core/certify.hpp"

namespace lers::detail {
namespace {

/// Relative precision of the `ap` evaluations.
constexpr double kApPrecision = 1e-12;
constexpr double kUnitRoundoff = std::numeric_limits<double>::epsilon() / 2;

struct Interval {
  double mid;
  double radius;
  double bound; // upper bound of S over the interval
  bool operator<(const Interval& o) const { return bound < o.bound; }
};

struct Evaluation {
  bool below_threshold = false;    // nothing larger than the threshold
  double upper = 0.0;              // upper bound of S(theta)
  std::optional<Rectangle> result; // certified, in world coordinates
  double size = 0.0;               // size of `result`
};

class AngleSearch {
public:
  AngleSearch(const Polygon& polygon, double aspect)
      : polygon_(polygon), aspect_(aspect) {
    double x0 = INFINITY, y0 = INFINITY, x1 = -INFINITY, y1 = -INFINITY;
    for (Vec2 v : polygon.outer) {
      x0 = std::min(x0, v.x);
      y0 = std::min(y0, v.y);
      x1 = std::max(x1, v.x);
      y1 = std::max(y1, v.y);
    }
    // Rotating about the bounding-box centre keeps rounding errors relative
    // to the polygon's extent (subtraction errors are relative to the
    // result), not to the magnitude of the coordinates.
    center_ = Vec2((x0 + x1) / 2.0, (y0 + y1) / 2.0);
    extent_ = std::max(x1 - x0, (y1 - y0)) * std::max(1.0, aspect);
    auto centred = [&](Ring ring) {
      for (Vec2& v : ring)
        v = v - center_;
      return ring;
    };
    local_.outer = centred(polygon.outer);
    for (const Ring& hole : polygon.holes)
      local_.holes.push_back(centred(hole));
  }

  /// Relative slack of an upper bound for the rotation's rounding: every
  /// vertex moves by at most a few units in the last place of the extent.
  double slack(double size) const {
    if (!(size > 0.0))
      return INFINITY;
    return 16.0 * kUnitRoundoff * extent_ / size;
  }

  /// S(theta), or only "S(theta) <= threshold" (then `result` is empty).
  Evaluation evaluate(double theta, double threshold) const {
    const double c = std::cos(theta);
    const double s = std::sin(theta);
    // Rotate by -theta.
    auto rotate = [&](Ring ring) {
      for (Vec2& v : ring)
        v = Vec2(c * v.x + s * v.y, -s * v.x + c * v.y);
      return ring;
    };
    Polygon rotated;
    rotated.outer = rotate(local_.outer);
    for (const Ring& hole : local_.holes)
      rotated.holes.push_back(rotate(hole));

    double best = threshold;
    double raw = 0.0;
    Rectangle square;
    divide_and_conquer_square(prepare_stretched(rotated, aspect_), aspect_,
                              kApPrecision, nullptr, best, square, &raw);
    Evaluation e;
    if (!(raw > 0.0)) {
      e.below_threshold = true;
      e.upper = threshold * (1.0 + 4.0 * kApPrecision);
      if (e.upper > 0.0)
        e.upper *= 1.0 + slack(e.upper);
      return e;
    }
    // The bisection stops within the precision of the optimum.
    e.upper = raw * (1.0 + 2.0 * kApPrecision);
    e.upper *= 1.0 + slack(e.upper);
    // Unstretch, rotate back by theta, translate back, certify exactly.
    Rectangle world;
    for (std::size_t i = 0; i < 4; ++i) {
      const Vec2 v(square.corners[i].x, square.corners[i].y / aspect_);
      world.corners[i] =
          Vec2(c * v.x - s * v.y, s * v.x + c * v.y) + center_;
    }
    e.result = certified(polygon_, world);
    if (e.result)
      e.size = std::sqrt(e.result->area() * aspect_);
    return e;
  }

private:
  const Polygon& polygon_;
  double aspect_;
  Vec2 center_;
  double extent_ = 0.0;
  Polygon local_;
};

} // namespace

std::optional<Rectangle> exact_rotated_rectangle(const MultiPolygon& polygons,
                                                 const RotatedOptions& options) {
  const double aspect = options.aspect_ratio;
  const double epsilon = options.relative_precision;
  if (!(epsilon > 0.0) || epsilon >= 1.0)
    throw std::invalid_argument("relative_precision must be in (0, 1)");

  const double rho = std::max(aspect, 1.0 / aspect);
  // A rectangle maps to itself under rotation by pi (a square: pi / 2).
  const double period = aspect == 1.0 ? std::numbers::pi / 2.0 : std::numbers::pi;
  auto g = [&](double d) { return 1.0 / (std::cos(d) + rho * std::sin(d)); };
  constexpr int kInitialIntervals = 16;

  RotatedStats stats;
  double best_size = 0.0;
  std::optional<Rectangle> best;
  // Largest bound of any interval: pruned ones (at most best * (1 + eps) at
  // the time) and those left when the budget ran out.
  double worst_bound = 0.0;

  // Largest polygons first, so their result prunes the others.
  std::vector<const Polygon*> order;
  for (const Polygon& p : polygons)
    if (p.outer.size() >= 3)
      order.push_back(&p);
  std::sort(order.begin(), order.end(), [](const Polygon* a, const Polygon* b) {
    return area(*a) > area(*b);
  });

  for (const Polygon* polygon : order) {
    const AngleSearch search(*polygon, aspect);
    std::priority_queue<Interval> queue;
    auto prunable = [&](double bound) {
      return best_size > 0.0 && bound <= best_size * (1.0 + epsilon);
    };
    // Evaluate the midpoint of [mid - radius, mid + radius]; keep the
    // interval unless its bound shows it cannot beat the best.
    auto visit = [&](double mid, double radius) {
      const double gd = g(radius);
      // If S(mid) <= threshold, the interval's bound is at most
      // best * (1 + epsilon): ask the D&C only for larger squares.
      double threshold = 0.0;
      if (best_size > 0.0) {
        threshold = best_size * (1.0 + epsilon) * gd /
                    (1.0 + 4.0 * kApPrecision);
        threshold /= 1.0 + search.slack(threshold);
      }
      const Evaluation e = search.evaluate(mid, threshold);
      ++stats.evaluations;
      if (e.result && e.size > best_size) {
        best_size = e.size;
        best = e.result;
      }
      // A failed threshold evaluation proves bound <= best * (1 + eps) (the
      // threshold was chosen so); do not let rounding keep the interval.
      if (e.below_threshold && threshold > 0.0) {
        worst_bound = std::max(worst_bound, best_size * (1.0 + epsilon));
        return;
      }
      const double bound = e.upper / gd;
      if (prunable(bound))
        worst_bound = std::max(worst_bound, bound);
      else
        queue.push({mid, radius, bound});
    };

    const double radius0 = period / (2.0 * kInitialIntervals);
    for (int i = 0; i < kInitialIntervals; ++i)
      visit(period * (i + 0.5) / kInitialIntervals, radius0);

    while (!queue.empty() && !prunable(queue.top().bound)) {
      if (stats.evaluations >= options.max_evaluations) {
        stats.budget_exhausted = true;
        break;
      }
      const Interval top = queue.top();
      queue.pop();
      const double r = top.radius / 2.0;
      visit(top.mid - r, r);
      visit(top.mid + r, r);
    }
    if (!queue.empty())
      worst_bound = std::max(worst_bound, queue.top().bound);
  }

  if (best_size > 0.0)
    stats.certified_precision = std::max(0.0, worst_bound / best_size - 1.0);
  else
    stats.certified_precision = worst_bound > 0.0 ? INFINITY : 0.0;
  if (options.stats)
    *options.stats = stats;
  return best;
}

} // namespace lers::detail
