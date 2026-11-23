#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <numbers>

#include "lers/geometry/containment.hpp"
#include "lers/axis_parallel.hpp"
#include "lers/rotated.hpp"
#include "shapes.hpp"

using Catch::Approx;

TEST_CASE("rr is deterministic for a fixed seed", "[rr]") {
  lers::RotatedOptions options;
  options.seed = 7;
  const auto a = lers::largest_rotated_rectangle(shapes::nonagon(), options);
  const auto b = lers::largest_rotated_rectangle(shapes::nonagon(), options);
  REQUIRE(a);
  REQUIRE(b);
  CHECK(a->corners == b->corners);
}

TEST_CASE("rr uses a custom sampler", "[rr]") {
  std::size_t calls = 0;
  lers::RotatedOptions options;
  options.method = lers::RotatedMethod::sampling;
  options.iterations = 5;
  options.sampler = [&](std::size_t n) { return calls++ % n; };
  (void)lers::largest_rotated_rectangle(shapes::nonagon(), options);
  CHECK(calls == 5 * 2 * 3); // 2 squares per round, 3 edges per square
}

namespace {

lers::Polygon rotated(lers::Polygon p, double angle) {
  for (lers::Vec2& v : p.outer)
    v = lers::rotate_ccw(v, angle);
  for (lers::Ring& hole : p.holes)
    for (lers::Vec2& v : hole)
      v = lers::rotate_ccw(v, angle);
  return p;
}

/// A rectangle (right angles) whose longer side is `aspect` times the shorter.
void check_shape(const lers::Rectangle& r, double aspect) {
  const lers::Vec2 e0 = r.corners[1] - r.corners[0];
  const lers::Vec2 e1 = r.corners[2] - r.corners[1];
  CHECK(std::abs(lers::dot(e0, e1)) <= 1e-9 * r.width() * r.height());
  CHECK(std::max(r.width(), r.height()) / std::min(r.width(), r.height()) ==
        Approx(aspect).epsilon(1e-9));
}

} // namespace

TEST_CASE("rr finds a valid rectangle", "[rr]") {
  const double aspect = GENERATE(1.0, 2.0);
  const auto [name, polygon] = GENERATE(table<const char*, lers::Polygon>({
      {"nonagon", shapes::nonagon()},
      {"star", shapes::star()},
      {"rotated hexagon",
       lers::Polygon{shapes::regular(6, 10, {3, 4}, 0.3), {}}},
      {"frame", shapes::frame()},
      {"L-shape", shapes::l_shape()},
  }));
  CAPTURE(name, aspect);
  lers::RotatedOptions options;
  options.aspect_ratio = aspect;
  const auto r = lers::largest_rotated_rectangle(polygon, options);
  REQUIRE(r);
  check_shape(*r, aspect);
  // Results are certified exactly.
  CHECK(lers::contains(polygon, *r));
}

// Every candidate touches the boundary. Touching edges used to count as
// crossing (square: no result) and corners on the boundary failed the final
// check by rounding (triangle, diamond: no result).
TEST_CASE("rr: optimum touching the boundary", "[rr]") {
  const double aspect = GENERATE(1.0, 2.0);
  const auto [name, polygon, area] =
      GENERATE(table<const char*, lers::Polygon, double>({
          {"square", {shapes::rect(0, 0, 10, 10), {}}, 100.0},
          {"rotated square", rotated({shapes::rect(0, 0, 10, 10), {}}, 0.5236),
           100.0},
          {"right triangle", {{{0, 0}, {10, 0}, {0, 10}}, {}}, 0.0},
          {"diamond", {{{0, -10}, {10, 0}, {0, 10}, {-10, 0}}, {}}, 0.0},
      }));
  CAPTURE(name, aspect);
  lers::RotatedOptions options;
  options.method = lers::RotatedMethod::sampling;
  options.aspect_ratio = aspect;
  const auto r = lers::largest_rotated_rectangle(polygon, options);
  REQUIRE(r);
  check_shape(*r, aspect);
  CHECK(lers::contains(polygon, *r));
  if (area > 0.0) // 10x10, or 10x5 for aspect 2
    CHECK(r->area() == Approx(area / aspect).epsilon(1e-9));
}

// The axis-parallel optimum (exact) is one candidate orientation, so rr
// must be at least as large where that optimum touches edges flush (it is
// one of rr's constructions).
TEST_CASE("rr is at least the axis-parallel optimum", "[rr]") {
  const double aspect = GENERATE(1.0, 2.0);
  const auto [name, polygon] = GENERATE(table<const char*, lers::Polygon>({
      {"right triangle", {{{0, 0}, {10, 0}, {0, 10}}, {}}},
      {"L-shape", shapes::l_shape()},
      {"frame", shapes::frame()},
  }));
  CAPTURE(name, aspect);
  lers::RotatedOptions options;
  options.method = lers::RotatedMethod::sampling;
  options.aspect_ratio = aspect;
  lers::AxisParallelOptions ap;
  ap.aspect_ratio = aspect;
  const auto r = lers::largest_rotated_rectangle(polygon, options);
  const auto a = lers::largest_axis_parallel_rectangle(polygon, ap);
  REQUIRE(r);
  REQUIRE(a);
  CHECK(r->area() >= a->area() * (1.0 - 1e-9));
}

// A square that lies in a hole passed the old final check, which only tested
// the corners against the outer ring.
TEST_CASE("rr never returns a rectangle in a hole", "[rr]") {
  const lers::Polygon ring{shapes::rect(0, 0, 100, 100),
                            {shapes::rect(5, 5, 95, 95)}};
  const auto r = lers::largest_rotated_rectangle(ring);
  REQUIRE(r);
  CHECK(lers::contains(ring, *r));
  CHECK(r->area() <= 25.0 * (1.0 + 1e-9));
}

// --- exact method -----------------------------------------------------------

namespace {

std::optional<lers::Rectangle> exact(const lers::Polygon& p, double aspect,
                                      lers::RotatedStats* stats = nullptr,
                                      std::size_t budget = 2000) {
  lers::RotatedOptions options;
  options.method = lers::RotatedMethod::exact;
  options.aspect_ratio = aspect;
  options.max_evaluations = budget;
  options.stats = stats;
  return lers::largest_rotated_rectangle(p, options);
}

} // namespace

TEST_CASE("rr exact: closed forms", "[rr][exact]") {
  // Square in a regular hexagon with side t: side (3 - sqrt 3) t.
  const lers::Polygon hexagon{shapes::regular(6, 10, {3, 4}, 0.3), {}};
  // Square in an equilateral triangle with side t: side t sqrt3 / (2 + sqrt3).
  const lers::Polygon triangle{shapes::regular(3, 10 / std::sqrt(3.0), {0, 0}, 0.2), {}};
  const double hexagon_side = (3.0 - std::sqrt(3.0)) * 10.0;
  const double triangle_side = 10.0 * std::sqrt(3.0) / (2.0 + std::sqrt(3.0));
  const auto [name, polygon, side] =
      GENERATE_COPY(table<const char*, lers::Polygon, double>({
          {"hexagon", hexagon, hexagon_side},
          {"equilateral triangle", triangle, triangle_side},
          {"rotated square", rotated({shapes::rect(0, 0, 10, 10), {}}, 0.5236), 10.0},
      }));
  CAPTURE(name);
  lers::RotatedStats stats;
  const auto r = exact(polygon, 1.0, &stats);
  REQUIRE(r);
  CHECK(lers::contains(polygon, *r));
  check_shape(*r, 1.0);
  CHECK_FALSE(stats.budget_exhausted);
  CHECK(stats.certified_precision <= 1e-9 * (1 + 1e-6));
  // Certified: within the precision of the optimum (area: twice).
  CHECK(r->area() >= side * side * (1.0 - 3e-9));
  CHECK(r->area() <= side * side * (1.0 + 1e-12));
}

TEST_CASE("rr exact: rotated rectangles of other aspect ratios", "[rr][exact]") {
  // A 10x10 square holds a 10x5 rectangle (aspect 2) axis-parallel; rotated
  // placements are smaller.
  const lers::Polygon square = rotated({shapes::rect(0, 0, 10, 10), {}}, 0.3);
  const auto r = exact(square, 2.0);
  REQUIRE(r);
  CHECK(lers::contains(square, *r));
  check_shape(*r, 2.0);
  CHECK(r->area() == Approx(50.0).epsilon(3e-9));
}

TEST_CASE("rr exact is at least ap and sampling", "[rr][exact]") {
  const double aspect = GENERATE(1.0, 2.0);
  const auto [name, polygon] = GENERATE(table<const char*, lers::Polygon>({
      {"nonagon", shapes::nonagon()},
      {"star", shapes::star()},
      {"rotated hexagon", lers::Polygon{shapes::regular(6, 10, {3, 4}, 0.3), {}}},
      {"frame", shapes::frame()},
      {"L-shape", shapes::l_shape()},
      {"right triangle", {{{0, 0}, {10, 0}, {0, 10}}, {}}},
  }));
  CAPTURE(name, aspect);
  lers::RotatedStats stats;
  const auto r = exact(polygon, aspect, &stats);
  REQUIRE(r);
  CHECK(lers::contains(polygon, *r));
  check_shape(*r, aspect);
  // The certified bound covers every rotation, including the ones ap and
  // the sampling method use.
  const double slack = (1.0 + stats.certified_precision) *
                       (1.0 + stats.certified_precision) * (1.0 + 1e-9);
  lers::AxisParallelOptions ap;
  ap.aspect_ratio = aspect;
  const auto a = lers::largest_axis_parallel_rectangle(polygon, ap);
  REQUIRE(a);
  CHECK(r->area() * slack >= a->area());
  lers::RotatedOptions sampling;
  sampling.aspect_ratio = aspect;
  const auto s = lers::largest_rotated_rectangle(polygon, sampling);
  REQUIRE(s);
  CHECK(r->area() * slack >= s->area());
}

TEST_CASE("rr exact reports the precision it certified", "[rr][exact]") {
  // The L-shape has a smooth peak: a small budget cannot certify 1e-9.
  lers::RotatedStats stats;
  const auto r = exact(shapes::l_shape(), 1.0, &stats, 100);
  REQUIRE(r);
  CHECK(lers::contains(shapes::l_shape(), *r));
  CHECK(stats.budget_exhausted);
  CHECK(stats.evaluations >= 100);
  CHECK(stats.certified_precision > 1e-9);
  CHECK(stats.certified_precision < 1e-2);
  // The optimum (the 4x4 square) is within the reported precision.
  const double f = 1.0 + stats.certified_precision;
  CHECK(r->area() * f * f >= 16.0);
  CHECK(r->area() <= 16.0 * (1.0 + 1e-12));
}

TEST_CASE("rr exact: holes and multipolygons", "[rr][exact]") {
  const lers::Polygon ring{shapes::rect(0, 0, 100, 100), {shapes::rect(5, 5, 95, 95)}};
  const auto r = exact(ring, 1.0);
  REQUIRE(r);
  CHECK(lers::contains(ring, *r));
  // A 5-wide ring: the 5x5 corner square; no rotation does better.
  CHECK(r->area() == Approx(25.0).epsilon(3e-9));

  lers::RotatedOptions options;
  options.method = lers::RotatedMethod::exact;
  const lers::MultiPolygon two{
      lers::Polygon{shapes::rect(0, 0, 1, 1), {}},
      rotated(lers::Polygon{shapes::rect(0, 0, 10, 10), {}}, 0.7)};
  const auto m = lers::largest_rotated_rectangle(two, options);
  REQUIRE(m);
  CHECK(m->area() == Approx(100.0).epsilon(3e-9));
}
