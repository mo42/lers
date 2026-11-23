#include <catch2/catch_test_macros.hpp>

#include "lers/geometry/containment.hpp"
#include "shapes.hpp"

using lers::Rectangle;

namespace {
Rectangle box(double x0, double y0, double x1, double y1) {
  return Rectangle{{{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}}};
}
} // namespace

TEST_CASE("segment meets rectangle interior", "[containment]") {
  const Rectangle r = box(0, 0, 2, 2);
  using lers::Segment;
  CHECK(lers::meets_interior(r, Segment({1, 1}, {5, 5})));
  CHECK(lers::meets_interior(r, Segment({-1, 1}, {3, 1})));   // passes through
  CHECK(lers::meets_interior(r, Segment({0, 0}, {2, 2})));    // diagonal
  CHECK(lers::meets_interior(r, Segment({1, 1}, {1, 1})));    // interior point
  CHECK_FALSE(lers::meets_interior(r, Segment({0, 0}, {2, 0}))); // on edge
  CHECK_FALSE(lers::meets_interior(r, Segment({-1, 2}, {3, 2})));
  CHECK_FALSE(lers::meets_interior(r, Segment({2, 2}, {3, 1}))); // at corner
  CHECK_FALSE(lers::meets_interior(r, Segment({3, 0}, {3, 2})));
  CHECK_FALSE(lers::meets_interior(r, Segment({-1, 2}, {2, 5}))); // near miss
  // Clockwise corner order behaves the same.
  const Rectangle cw{{{{0, 0}, {0, 2}, {2, 2}, {2, 0}}}};
  CHECK(lers::meets_interior(cw, Segment({-1, 1}, {3, 1})));
  CHECK_FALSE(lers::meets_interior(cw, Segment({0, 0}, {2, 0})));
}

TEST_CASE("rectangle containment in polygons", "[containment]") {
  const lers::Polygon l = shapes::l_shape();
  CHECK(lers::contains(l, box(0, 0, 4, 4)));     // touches reflex vertex
  CHECK(lers::contains(l, box(0, 0, 10, 4)));    // full lower arm
  CHECK_FALSE(lers::contains(l, box(0, 0, 5, 5))); // cuts the notch
  CHECK_FALSE(lers::contains(l, box(5, 5, 9, 9))); // in the notch
  CHECK_FALSE(lers::contains(l, box(1, 1, 1, 1))); // degenerate

  const lers::Polygon f = shapes::frame();
  CHECK(lers::contains(f, box(0, 0, 40, 100)));
  CHECK_FALSE(lers::contains(f, box(30, 30, 70, 70)));  // hole fully inside
  CHECK_FALSE(lers::contains(f, box(45, 45, 55, 55)));  // inside the hole
  CHECK(lers::contains(f, box(60, 0, 100, 100)));      // touches hole edge
}

TEST_CASE("rotated rectangle containment", "[containment]") {
  const lers::Polygon square{shapes::rect(0, 0, 2, 2), {}};
  const Rectangle diamond{{{{1, 0}, {2, 1}, {1, 2}, {0, 1}}}};
  CHECK(lers::contains(square, diamond));
  const Rectangle too_big{{{{1, -0.1}, {2.1, 1}, {1, 2.1}, {-0.1, 1}}}};
  CHECK_FALSE(lers::contains(square, too_big));
}

TEST_CASE("containment factor", "[containment]") {
  const lers::Polygon square{shapes::rect(0, 0, 10, 10), {}};
  CHECK(lers::containment_factor(square, box(0, 0, 10, 10)) == 1.0);
  const double f = lers::containment_factor(square, box(-5, 0, 15, 10));
  CHECK(f > 0.5 - 1e-9);
  CHECK(f <= 0.5);
}
