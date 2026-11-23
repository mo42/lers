#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "lers/geometry/polygon.hpp"
#include "shapes.hpp"

using lers::Location;

TEST_CASE("signed area and orientation", "[polygon]") {
  const lers::Ring ccw = shapes::rect(0, 0, 2, 3);
  CHECK(lers::signed_area(ccw) == 6.0);
  const lers::Ring cw(ccw.rbegin(), ccw.rend());
  CHECK(lers::signed_area(cw) == -6.0);
  CHECK(lers::area(shapes::frame()) == 100.0 * 100.0 - 20.0 * 20.0);
}

TEST_CASE("ring normalization", "[polygon]") {
  const lers::Ring closed{{0, 0}, {1, 0}, {1, 0}, {1, 1}, {0, 0}};
  CHECK(lers::normalized(closed) == lers::Ring{{0, 0}, {1, 0}, {1, 1}});
}

TEST_CASE("bounding box", "[polygon]") {
  const auto box = lers::bounding_box(shapes::nonagon());
  CHECK(box.min == lers::Vec2{0, 0});
  CHECK(box.max == lers::Vec2{9, 11});
}

TEST_CASE("point location in a ring", "[polygon]") {
  const lers::Polygon l = shapes::l_shape();
  CHECK(lers::locate({1, 1}, l.outer) == Location::inside);
  CHECK(lers::locate({8, 8}, l.outer) == Location::outside);
  CHECK(lers::locate({10, 2}, l.outer) == Location::boundary);
  CHECK(lers::locate({4, 4}, l.outer) == Location::boundary); // reflex vertex
  CHECK(lers::locate({-1, 4}, l.outer) == Location::outside);
  // Ray through vertices at the same height must not double count.
  CHECK(lers::locate({2, 4}, l.outer) == Location::inside);
  CHECK(lers::locate({2, 0}, l.outer) == Location::boundary);
}

TEST_CASE("point location in a polygon with holes", "[polygon]") {
  const lers::Polygon f = shapes::frame();
  CHECK(lers::locate({10, 10}, f) == Location::inside);
  CHECK(lers::locate({50, 50}, f) == Location::outside); // in the hole
  CHECK(lers::locate({40, 50}, f) == Location::boundary);
  CHECK(lers::locate({0, 50}, f) == Location::boundary);
  CHECK(lers::locate({150, 50}, f) == Location::outside);
}

TEST_CASE("location does not depend on ring orientation", "[polygon]") {
  const lers::Polygon star = shapes::star();
  lers::Ring reversed(star.outer.rbegin(), star.outer.rend());
  for (double x = -11; x <= 11; x += 0.37)
    for (double y = -11; y <= 11; y += 0.41)
      REQUIRE(lers::locate({x, y}, star.outer) ==
              lers::locate({x, y}, reversed));
}
