#include <catch2/catch_test_macros.hpp>

#include <cmath>

#include "lers/geometry/predicates.hpp"
#include "lers/geometry/segment.hpp"

using lers::Orientation;
using lers::Vec2;

TEST_CASE("orientation of simple triangles", "[predicates]") {
  CHECK(lers::orientation({0, 0}, {1, 0}, {0, 1}) ==
        Orientation::counterclockwise);
  CHECK(lers::orientation({0, 0}, {0, 1}, {1, 0}) == Orientation::clockwise);
  CHECK(lers::orientation({0, 0}, {1, 1}, {2, 2}) == Orientation::collinear);
  CHECK(lers::orientation({1, 1}, {1, 1}, {5, 3}) == Orientation::collinear);
}

TEST_CASE("orientation is exact for nearly collinear points", "[predicates]") {
  // Classic example (Kettner et al.): p = (0.5 + i*u, 0.5 + j*u) against the
  // line through (12, 12) and (24, 24). The exact determinant is 12*(dy-dx),
  // so the sign must be sign(j - i). Naive evaluation gets many wrong.
  const double u = std::ldexp(1.0, -53); // ulp(0.5)
  const Vec2 q{12, 12};
  const Vec2 r{24, 24};
  int naive_wrong = 0;
  for (int i = 0; i < 64; ++i) {
    for (int j = 0; j < 64; ++j) {
      const Vec2 p{0.5 + i * u, 0.5 + j * u};
      const int expected = (j > i) - (j < i);
      REQUIRE(lers::orientation_sign(p, q, r) == expected);
      const double naive = lers::orient2d_fast(p, q, r);
      naive_wrong += ((naive > 0) - (naive < 0)) != expected;
    }
  }
  CHECK(naive_wrong > 0); // demonstrates that the filter matters
}

TEST_CASE("orientation is invariant under argument rotation", "[predicates]") {
  const Vec2 a{0.1, 0.2}, b{0.7, 0.3}, c{0.4, 1e-17};
  const int s = lers::orientation_sign(a, b, c);
  CHECK(lers::orientation_sign(b, c, a) == s);
  CHECK(lers::orientation_sign(c, a, b) == s);
  CHECK(lers::orientation_sign(b, a, c) == -s);
}

TEST_CASE("on_segment", "[predicates]") {
  CHECK(lers::on_segment({0, 0}, {2, 2}, {1, 1}));
  CHECK(lers::on_segment({0, 0}, {2, 2}, {0, 0}));
  CHECK(lers::on_segment({0, 0}, {2, 2}, {2, 2}));
  CHECK_FALSE(lers::on_segment({0, 0}, {2, 2}, {3, 3}));
  CHECK_FALSE(lers::on_segment({0, 0}, {2, 2}, {1, 1.0000000001}));
  // 0.1 * 3 is not exactly representable: (0.3, 0.3) vs (0.1*3, 0.1*3).
  CHECK(lers::on_segment({0, 0}, {0.3, 0.3}, {0.1, 0.1}) ==
        (lers::orientation_sign({0, 0}, {0.3, 0.3}, {0.1, 0.1}) == 0));
}

TEST_CASE("segment intersection", "[predicates]") {
  SECTION("proper crossing") {
    CHECK(lers::segments_intersect({0, 0}, {2, 2}, {0, 2}, {2, 0}));
    CHECK(lers::segments_cross_properly({0, 0}, {2, 2}, {0, 2}, {2, 0}));
  }
  SECTION("touching at an endpoint") {
    CHECK(lers::segments_intersect({0, 0}, {2, 0}, {1, 0}, {1, 5}));
    CHECK_FALSE(lers::segments_cross_properly({0, 0}, {2, 0}, {1, 0}, {1, 5}));
  }
  SECTION("collinear overlap and disjoint collinear") {
    CHECK(lers::segments_intersect({0, 0}, {2, 0}, {1, 0}, {3, 0}));
    CHECK_FALSE(lers::segments_intersect({0, 0}, {1, 0}, {2, 0}, {3, 0}));
  }
  SECTION("disjoint") {
    CHECK_FALSE(lers::segments_intersect({0, 0}, {1, 0}, {0, 1}, {1, 1}));
    CHECK_FALSE(lers::segments_intersect({0, 0}, {1, 1}, {2, 0}, {3, -5}));
  }
}

TEST_CASE("Segment line constructions", "[segment]") {
  const lers::Segment a({0, 0}, {4, 0});
  const lers::Segment b({1, -1}, {1, 1});
  CHECK(a.line_intersection_parameter(b) == 0.25);
  CHECK(a.line_intersection(b) == Vec2{1, 0});
  CHECK(a.meets_line_of(b));
  CHECK_FALSE(lers::Segment({2, 5}, {3, 5}).meets_line_of(
      lers::Segment({0, 0}, {1, 1}))); // parameter > 1
  CHECK(a.is_left({2, 1}));
  CHECK_FALSE(a.is_left({2, 0}));
  CHECK_FALSE(a.is_left({2, -1}));
  CHECK(a.approx_contains({2, 0}));
  CHECK_FALSE(a.approx_contains({5, 0}));
}
