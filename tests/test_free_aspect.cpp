// Free aspect ratio: the largest-area axis-parallel rectangle.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <optional>
#include <random>
#include <set>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "lers/lers.hpp"
#include "axis_parallel/area_cells.hpp"
#include "shapes.hpp"

namespace {

double area(const std::optional<lers::Rectangle>& r) {
  return r ? r->area() : 0.0;
}

/// Exact optimum for rectilinear polygons: a maximal rectangle has its
/// sides on vertex coordinates, so all coordinate quadruples are tried.
double brute_force_rectilinear(const lers::Polygon& p) {
  std::set<double> sx, sy;
  for (const lers::Ring* r : {&p.outer})
    for (lers::Vec2 v : *r) {
      sx.insert(v.x);
      sy.insert(v.y);
    }
  for (const lers::Ring& r : p.holes)
    for (lers::Vec2 v : r) {
      sx.insert(v.x);
      sy.insert(v.y);
    }
  const std::vector<double> xs(sx.begin(), sx.end()), ys(sy.begin(), sy.end());
  double best = 0.0;
  for (std::size_t a = 0; a < xs.size(); ++a)
    for (std::size_t b = a + 1; b < xs.size(); ++b)
      for (std::size_t c = 0; c < ys.size(); ++c)
        for (std::size_t d = ys.size() - 1; d > c; --d) {
          const double A = (xs[b] - xs[a]) * (ys[d] - ys[c]);
          if (A <= best)
            break; // smaller d only shrinks the rectangle
          const lers::Rectangle r{{{{xs[a], ys[c]},
                                     {xs[b], ys[c]},
                                     {xs[b], ys[d]},
                                     {xs[a], ys[d]}}}};
          if (lers::contains(p, r)) {
            best = A;
            break;
          }
        }
  return best;
}

/// Integer skyline with optional unit-square holes (as in the ap tests).
lers::Polygon skyline(std::mt19937_64& rng, bool holes) {
  std::uniform_int_distribution<int> cols(2, 18), h(2, 12), w(1, 3);
  const int n = cols(rng);
  std::vector<double> xs{0.0}, hs;
  for (int i = 0; i < n; ++i) {
    hs.push_back(h(rng));
    xs.push_back(xs.back() + w(rng));
  }
  lers::Polygon p;
  p.outer = {{0, 0}, {xs.back(), 0}};
  for (std::size_t i = static_cast<std::size_t>(n); i-- > 0;) {
    p.outer.push_back({xs[i + 1], hs[i]});
    p.outer.push_back({xs[i], hs[i]});
  }
  if (holes)
    for (std::size_t i = 0; i < hs.size(); ++i)
      if (xs[i + 1] - xs[i] >= 2 && hs[i] >= 4 && rng() % 2)
        p.holes.push_back(shapes::rect(xs[i] + 0.5, 1, xs[i] + 1.5, 2));
  return p;
}

/// A box with small square holes on a jittered grid: close to the largest
/// empty rectangle among points, the hard case of the problem.
lers::Polygon box_with_holes(std::mt19937_64& rng) {
  std::uniform_int_distribution<int> size(3, 7), coin(0, 2), jit(0, 2);
  const int g = size(rng);
  lers::Polygon p;
  p.outer = shapes::rect(0, 0, 4 * g, 4 * g);
  for (int i = 0; i < g; ++i)
    for (int j = 0; j < g; ++j)
      if (coin(rng) != 0) {
        const double x = 4 * i + 1 + jit(rng), y = 4 * j + 1 + jit(rng);
        p.holes.push_back(shapes::rect(x, y, x + 0.5, y + 0.5));
      }
  return p;
}

/// Random star-shaped polygon, optionally with a hole (as in the ap tests).
lers::Polygon random_polygon(std::mt19937_64& rng, bool hole) {
  std::uniform_real_distribution<double> radius(3.0, 10.0);
  std::uniform_int_distribution<int> count(5, 30);
  const int n = count(rng);
  lers::Polygon p;
  for (int i = 0; i < n; ++i) {
    const double a = 2.0 * std::numbers::pi * i / n;
    const double r = radius(rng);
    p.outer.push_back({r * std::cos(a), r * std::sin(a)});
  }
  if (hole)
    p.holes.push_back(shapes::regular(4 + n % 5, 1.5, {0.2, -0.3}, 0.4));
  return p;
}

double fixed_aspect_area(const lers::Polygon& p, double aspect) {
  lers::AxisParallelOptions o;
  o.method = lers::AxisParallelMethod::divide_and_conquer;
  o.aspect_ratio = aspect;
  return area(lers::largest_axis_parallel_rectangle(p, o));
}

} // namespace

TEST_CASE("free aspect: cell pair optimum is not beaten by sampling",
          "[free]") {
  using namespace lers::detail;
  std::mt19937_64 rng(7);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int it = 0; it < 2000; ++it) {
    CellPair p;
    p.same = it % 3 == 0;
    p.olo = 5 * U(rng);
    p.ulen = 0.1 + std::abs(U(rng));
    p.ohi = p.same ? p.olo : p.olo + p.ulen + std::abs(U(rng));
    p.vlen = p.same ? p.ulen : 0.1 + std::abs(U(rng));
    auto slope = [&] { return it % 5 == 1 ? 0.0 : 3 * U(rng); };
    p.rl = {3 + U(rng), slope()};
    p.ll = {-3 + U(rng), slope()};
    p.rh = p.same ? p.rl : Aff{3 + U(rng), slope()};
    p.lh = p.same ? p.ll : Aff{-3 + U(rng), slope()};
    if (!p.same && it % 4 != 0) {
      p.N = 2.5 + U(rng);
      p.M = -2.5 + U(rng);
    }
    const AreaCandidate c = max_area(p);
    CellPairSolver s(p);
    double sampled = 0.0;
    const int G = 80;
    for (int a = 0; a <= G; ++a)
      for (int b = 0; b <= G; ++b) {
        const double u = p.ulen * a / G, v = p.vlen * b / G;
        if (p.same && u > v)
          continue;
        double l = 0, r = 0;
        const double val = s.value(u, v, &l, &r);
        if ((p.ohi + v) - (p.olo + u) > 0 && r > l)
          sampled = std::max(sampled, val);
      }
    CHECK(std::max(c.area, 0.0) >= sampled * (1 - 1e-9));
    if (c.area > 0)
      CHECK(c.area == Catch::Approx((c.hi - c.lo) * (c.right - c.left))
                          .epsilon(1e-9));
  }
}

TEST_CASE("free aspect on known shapes", "[free]") {
  using lers::Polygon;
  CHECK(area(lers::largest_axis_parallel_rectangle_free_aspect(
            Polygon{shapes::rect(0, 0, 3, 7), {}})) == Catch::Approx(21));
  // Right triangle with legs 1: the corner square of side 1/2.
  CHECK(area(lers::largest_axis_parallel_rectangle_free_aspect(
            Polygon{{{0, 0}, {1, 0}, {0, 1}}, {}})) == Catch::Approx(0.25));
  CHECK(area(lers::largest_axis_parallel_rectangle_free_aspect(
            shapes::l_shape())) == Catch::Approx(40));
  CHECK(area(lers::largest_axis_parallel_rectangle_free_aspect(
            shapes::frame())) == Catch::Approx(4000));
  // Disk-like 360-gon: the inscribed square of a circle (area 2 r^2).
  const double r = area(lers::largest_axis_parallel_rectangle_free_aspect(
      Polygon{shapes::regular(360, 1.0), {}}));
  CHECK(r == Catch::Approx(2.0).epsilon(1e-3));
  CHECK_FALSE(lers::largest_axis_parallel_rectangle_free_aspect(
      Polygon{{{0, 0}, {1, 0}, {2, 0}}, {}}));
}

TEST_CASE("free aspect is exact on rectilinear polygons", "[free]") {
  std::mt19937_64 rng(11);
  for (int t = 0; t < 300; ++t) {
    const lers::Polygon p =
        t % 3 == 2 ? box_with_holes(rng) : skyline(rng, t % 3 == 1);
    const auto r = lers::largest_axis_parallel_rectangle_free_aspect(p);
    REQUIRE(r);
    CHECK(lers::contains(p, *r));
    CHECK(r->area() == Catch::Approx(brute_force_rectilinear(p)).epsilon(1e-9));
  }
}

TEST_CASE("free aspect dominates every fixed aspect", "[free]") {
  std::mt19937_64 rng(13);
  for (int t = 0; t < 60; ++t) {
    const lers::Polygon p = random_polygon(rng, t % 2 == 1);
    const auto r = lers::largest_axis_parallel_rectangle_free_aspect(p);
    REQUIRE(r);
    CHECK(lers::contains(p, *r));
    const double A = r->area();
    for (int k = 0; k < 24; ++k) {
      const double a = std::exp(-3.0 + 6.0 * k / 23.0);
      CHECK(fixed_aspect_area(p, a) <= A * (1 + 1e-9));
    }
    // The fixed-aspect optimum at the found aspect is the same rectangle.
    const double w = std::abs(r->corners[1].x - r->corners[0].x);
    const double h = std::abs(r->corners[3].y - r->corners[0].y);
    CHECK(fixed_aspect_area(p, w / h) == Catch::Approx(A).epsilon(1e-9));
  }
}

TEST_CASE("free aspect: largest over a multipolygon", "[free]") {
  const lers::MultiPolygon mp{lers::Polygon{shapes::rect(0, 0, 2, 2), {}},
                               lers::Polygon{shapes::rect(5, 0, 6, 9), {}}};
  CHECK(area(lers::largest_axis_parallel_rectangle_free_aspect(mp)) ==
        Catch::Approx(9));
}
