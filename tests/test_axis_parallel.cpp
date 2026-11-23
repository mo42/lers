#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <random>

#include "lers/axis_parallel.hpp"
#include "lers/geometry/containment.hpp"
#include "axis_parallel/divide_conquer.hpp"
#include "shapes.hpp"

using Catch::Approx;

namespace {

using Method = lers::AxisParallelMethod;

const char* name(Method m) {
  return m == Method::sweep ? "sweep" : "dc";
}

std::optional<lers::Rectangle> run(const lers::Polygon& p, Method method,
                                    double aspect = 1.0) {
  lers::AxisParallelOptions options;
  options.aspect_ratio = aspect;
  options.method = method;
  return lers::largest_axis_parallel_rectangle(p, options);
}

Method any_method() {
  return GENERATE(Method::sweep, Method::divide_and_conquer);
}

void check_shape(const lers::Rectangle& r, double aspect) {
  const auto& c = r.corners;
  CHECK(c[0].y == c[1].y);
  CHECK(c[1].x == c[2].x);
  CHECK(c[2].y == c[3].y);
  CHECK(c[3].x == c[0].x);
  CHECK(r.width() / r.height() == Approx(aspect).epsilon(1e-9));
}

/// L-infinity distance from p to the segment [a, b] (convex piecewise linear
/// in the segment parameter: evaluate at all breakpoints).
double linf_distance(lers::Vec2 p, lers::Vec2 a, lers::Vec2 b) {
  const lers::Vec2 d = b - a;
  const lers::Vec2 q = p - a;
  std::vector<double> ts{0.0, 1.0};
  if (d.x != 0)
    ts.push_back(q.x / d.x);
  if (d.y != 0)
    ts.push_back(q.y / d.y);
  if (d.x != d.y)
    ts.push_back((q.x - q.y) / (d.x - d.y));
  if (d.x != -d.y)
    ts.push_back((q.x + q.y) / (d.x + d.y));
  double best = std::numeric_limits<double>::infinity();
  for (double t : ts) {
    t = std::clamp(t, 0.0, 1.0);
    best = std::min(best, std::max(std::abs(q.x - t * d.x),
                                   std::abs(q.y - t * d.y)));
  }
  return best;
}

/// Independent lower bound on the optimal square side: sample centres on a
/// grid and take twice the L-infinity distance to the boundary.
double grid_reference(const lers::Polygon& p, int resolution) {
  const auto box = lers::bounding_box(p);
  double best = 0.0;
  for (int i = 0; i <= resolution; ++i) {
    for (int j = 0; j <= resolution; ++j) {
      const lers::Vec2 c{box.min.x + box.width() * i / resolution,
                          box.min.y + box.height() * j / resolution};
      if (lers::locate(c, p) != lers::Location::inside)
        continue;
      double r = std::numeric_limits<double>::infinity();
      for (const lers::Ring& ring : lers::rings(p))
        for (std::size_t k = 0; k < ring.size(); ++k)
          r = std::min(r,
                       linf_distance(c, ring[k], ring[(k + 1) % ring.size()]));
      best = std::max(best, 2.0 * r);
    }
  }
  return best;
}

/// Random star-shaped polygon, optionally with a hole around the centre.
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
  if (hole) // inside the disk of radius 3 that every such star contains
    p.holes.push_back(shapes::regular(4 + n % 5, 1.5, {0.2, -0.3}, 0.4));
  return p;
}

lers::Polygon stretched(lers::Polygon p, double aspect) {
  for (lers::Ring* ring : {&p.outer})
    for (lers::Vec2& v : *ring)
      v.y *= aspect;
  for (lers::Ring& ring : p.holes)
    for (lers::Vec2& v : ring)
      v.y *= aspect;
  return p;
}

} // namespace

TEST_CASE("ap rejects invalid options", "[ap]") {
  lers::AxisParallelOptions options;
  options.aspect_ratio = 0.0;
  CHECK_THROWS_AS(
      lers::largest_axis_parallel_rectangle(shapes::l_shape(), options),
      std::invalid_argument);
}

TEST_CASE("ap: optimum touching the boundary", "[ap]") {
  const Method method = any_method();
  CAPTURE(::name(method));
  const lers::Polygon square{shapes::rect(0, 0, 10, 10), {}};
  const auto r = run(square, method);
  REQUIRE(r);
  check_shape(*r, 1.0);
  CHECK(r->area() == Approx(100.0));
  CHECK(lers::contains(square, *r));
}

TEST_CASE("ap: aspect ratio", "[ap]") {
  const Method method = any_method();
  CAPTURE(::name(method));
  const lers::Polygon box{shapes::rect(0, 0, 10, 10), {}};
  for (double aspect : {0.5, 2.0, 3.0}) {
    const auto r = run(box, method, aspect);
    REQUIRE(r);
    check_shape(*r, aspect);
    CHECK(r->area() == Approx(aspect >= 1 ? 100.0 / aspect : 100.0 * aspect));
    CHECK(lers::contains(box, *r));
  }
}

TEST_CASE("ap: L-shape", "[ap]") {
  const Method method = any_method();
  CAPTURE(::name(method));
  const lers::Polygon l = shapes::l_shape();
  const auto r = run(l, method);
  REQUIRE(r);
  CHECK(lers::contains(l, *r));
  CHECK(r->area() == Approx(16.0));
}

TEST_CASE("ap: polygon with a hole", "[ap]") {
  const Method method = any_method();
  CAPTURE(::name(method));
  const lers::Polygon f = shapes::frame();
  const auto r = run(f, method);
  REQUIRE(r);
  CHECK(lers::contains(f, *r));
  CHECK(r->area() == Approx(40.0 * 40.0));
}

TEST_CASE("ap: ring orientation does not matter", "[ap]") {
  const Method method = any_method();
  CAPTURE(::name(method));
  lers::Polygon f = shapes::frame();
  std::reverse(f.outer.begin(), f.outer.end());
  std::reverse(f.holes[0].begin(), f.holes[0].end());
  const auto r = run(f, method);
  REQUIRE(r);
  CHECK(r->area() == Approx(40.0 * 40.0));
}

TEST_CASE("ap: square pinned by reflex vertices only", "[ap]") {
  const Method method = any_method();
  CAPTURE(::name(method));
  // Four spikes poke into a 30x30 square; their tips touch the sides of the
  // optimal square (side 10, centred), so no corner touches the boundary.
  const lers::Polygon p{{{0, 0},   {14, 0},  {15, 10}, {16, 0},
                          {30, 0},  {30, 14}, {20, 15}, {30, 16},
                          {30, 30}, {16, 30}, {15, 20}, {14, 30},
                          {0, 30},  {0, 16},  {10, 15}, {0, 14}},
                         {}};
  const auto r = run(p, method);
  REQUIRE(r);
  CHECK(lers::contains(p, *r));
  CHECK(r->width() >= grid_reference(p, 300) * (1.0 - 1e-9));
}

TEST_CASE("ap finds the optimum on known shapes", "[ap]") {
  const auto [name, polygon, aspect] =
      GENERATE(table<const char*, lers::Polygon, double>({
          {"nonagon", shapes::nonagon(), 1.0},
          {"nonagon", shapes::nonagon(), 2.0},
          {"nonagon", shapes::nonagon(), 3.0},
          {"star", shapes::star(), 1.0},
          {"star", shapes::star(), 2.0},
          {"star", shapes::star(), 3.0},
          {"hexagon",
           lers::Polygon{shapes::regular(6, 10, {3, 4}, 0.3), {}}, 1.5},
      }));
  const Method method = any_method();
  CAPTURE(name, aspect, ::name(method));
  const auto r = run(polygon, method, aspect);
  REQUIRE(r);
  check_shape(*r, aspect);
  CHECK(lers::contains(polygon, *r));
  // In the stretched space the rectangle is a square of side width().
  CHECK(r->width() >=
        grid_reference(stretched(polygon, aspect), 200) * (1.0 - 1e-9));
}

TEST_CASE("ap is optimal and valid on random polygons", "[ap]") {
  const Method method = any_method();
  CAPTURE(::name(method));
  std::mt19937_64 rng(11);
  for (int t = 0; t < 60; ++t) {
    const lers::Polygon p = random_polygon(rng, t % 2 == 1);
    CAPTURE(t);
    const auto r = run(p, method);
    REQUIRE(r);
    REQUIRE(lers::contains(p, *r));
    REQUIRE(r->width() >= grid_reference(p, 120) * (1.0 - 1e-9));
  }
}

TEST_CASE("ap reports its search to an observer", "[ap]") {
  struct Counter : lers::AxisParallelObserver {
    int families = 0, probes = 0, rejected = 0, bests = 0;
    void begin_family(const lers::SweepFamily&) override { ++families; }
    void probe(double, const lers::Segment&,
               const std::vector<lers::Segment>&,
               const std::optional<lers::Rectangle>&) override {
      ++probes;
    }
    void reject_family(double) override { ++rejected; }
    void new_best(const lers::Rectangle&) override { ++bests; }
  } counter;
  lers::AxisParallelOptions options;
  options.method = lers::AxisParallelMethod::sweep;
  options.observer = &counter;
  REQUIRE(lers::largest_axis_parallel_rectangle(shapes::l_shape(), options));
  // 6 edges, one corner direction each... plus both directions for the
  // axis-parallel ones; the L-shape is fully axis-parallel: 12 corner
  // families and one reflex vertex with 2 admissible sides.
  CHECK(counter.families == 14);
  CHECK(counter.probes > counter.families);
  CHECK(counter.bests >= 1);
  CHECK(counter.rejected + counter.bests <= counter.families);
}

// --- divide and conquer specifics -------------------------------------------

namespace {

/// Integer skyline: many equal x coordinates, vertical edges on split lines,
/// collinear vertices; optionally unit-square holes.
lers::Polygon skyline(std::mt19937_64& rng, bool holes) {
  std::uniform_int_distribution<int> cols(2, 25), h(2, 12), w(1, 3);
  const int n = cols(rng);
  std::vector<double> xs{0.0}, hs;
  for (int i = 0; i < n; ++i) {
    hs.push_back(h(rng));
    xs.push_back(xs.back() + w(rng));
  }
  lers::Polygon p;
  p.outer = {{0, 0}, {xs.back(), 0}};
  for (int i = n - 1; i >= 0; --i) {
    p.outer.push_back({xs[static_cast<std::size_t>(i) + 1], hs[static_cast<std::size_t>(i)]});
    p.outer.push_back({xs[static_cast<std::size_t>(i)], hs[static_cast<std::size_t>(i)]});
  }
  if (holes)
    for (std::size_t i = 0; i < hs.size(); ++i)
      if (xs[i + 1] - xs[i] >= 2 && hs[i] >= 4 && rng() % 2)
        p.holes.push_back(shapes::rect(xs[i] + 0.5, 1, xs[i] + 1.5, 2));
  return p;
}

double width(const std::optional<lers::Rectangle>& r) {
  return r ? r->width() : 0.0;
}

} // namespace

TEST_CASE("dc: vertex-free bands never merge into a ghost band", "[ap][dc]") {
  // Hole H1 with a straight top at y = 40 and a wiggly bottom, a thin hole
  // at y = 70..71 and a wiggly outer top: in middle slabs the bands 40..70
  // (inside) and 70..71 (outside) have no vertices and are dropped. Without
  // the dead-side marks a child slab solved 40..71 as one quadrilateral and
  // reported a square of side 31 crossing the thin hole.
  lers::Polygon g;
  g.outer = {{0, 0}, {1000, 0}};
  for (int i = 50; i >= 0; --i)
    g.outer.push_back({20.0 * i, 98.0 + (i % 2)});
  lers::Ring h1{{1, 40}, {999, 40}};
  for (int i = 49; i >= 1; --i)
    h1.push_back({20.0 * i, 30.0 + (i % 2)});
  g.holes = {h1, shapes::rect(1, 70, 999, 71)};
  const auto dc = run(g, Method::divide_and_conquer);
  REQUIRE(dc);
  CHECK(lers::contains(g, *dc));
  CHECK(dc->width() == Approx(width(run(g, Method::sweep))).epsilon(1e-9));
  CHECK(dc->width() < 31.0);
}

TEST_CASE("dc and sweep agree on degenerate integer polygons", "[ap][dc]") {
  std::mt19937_64 rng(5);
  for (int t = 0; t < 300; ++t) {
    const lers::Polygon p = skyline(rng, t % 2 == 1);
    CAPTURE(t);
    const auto a = run(p, Method::sweep);
    const auto b = run(p, Method::divide_and_conquer);
    REQUIRE(b);
    REQUIRE(lers::contains(p, *b));
    REQUIRE(b->width() == Approx(width(a)).epsilon(1e-9));
  }
}

TEST_CASE("dc and sweep agree on random polygons and aspect ratios",
          "[ap][dc]") {
  std::mt19937_64 rng(23);
  std::uniform_real_distribution<double> aspect(0.2, 5.0);
  for (int t = 0; t < 300; ++t) {
    const lers::Polygon p = random_polygon(rng, t % 2 == 1);
    const double asp = aspect(rng);
    CAPTURE(t, asp);
    const auto a = run(p, Method::sweep, asp);
    const auto b = run(p, Method::divide_and_conquer, asp);
    REQUIRE(b);
    REQUIRE(lers::contains(p, *b));
    REQUIRE(b->width() / b->height() == Approx(asp).epsilon(1e-9));
    REQUIRE(b->width() == Approx(width(a)).epsilon(1e-9));
  }
}

// The ordered variant (global ranks instead of per-slab sorts, painted
// profiles) must reproduce the sorting variant exactly: same bands, chords,
// profiles and result, and no order assumption may fail.
TEST_CASE("dc ordered variant matches the sorting variant", "[ap][dc]") {
  std::mt19937_64 rng(11);
  std::uniform_real_distribution<double> aspect(0.2, 5.0);
  std::uniform_real_distribution<double> jitter(0.1, 0.9);
  std::vector<std::pair<lers::Polygon, double>> cases;
  for (int t = 0; t < 200; ++t)
    cases.emplace_back(skyline(rng, t % 2 == 1), 1.0);
  for (int t = 0; t < 200; ++t)
    cases.emplace_back(random_polygon(rng, t % 2 == 1), aspect(rng));
  for (int g : {5, 20}) { // tiny holes on a jittered grid: long chords
    lers::Polygon p{shapes::rect(0, 0, g, g), {}};
    for (int i = 0; i < g; ++i)
      for (int j = 0; j < g; ++j) {
        const double x = i + jitter(rng);
        const double y = j + jitter(rng);
        p.holes.push_back({{x, y}, {x, y + 0.01}, {x + 0.01, y}});
      }
    cases.emplace_back(p, 1.0);
  }
  for (std::size_t t = 0; t < cases.size(); ++t) {
    const auto& [polygon, asp] = cases[t];
    CAPTURE(t, asp);
    const lers::Polygon s = lers::detail::prepare_stretched(polygon, asp);
    double size[2] = {0.0, 0.0};
    lers::Rectangle square[2];
    lers::detail::DcStats stats;
    for (int ordered = 0; ordered < 2; ++ordered) {
      lers::detail::DcOptions o;
      o.ordered = ordered == 1;
      o.check = true;
      o.stats = &stats;
      lers::detail::divide_and_conquer_square(s, asp, 1e-9, nullptr,
                                               size[ordered], square[ordered],
                                               nullptr, o);
    }
    REQUIRE(size[1] == size[0]);
    REQUIRE(square[1].corners == square[0].corners);
    CHECK(stats.rank_cycles == 0);
    CHECK(stats.span_fallbacks == 0);
    CHECK(stats.event_fallbacks == 0);
    CHECK(stats.breakpoint_fallbacks == 0);
    CHECK(stats.band_mismatches == 0);
    CHECK(stats.chord_mismatches == 0);
    CHECK(stats.profile_mismatches == 0);
  }
}

// Cell steps find each chord's optimum exactly within a cell; the result
// must be valid and agree with bisection within the precision (bisection
// stops below the optimum, so cell steps may be slightly larger).
TEST_CASE("dc cell steps agree with bisection", "[ap][dc]") {
  std::mt19937_64 rng(13);
  std::uniform_real_distribution<double> aspect(0.2, 5.0);
  std::size_t decisions[2] = {0, 0};
  for (int t = 0; t < 400; ++t) {
    const bool sky = t % 2 == 0;
    const lers::Polygon p =
        sky ? skyline(rng, t % 4 == 0) : random_polygon(rng, t % 4 == 1);
    const double asp = sky ? 1.0 : aspect(rng);
    CAPTURE(t, asp);
    const lers::Polygon s = lers::detail::prepare_stretched(p, asp);
    double size[2] = {0.0, 0.0};
    lers::Rectangle square[2];
    lers::detail::DcStats stats[2];
    for (int cell = 0; cell < 2; ++cell) {
      lers::detail::DcOptions o;
      o.exact_size = false;
      o.cell_step = cell == 1;
      o.stats = &stats[cell];
      lers::detail::divide_and_conquer_square(s, asp, 1e-9, nullptr,
                                               size[cell], square[cell],
                                               nullptr, o);
    }
    REQUIRE(size[1] > 0.0);
    REQUIRE(lers::contains(s, square[1]));
    REQUIRE(size[1] == Approx(size[0]).epsilon(3e-9));
    CHECK(size[1] >= size[0] * (1.0 - 3e-9));
    decisions[0] += stats[0].decisions;
    decisions[1] += stats[1].decisions;
  }
  // Per polygon either may need more (pruning depends on the order in which
  // sizes improve), but in total the cell steps need fewer decisions.
  CHECK(decisions[1] < decisions[0]);
}

// The exact size search (two pointers over the window's cells) is the
// default. Bisection stops below each chord's optimum, so the exact result
// is never smaller beyond rounding and at most the precision larger.
TEST_CASE("dc exact size search agrees with bisection", "[ap][dc]") {
  std::mt19937_64 rng(17);
  std::uniform_real_distribution<double> aspect(0.2, 5.0);
  std::uniform_real_distribution<double> jitter(0.1, 0.9);
  std::vector<std::pair<lers::Polygon, double>> cases;
  for (int t = 0; t < 300; ++t)
    cases.emplace_back(skyline(rng, t % 2 == 1), 1.0);
  for (int t = 0; t < 300; ++t)
    cases.emplace_back(random_polygon(rng, t % 2 == 1), aspect(rng));
  for (int g : {5, 20}) {
    lers::Polygon p{shapes::rect(0, 0, g, g), {}};
    for (int i = 0; i < g; ++i)
      for (int j = 0; j < g; ++j) {
        const double x = i + jitter(rng);
        const double y = j + jitter(rng);
        p.holes.push_back({{x, y}, {x, y + 0.01}, {x + 0.01, y}});
      }
    cases.emplace_back(p, 1.0);
  }
  for (std::size_t t = 0; t < cases.size(); ++t) {
    const auto& [polygon, asp] = cases[t];
    CAPTURE(t, asp);
    const lers::Polygon s = lers::detail::prepare_stretched(polygon, asp);
    double size[2] = {0.0, 0.0};
    lers::Rectangle square[2];
    for (int exact = 0; exact < 2; ++exact) {
      lers::detail::DcOptions o;
      o.exact_size = exact == 1;
      o.lazy_certify = exact == 1; // also covers lazy certification
      lers::detail::divide_and_conquer_square(s, asp, 1e-9, nullptr,
                                               size[exact], square[exact],
                                               nullptr, o);
    }
    REQUIRE(size[1] > 0.0);
    REQUIRE(lers::contains(s, square[1]));
    // Certification may shrink by up to 1e-9 for rounding.
    REQUIRE(size[1] >= size[0] * (1.0 - 1e-9));
    REQUIRE(size[1] <= size[0] * (1.0 + 3e-9));
  }
}

TEST_CASE("dc reports slabs, splits and chords to an observer", "[ap][dc]") {
  struct Counter : lers::AxisParallelObserver {
    int begins = 0, ends = 0, splits = 0, chords = 0, tries = 0, fits = 0,
        bests = 0;
    int max_depth = 0;
    void begin_slab(double, double, std::size_t depth, std::size_t,
                    std::size_t) override {
      ++begins;
      max_depth = std::max(max_depth, static_cast<int>(depth));
    }
    void end_slab() override { ++ends; }
    void split(double) override { ++splits; }
    void chord(const lers::Segment&, const std::vector<lers::Vec2>&,
               const std::vector<lers::Vec2>&) override {
      ++chords;
    }
    void try_square(double size, const lers::Rectangle& r,
                    bool ok) override {
      ++tries;
      fits += ok ? 1 : 0;
      CHECK(r.width() == Approx(size));
    }
    void new_best(const lers::Rectangle&) override { ++bests; }
  } counter;
  lers::AxisParallelOptions options;
  options.method = Method::divide_and_conquer;
  options.observer = &counter;
  REQUIRE(lers::largest_axis_parallel_rectangle(shapes::star(), options));
  CHECK(counter.begins == counter.ends);
  CHECK(counter.splits >= 1);
  CHECK(counter.chords >= 1);
  // The exact size search reports one try per searched chord (bisection
  // also reports the rejected sizes).
  CHECK(counter.tries >= counter.fits);
  CHECK(counter.fits >= counter.bests);
  CHECK(counter.bests >= 1);
  CHECK(counter.max_depth <= 5); // 10 vertices: log2(10) + 1
}
