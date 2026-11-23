// Chan's laminar pairs algorithm and the step-profile chord search,
// against brute force.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "lers/lers.hpp"
#include "lers/geometry/containment.hpp"
#include "axis_parallel/divide_conquer.hpp"
#include "axis_parallel/laminar_pairs.hpp"

namespace {

using namespace lers::detail::laminar;

/// Laminar family: the Cartesian-tree intervals of a random sequence of
/// M values from a small range (ties included), as segments over the
/// positions 0..M, keeping each with probability `keep`.
std::vector<Seg> random_laminar(std::size_t M, std::mt19937_64& rng,
                                double keep) {
  std::uniform_int_distribution<int> val(0, static_cast<int>(M / 2 + 2));
  std::uniform_real_distribution<double> y(-5.0, 5.0);
  std::bernoulli_distribution take(keep);
  std::vector<int> v(M);
  for (int& e : v)
    e = val(rng);
  std::vector<Seg> out;
  for (std::size_t i = 0; i < M; ++i) {
    std::size_t L = i, R = i;
    while (L > 0 && v[L - 1] <= v[i] && !(v[L - 1] == v[i]))
      --L;
    while (L > 0 && v[L - 1] < v[i])
      --L;
    while (R + 1 < M && v[R + 1] <= v[i])
      ++R;
    if (take(rng))
      out.push_back({static_cast<std::uint32_t>(L),
                     static_cast<std::uint32_t>(R + 1), y(rng)});
  }
  return out;
}

Instance random_instance(std::size_t M, std::mt19937_64& rng, double keep) {
  Instance in;
  std::uniform_real_distribution<double> gap(0.1, 2.0);
  double x = 0.0;
  for (std::size_t p = 0; p <= M; ++p)
    in.x.push_back(x += gap(rng));
  in.S = random_laminar(M, rng, keep);
  in.T = random_laminar(M, rng, keep);
  return in;
}

bool laminar(const std::vector<Seg>& f) {
  for (const Seg& a : f)
    for (const Seg& b : f) {
      const bool disjoint = a.hi <= b.lo || b.hi <= a.lo;
      const bool nested = (a.lo <= b.lo && b.hi <= a.hi) ||
                          (b.lo <= a.lo && a.hi <= b.hi);
      if (!disjoint && !nested)
        return false;
    }
  return true;
}

} // namespace

TEST_CASE("random families are laminar", "[laminar]") {
  std::mt19937_64 rng(1);
  for (int it = 0; it < 50; ++it) {
    const Instance in = random_instance(40, rng, 0.8);
    REQUIRE(laminar(in.S));
    REQUIRE(laminar(in.T));
  }
}

TEST_CASE("decide matches brute force", "[laminar]") {
  std::mt19937_64 rng(2);
  for (std::size_t M : {5u, 30u, 100u, 300u, 1000u}) {
    for (int it = 0; it < (M >= 300 ? 15 : 60); ++it) {
      const Instance in = random_instance(M, rng, 0.9);
      const Pair best = brute_max(in, -1e300);
      if (!best.found())
        continue;
      for (double f : {0.0, 0.5, 0.9, 0.999, 1.0, 1.5}) {
        const double r = best.value >= 0 ? best.value * f : best.value / (f + 1e-3);
        const Pair p = decide(in, r);
        INFO("M=" << M << " it=" << it << " f=" << f << " best="
                  << best.value);
        REQUIRE(p.found() == (best.value > r));
        if (p.found()) {
          const double v = value(in, in.S[static_cast<std::size_t>(p.s)],
                                 in.T[static_cast<std::size_t>(p.t)]);
          REQUIRE(v > r);
          REQUIRE(v == p.value);
        }
      }
    }
  }
}

TEST_CASE("maximize matches brute force", "[laminar]") {
  std::mt19937_64 rng(3);
  for (std::size_t M : {10u, 100u, 400u, 2000u}) {
    for (int it = 0; it < (M >= 400 ? 10 : 50); ++it) {
      const Instance in = random_instance(M, rng, 0.9);
      const Pair best = brute_max(in, 0.0);
      const Pair p = maximize(in, 0.0, rng);
      INFO("M=" << M << " it=" << it);
      REQUIRE(p.found() == best.found());
      if (best.found())
        REQUIRE(p.value == best.value);
    }
  }
}

TEST_CASE("step chord matches all windows", "[laminar]") {
  // Also checks the pairs lemma: the pair formula equals the window optimum.
  std::mt19937_64 rng(4);
  for (std::size_t T : {1u, 2u, 3u, 8u, 40u, 200u, 600u}) {
    for (int it = 0; it < (T >= 200 ? 20 : 300); ++it) {
      std::uniform_real_distribution<double> gap(0.1, 2.0);
      std::uniform_int_distribution<int> step(0, 6); // coarse: many ties
      std::vector<double> y{0.0};
      for (std::size_t t = 0; t < T; ++t)
        y.push_back(y.back() + gap(rng));
      std::vector<double> lam(2 * T + 1), rho(2 * T + 1);
      for (std::size_t k = 0; k <= 2 * T; ++k) {
        lam[k] = -1.0 - step(rng);
        rho[k] = 1.0 + step(rng);
      }
      for (std::size_t t = 1; t < T; ++t) { // points: extreme of neighbours
        lam[2 * t] = std::max({lam[2 * t], lam[2 * t - 1], lam[2 * t + 1]});
        rho[2 * t] = std::min({rho[2 * t], rho[2 * t - 1], rho[2 * t + 1]});
      }
      const StepResult want = step_chord_brute(y, lam, rho);
      const StepResult got = step_chord(y, lam, rho, 0.0, rng);
      INFO("T=" << T << " it=" << it);
      REQUIRE(got.area == Catch::Approx(want.area).epsilon(1e-12));
      // The reported rectangle is feasible and has the reported area.
      const auto a = static_cast<std::size_t>(
          std::lower_bound(y.begin(), y.end(), got.lo) - y.begin());
      const auto b = static_cast<std::size_t>(
          std::lower_bound(y.begin(), y.end(), got.hi) - y.begin());
      REQUIRE(a < b);
      for (std::size_t k = 2 * a + 1; k < 2 * b; ++k) {
        REQUIRE(lam[k] <= got.left);
        REQUIRE(got.right <= rho[k]);
      }
      REQUIRE((got.hi - got.lo) * (got.right - got.left) ==
              Catch::Approx(got.area).epsilon(1e-12));
      // A threshold at the optimum finds nothing.
      REQUIRE(step_chord(y, lam, rho, want.area, rng).area ==
              -std::numeric_limits<double>::infinity());
    }
  }
}

TEST_CASE("free aspect hands quadratic step chords to laminar pairs",
          "[laminar][free]") {
  // Hyperbolic staircase with steps (K / k, k): every corner rectangle has
  // area K, so the record walk cannot prune and needs Theta(T^2) steps on
  // the chords through the steps; the budget hands them to step_chord.
  const int K = 8000;
  lers::Polygon p;
  p.outer.push_back({0, 0});
  p.outer.push_back({double(K), 0});
  for (int k = 1; k < K; ++k) {
    p.outer.push_back({double(K) / k, double(k)});
    p.outer.push_back({double(K) / (k + 1), double(k)});
  }
  p.outer.push_back({1.0, double(K)});
  p.outer.push_back({0, double(K)});
  double area[2];
  std::size_t fallbacks[2];
  for (int m = 0; m < 2; ++m) {
    lers::detail::DcStats st;
    lers::detail::DcOptions o;
    o.free_aspect = true;
    o.step_merge = m == 1;
    o.stats = &st;
    double best = 0.0;
    lers::Rectangle r;
    lers::detail::divide_and_conquer_square(
        lers::detail::prepare_stretched(p, 1.0), 1.0, 1e-12, nullptr, best, r,
        nullptr, o);
    area[m] = best;
    fallbacks[m] = st.area_step_chords;
    CHECK(lers::contains(lers::detail::prepare_stretched(p, 1.0), r));
  }
  CHECK(fallbacks[0] == 0);
  CHECK(fallbacks[1] > 0);
  CHECK(area[0] == Catch::Approx(K).epsilon(1e-12));
  CHECK(area[1] == area[0]);
}
