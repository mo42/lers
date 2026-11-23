#pragma once

// Internal: the merge step of the free-aspect search for orthogonal
// polygons, where both profiles of a chord are step functions.
//
// For step profiles the best crossing rectangle on a chord is the best pair
// (I_a, J_b) of Cartesian-tree intervals of lambda and rho, scored
// |I_a cap J_b| * (rho_b - lambda_a) (the pairs lemma). Nested pairs take
// linear time; crossing pairs are Chan's Problem 2.1 [Chan, SoCG 2021]:
//
//   given laminar sets S, T of open intervals (x_lo, x_hi) at heights y,
//   find s in S, t in T with t.lo < s.lo < t.hi < s.hi maximizing
//   (x[t.hi] - x[s.lo]) * (t.y - s.y).
//
// decide() is Chan's Theorem 2.3: an interval tree, lower envelopes of
// pseudo-rays (hyperbolas y_s + r / (x - x[s.lo])) and a recursion on
// blocks of size log n, O(n 2^O(log* n)) time. maximize() turns it into
// an optimization algorithm with the same expected time by Chan's
// randomized optimization technique [Chan, DCG 1999]. Small instances are
// solved by brute force (a constant-size base case).

#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace lers::detail::laminar {

/// Open interval (x[lo], x[hi]), lo < hi, at height y.
struct Seg {
  std::uint32_t lo = 0, hi = 0;
  double y = 0.0;
};

/// Endpoints are indices into x, which is non-decreasing (endpoints may
/// share positions and x values; ties never satisfy a strict inequality).
struct Instance {
  std::vector<double> x;
  std::vector<Seg> S, T;
};

struct Pair {
  std::int64_t s = -1, t = -1;
  double value = -std::numeric_limits<double>::infinity();
  bool found() const { return s >= 0; }
};

struct Stats {
  std::size_t decisions = 0;     ///< decide() calls (all recursion levels)
  std::size_t brute_pairs = 0;   ///< pairs tried in brute-force base cases
  std::size_t max_depth = 0;     ///< deepest decision recursion
};

/// Value of the pair, or -inf if t.lo < s.lo < t.hi < s.hi fails.
double value(const Instance& in, const Seg& s, const Seg& t);

/// Reference: best pair with value > r (or none), O(|S| |T|).
Pair brute_max(const Instance& in, double r);

/// Chan's decision algorithm: some pair with value > r, or none.
Pair decide(const Instance& in, double r, Stats* stats = nullptr);

/// Best pair with value > r (or none), expected O(decision time).
Pair maximize(const Instance& in, double r, std::mt19937_64& rng,
              Stats* stats = nullptr);

/// Result of the step-chord search: the window (lo, hi) and the extent
/// [left, right] of a feasible rectangle crossing the line.
struct StepResult {
  double area = -std::numeric_limits<double>::infinity();
  double lo = 0.0, hi = 0.0, left = 0.0, right = 0.0;
};

/// Largest crossing rectangle on a chord with step profiles, if its area
/// exceeds `best`. `y` holds the T + 1 breakpoints c0 = y[0] < ... <
/// y[T] = c1; `lam` / `rho` hold 2T + 1 atom values (point t at 2t, piece t
/// at 2t + 1; the points at the chord ends are not used). Requires
/// finite values (atoms with lam >= rho only give non-positive areas).
StepResult step_chord(const std::vector<double>& y,
                      const std::vector<double>& lam,
                      const std::vector<double>& rho, double best,
                      std::mt19937_64& rng, Stats* stats = nullptr);

/// Reference for step_chord: all windows with ends at breakpoints, O(T^3).
StepResult step_chord_brute(const std::vector<double>& y,
                            const std::vector<double>& lam,
                            const std::vector<double>& rho);

} // namespace lers::detail::laminar
