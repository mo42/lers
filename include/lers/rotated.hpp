#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>

#include "lers/geometry/polygon.hpp"
#include "lers/geometry/rectangle.hpp"

namespace lers {

/// Search method of `rr`.
enum class RotatedMethod {
  /// Randomized: squares touching three sampled edges. Valid results, no
  /// optimality guarantee.
  sampling,
  /// Branch and bound over the rotation angle with the exact `ap` per angle
  /// and a certified upper bound (docs/RR_DESIGN.md).
  exact,
};

/// Outcome of an exact search.
struct RotatedStats {
  /// Number of `ap` evaluations (angles).
  std::size_t evaluations = 0;
  /// Certified relative precision of the result in size (side length): no
  /// rectangle of any rotation is larger than the result by more than this
  /// factor (area: squared). At most `relative_precision` unless the
  /// evaluation budget ran out.
  double certified_precision = 0.0;
  /// True if the search stopped at `max_evaluations`.
  bool budget_exhausted = false;
};

struct RotatedOptions {
  /// Desired width / height ratio of the rectangle.
  double aspect_ratio = 1.0;

  RotatedMethod method = RotatedMethod::exact;

  // --- exact ---

  /// Target relative precision (in size) of the exact search.
  double relative_precision = 1e-9;

  /// Evaluation budget of the exact search; it then reports the precision it
  /// certified (see RotatedStats).
  std::size_t max_evaluations = 2000;

  /// Filled by the exact search if set.
  RotatedStats* stats = nullptr;

  // --- sampling ---

  /// Number of sampling rounds per polygon. Default: n^2 for n vertices.
  std::optional<std::size_t> iterations;

  /// Seed of the default random sampler.
  std::uint64_t seed = 42;

  /// Optional custom sampler returning a uniformly random index in [0, n).
  /// Overrides `seed`; useful for reproducing a specific random sequence.
  std::function<std::size_t(std::size_t n)> sampler;
};

/// Largest arbitrarily rotated rectangle of the given aspect ratio inside a
/// polygon with holes (algorithm `rr`). The result always lies within the
/// polygon (certified exactly).
///
/// - `exact`: optimal up to the certified precision (RotatedStats).
/// - `sampling`: each round samples three polygon edges and constructs the
///   largest squares touching all three, then shrinks them to avoid all
///   other edges; no optimality guarantee.
///
/// @return std::nullopt if no non-degenerate rectangle was found.
std::optional<Rectangle>
largest_rotated_rectangle(const Polygon& polygon,
                          const RotatedOptions& options = {});

/// Largest result over all polygons of a multipolygon.
std::optional<Rectangle>
largest_rotated_rectangle(const MultiPolygon& polygons,
                          const RotatedOptions& options = {});

} // namespace lers
