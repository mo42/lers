#pragma once

// Internal: divide and conquer search for `ap` (see docs/DC_DESIGN.md).

#include <cstddef>

#include "lers/axis_parallel.hpp"

namespace lers::detail {

/// Counters of the ordered variant (docs/DC_DESIGN.md, section 9). A
/// "fallback" is a place where an order assumed from the global ranks did
/// not hold and the slab sorted instead; "mismatch" counts are only
/// collected with `check`.
struct DcStats {
  std::size_t rank_cycles = 0;        ///< edges ranked after a cycle
  std::size_t span_fallbacks = 0;     ///< spanning edges out of order
  std::size_t event_fallbacks = 0;    ///< split-line events out of order
  std::size_t breakpoint_fallbacks = 0; ///< profile breakpoints out of order
  std::size_t band_mismatches = 0;    ///< check: band differs from search
  std::size_t profile_mismatches = 0; ///< check: profile differs from sweep
  std::size_t chord_mismatches = 0;   ///< check: chords differ
  std::size_t slabs = 0;
  std::size_t profiles = 0;
  double rank_seconds = 0.0; ///< computing the two global ranks
  std::size_t decisions = 0;      ///< window scans (size decisions)
  std::size_t first_rejections = 0; ///< chords rejected by the first one
  std::size_t cell_searches = 0;  ///< cell step: chords that found a square
  std::size_t cell_lps = 0;       ///< cell step: cell LPs solved
  std::size_t lazy_reruns = 0;    ///< final square failed: eager rerun
  std::size_t area_chords = 0;    ///< free aspect: chords searched
  std::size_t area_cells = 0;     ///< free aspect: cells in those chords
  std::size_t area_visits = 0;    ///< free aspect: cell pairs visited
  std::size_t area_pairs = 0;     ///< free aspect: cell pairs solved
  double area_seconds = 0.0;      ///< free aspect: time in the chord search
  std::size_t area_step_chords = 0; ///< free aspect: chords finished by
                                    ///< the laminar pairs algorithm
  std::size_t area_step_decisions = 0; ///< their decision calls
};

struct DcOptions {
  /// Inherit orders from two global ranks of the edges (by y and by x)
  /// instead of sorting per slab, and build profiles by painting in rank
  /// order: O(k alpha(k)) per slab instead of O(k log k).
  bool ordered = false;
  /// Size search per chord by exact cell steps (DC_DESIGN.md 9.7) instead
  /// of bisection: 2.3x fewer decisions, same running time (measured).
  bool cell_step = false;
  /// Exact size per chord in one O(T) two-pointer pass over the window's
  /// cells (DC_DESIGN.md 10): no bisection. Takes precedence; false selects
  /// bisection (or cell steps).
  bool exact_size = true;
  /// Certify only the final square (exactly, O(n)) instead of every
  /// improvement; rerun with eager certification if it fails beyond a
  /// rounding-level shrink. Ignored with an observer (traces stay exact).
  bool lazy_certify = true;
  /// Maximize the area over all aspect ratios instead of the square size
  /// (docs/FREE_ASPECT_DESIGN.md). Then `best_size` is an area, the polygon
  /// is prepared with aspect 1, and `precision` is unused (exact up to
  /// rounding; results are certified).
  bool free_aspect = false;
  /// Free aspect: chords with step profiles (orthogonal polygons) whose
  /// record walk exceeds O(T) steps are finished by Chan's laminar pairs
  /// algorithm, so they cost O(T 2^O(log* T)) expected instead of O(T^2).
  bool step_merge = true;
  /// Ordered variant: compare every band and profile with the sorting one.
  bool check = false;
  DcStats* stats = nullptr;
};

/// Largest axis-parallel square in a prepared polygon: y already multiplied
/// by `aspect`, outer ring counterclockwise, holes clockwise, no repeated
/// vertices. If a square larger than `best_size` is found (and certified with
/// exact predicates), `best_size` and `best_square` are updated (stretched
/// coordinates). Observer coordinates are mapped back with y / aspect.
///
/// `best_size` acts as a threshold: if no square is found, none larger than
/// `best_size * (1 + 4 * precision)` exists. If `raw_size` is set, it
/// receives the size of the best square before a rounding-level shrink in
/// the certification (an upper bound needs that one; 0 if none found).
void divide_and_conquer_square(const Polygon& stretched, double aspect,
                               double precision,
                               AxisParallelObserver* observer,
                               double& best_size, Rectangle& best_square,
                               double* raw_size = nullptr,
                               const DcOptions& dc_options = {});

/// Copy of the polygon with y multiplied by `aspect`, outer ring
/// counterclockwise, holes clockwise (as divide_and_conquer_square needs).
Polygon prepare_stretched(const Polygon& polygon, double aspect);

} // namespace lers::detail
