#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

#include "lers/geometry/polygon.hpp"
#include "lers/geometry/rectangle.hpp"
#include "lers/geometry/segment.hpp"

namespace lers {

/// A one-parameter family of candidate squares searched by `ap`.
///
/// Every maximal empty square touches the polygon boundary either with a
/// corner lying on an edge, or with a side touching a (reflex) vertex. A
/// family fixes this contact and slides it: the corner along the edge, or the
/// square along its side past the vertex. For each size the positions that
/// make an edge enter the square form one interval per edge.
struct SweepFamily {
  enum class Kind { edge_corner, vertex_side };
  Kind kind = Kind::edge_corner;
  std::size_t id = 0;
  /// edge_corner: the edge the corner slides along.
  Segment edge;
  /// vertex_side: the vertex touching the square side.
  Vec2 vertex;
  /// edge_corner: touching corner (0 lower left, 1 lower right, 2 upper
  /// right, 3 upper left). vertex_side: touching side (0 left, 1 right,
  /// 2 bottom, 3 top).
  int which = 0;
};

/// Receives the steps of the `ap` search, e.g. for visualization. All
/// coordinates are in the input coordinate system; `size` is the rectangle
/// width. The sweep reports families and probes, divide and conquer reports
/// slabs, bands, split lines and chords; both report new best rectangles.
class AxisParallelObserver {
public:
  virtual ~AxisParallelObserver() = default;
  /// A new polygon of the input is searched.
  virtual void begin_polygon(const Polygon& /*polygon*/) {}

  // --- sweep -------------------------------------------------------------
  /// Searching a family starts.
  virtual void begin_family(const SweepFamily& /*family*/) {}
  /// Test whether the family admits a rectangle of the given size. `track`
  /// is the path of the sliding contact for this size and `forbidden` the
  /// parts of it blocked by edges; `rectangle` is set if feasible.
  virtual void probe(double /*size*/, const Segment& /*track*/,
                     const std::vector<Segment>& /*forbidden*/,
                     const std::optional<Rectangle>& /*rectangle*/) {}
  /// The family cannot beat the current best and is skipped.
  virtual void reject_family(double /*best_size*/) {}
  /// The best rectangle of the current family.
  virtual void family_result(const Rectangle& /*rectangle*/) {}

  // --- divide and conquer --------------------------------------------------
  /// Entering the vertical slab x_min <= x <= x_max (walls may be infinite)
  /// with the given numbers of edges and inside vertices.
  virtual void begin_slab(double /*x_min*/, double /*x_max*/,
                          std::size_t /*depth*/, std::size_t /*edges*/,
                          std::size_t /*vertices*/) {}
  /// Leaving the current slab.
  virtual void end_slab() {}
  /// The search in a vertex-free band of the slab starts (a quadrilateral
  /// inside the polygon, given counterclockwise). `try_square` events follow.
  virtual void band(const std::array<Vec2, 4>& /*quad*/) {}
  /// The current slab is split at x.
  virtual void split(double /*x*/) {}
  /// The search on a chord of the split line inside the polygon starts, with
  /// the nearest boundary to its left and right (polylines from bottom to
  /// top; empty if the chord is too short to beat the best). `try_square`
  /// events follow.
  virtual void chord(const Segment& /*chord*/,
                     const std::vector<Vec2>& /*left*/,
                     const std::vector<Vec2>& /*right*/) {}
  /// One size tested in the current band or chord. If it fits, `rectangle`
  /// is the rectangle found; otherwise it is the best placement the test
  /// found, which overlaps the boundary.
  virtual void try_square(double /*size*/, const Rectangle& /*rectangle*/,
                          bool /*fits*/) {}

  // --- both ----------------------------------------------------------------
  /// A new overall best rectangle.
  virtual void new_best(const Rectangle& /*rectangle*/) {}
};

/// Search strategy of `ap`. Both are exact up to `relative_precision`.
enum class AxisParallelMethod {
  /// Slide every boundary contact along its edge or vertex
  /// (O(n^2 log n) worst case).
  sweep,
  /// Vertical slabs, median split, merge across the split line
  /// (O(n log n) subproblem size; see docs/DC_DESIGN.md).
  divide_and_conquer,
};

struct AxisParallelOptions {
  /// Desired width / height ratio of the rectangle. The polygon is stretched
  /// vertically by this factor, the largest square is searched and the result
  /// is mapped back.
  double aspect_ratio = 1.0;

  /// Relative precision of the size search (bisection stops below it).
  double relative_precision = 1e-12;

  /// Search strategy.
  AxisParallelMethod method = AxisParallelMethod::divide_and_conquer;

  /// Optional observer of the search steps (not owned).
  AxisParallelObserver* observer = nullptr;
};

/// Largest axis-parallel rectangle of the given aspect ratio inside a polygon
/// with holes (algorithm `ap`).
///
/// Exact up to `relative_precision`: every candidate contact family is
/// optimized along its sliding parameter. The returned rectangle is verified
/// with exact predicates to lie within the polygon (touching the boundary is
/// allowed).
///
/// @return std::nullopt if the polygon has no interior.
std::optional<Rectangle>
largest_axis_parallel_rectangle(const Polygon& polygon,
                                const AxisParallelOptions& options = {});

/// Largest result over all polygons of a multipolygon.
std::optional<Rectangle>
largest_axis_parallel_rectangle(const MultiPolygon& polygons,
                                const AxisParallelOptions& options = {});

/// Largest-area axis-parallel rectangle of any aspect ratio inside a polygon
/// with holes (free aspect; docs/FREE_ASPECT_DESIGN.md). Divide and conquer
/// with an exact area optimization per chord and band; exact up to rounding,
/// and the result is verified with exact predicates. The observer receives
/// slabs, bands, splits, chords and new best rectangles.
///
/// @return std::nullopt if the polygon has no interior.
std::optional<Rectangle>
largest_axis_parallel_rectangle_free_aspect(const Polygon& polygon,
                                           AxisParallelObserver* observer = nullptr);

/// Largest result over all polygons of a multipolygon.
std::optional<Rectangle>
largest_axis_parallel_rectangle_free_aspect(const MultiPolygon& polygons,
                                           AxisParallelObserver* observer = nullptr);

} // namespace lers
