// Baseline for `ap`: the largest axis-parallel square from the L-infinity
// segment Voronoi diagram of CGAL (Cheilaris, Dey, Papadopoulou).
#pragma once

#include <cstddef>
#include <optional>

#include "lers/geometry/polygon.hpp"
#include "lers/geometry/rectangle.hpp"

namespace lers::bench {

struct LinfStats {
  double build_seconds = 0.0;    ///< inserting the sites
  double scan_seconds = 0.0;     ///< scanning the Voronoi vertices
  std::size_t voronoi_vertices = 0;
  std::size_t located = 0;       ///< vertices classified by point location
  // Brute-force check of the result (only computed if stats are requested).
  double check_distance_ratio = 1.0; ///< reported / true L-infinity distance
  bool check_inside = true;          ///< centre inside the polygon
};

/// Largest rectangle of the given aspect ratio (width / height) in `polygon`,
/// computed as the largest L-infinity disk centred at a Voronoi vertex of
/// the stretched polygon's edges. The result is not certified.
std::optional<Rectangle> linf_voronoi_rectangle(const Polygon& polygon,
                                                double aspect,
                                                LinfStats* stats = nullptr);

} // namespace lers::bench
