// Baseline for `ap`: the "pole of inaccessibility" search of Mapbox's
// polylabel (best-first quadtree over cells), with the L-infinity distance,
// so that the inscribed disk is an axis-parallel square.
#pragma once

#include <cstddef>
#include <optional>

#include "lers/geometry/polygon.hpp"
#include "lers/geometry/rectangle.hpp"

namespace lers::bench {

struct PolylabelStats {
  std::size_t cells = 0; ///< distance evaluations, O(n) each
};

/// Largest rectangle of aspect ratio `aspect` (width / height) up to the
/// relative precision `epsilon`: the side found is at least
/// OPT / (1 + epsilon) in exact arithmetic. Not certified.
std::optional<Rectangle> polylabel_linf_rectangle(const Polygon& polygon,
                                                  double aspect,
                                                  double epsilon,
                                                  PolylabelStats* stats = nullptr);

} // namespace lers::bench
