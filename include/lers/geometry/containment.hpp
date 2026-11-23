#pragma once

#include "lers/geometry/polygon.hpp"
#include "lers/geometry/rectangle.hpp"
#include "lers/geometry/segment.hpp"

namespace lers {

/// Exact: the closed segment s has a point in the open interior of the convex
/// quadrilateral r (corners in boundary order, either orientation).
bool meets_interior(const Rectangle& r, const Segment& s);

/// Exact: the rectangle lies within the polygon, i.e. its interior contains
/// no boundary point of the polygon (outer ring or holes) and its centre is
/// inside the polygon. Touching the boundary is allowed.
///
/// Degenerate rectangles (zero area) are never contained.
bool contains(const Polygon& polygon, const Rectangle& r);

/// Largest factor f in [0, 1] (up to `tolerance`) such that r scaled by f
/// about its centre is contained in the polygon. 1 means r is valid; a value
/// slightly below 1 indicates a rounding-level violation.
double containment_factor(const Polygon& polygon, const Rectangle& r,
                          double tolerance = 1e-12);

} // namespace lers
