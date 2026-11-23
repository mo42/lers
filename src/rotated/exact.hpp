#pragma once

// Internal: exact `rr`, branch and bound over the rotation angle
// (docs/RR_DESIGN.md).

#include <optional>

#include "lers/rotated.hpp"

namespace lers::detail {

std::optional<Rectangle> exact_rotated_rectangle(const MultiPolygon& polygons,
                                                 const RotatedOptions& options);

} // namespace lers::detail
