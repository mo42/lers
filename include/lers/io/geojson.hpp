#pragma once

#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>

#include "lers/geometry/polygon.hpp"
#include "lers/geometry/rectangle.hpp"

namespace lers::io {

class GeoJsonError : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

/// Parse all Polygon and MultiPolygon geometries of a GeoJSON document.
///
/// Accepts a bare geometry, a Feature, a FeatureCollection or a
/// GeometryCollection (nested arbitrarily). Other geometry types are ignored.
/// Rings are normalized: the repeated closing vertex and consecutive duplicate
/// vertices are removed. Coordinates beyond x and y are ignored.
///
/// @throws GeoJsonError on malformed input.
MultiPolygon parse_geojson(std::string_view text);

/// Read and parse a GeoJSON file. @throws GeoJsonError.
MultiPolygon read_geojson(const std::filesystem::path& path);

/// Serialize a rectangle as a GeoJSON Feature with a closed Polygon geometry.
std::string to_geojson(const Rectangle& rectangle);

} // namespace lers::io
