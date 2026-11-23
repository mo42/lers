#include "lers/io/geojson.hpp"

#include <fstream>
#include <sstream>

#include <nlohmann/json.hpp>

namespace lers::io {
namespace {

using nlohmann::json;

Vec2 parse_position(const json& position) {
  if (!position.is_array() || position.size() < 2 || !position[0].is_number() ||
      !position[1].is_number())
    throw GeoJsonError("GeoJSON position must be an array of >= 2 numbers");
  return {position[0].get<double>(), position[1].get<double>()};
}

Ring parse_ring(const json& coordinates) {
  if (!coordinates.is_array())
    throw GeoJsonError("GeoJSON linear ring must be an array of positions");
  Ring ring;
  ring.reserve(coordinates.size());
  for (const json& position : coordinates)
    ring.push_back(parse_position(position));
  ring = normalized(std::move(ring));
  if (ring.size() < 3)
    throw GeoJsonError("GeoJSON linear ring has fewer than 3 distinct vertices");
  return ring;
}

Polygon parse_polygon(const json& coordinates) {
  if (!coordinates.is_array() || coordinates.empty())
    throw GeoJsonError("GeoJSON Polygon needs at least one linear ring");
  Polygon polygon;
  polygon.outer = parse_ring(coordinates[0]);
  for (std::size_t i = 1; i < coordinates.size(); ++i)
    polygon.holes.push_back(parse_ring(coordinates[i]));
  return polygon;
}

const json& member(const json& object, const char* key) {
  const auto it = object.find(key);
  if (it == object.end())
    throw GeoJsonError(std::string("GeoJSON object is missing '") + key + "'");
  return *it;
}

void collect(const json& object, MultiPolygon& out) {
  if (object.is_null())
    return; // e.g. a Feature with "geometry": null
  if (!object.is_object())
    throw GeoJsonError("GeoJSON value must be an object");
  const json& type_value = member(object, "type");
  if (!type_value.is_string())
    throw GeoJsonError("GeoJSON 'type' must be a string");
  const std::string type = type_value.get<std::string>();

  if (type == "FeatureCollection") {
    const json& features = member(object, "features");
    if (!features.is_array())
      throw GeoJsonError("GeoJSON 'features' must be an array");
    for (const json& feature : features)
      collect(feature, out);
  } else if (type == "Feature") {
    collect(member(object, "geometry"), out);
  } else if (type == "GeometryCollection") {
    const json& geometries = member(object, "geometries");
    if (!geometries.is_array())
      throw GeoJsonError("GeoJSON 'geometries' must be an array");
    for (const json& geometry : geometries)
      collect(geometry, out);
  } else if (type == "Polygon") {
    out.push_back(parse_polygon(member(object, "coordinates")));
  } else if (type == "MultiPolygon") {
    const json& polygons = member(object, "coordinates");
    if (!polygons.is_array())
      throw GeoJsonError("GeoJSON MultiPolygon coordinates must be an array");
    for (const json& polygon : polygons)
      out.push_back(parse_polygon(polygon));
  }
  // Points, lines etc. are irrelevant here and silently skipped.
}

} // namespace

MultiPolygon parse_geojson(std::string_view text) {
  json document;
  try {
    document = json::parse(text);
  } catch (const json::parse_error& e) {
    throw GeoJsonError(std::string("Invalid JSON: ") + e.what());
  }
  MultiPolygon result;
  collect(document, result);
  return result;
}

MultiPolygon read_geojson(const std::filesystem::path& path) {
  std::ifstream file(path, std::ios::binary);
  if (!file)
    throw GeoJsonError("Unable to open file: " + path.string());
  std::ostringstream buffer;
  buffer << file.rdbuf();
  return parse_geojson(buffer.str());
}

std::string to_geojson(const Rectangle& rectangle) {
  json ring = json::array();
  for (Vec2 c : rectangle.corners)
    ring.push_back({c.x, c.y});
  ring.push_back({rectangle.corners[0].x, rectangle.corners[0].y});
  const json feature = {
      {"type", "Feature"},
      {"properties", json::object()},
      {"geometry", {{"type", "Polygon"}, {"coordinates", json::array({ring})}}},
  };
  return feature.dump();
}

} // namespace lers::io
