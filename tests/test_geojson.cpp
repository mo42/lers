#include <catch2/catch_test_macros.hpp>

#include "lers/io/geojson.hpp"

using lers::io::parse_geojson;

TEST_CASE("read sample FeatureCollection", "[geojson]") {
  const auto polygons =
      lers::io::read_geojson(LERS_TEST_DATA_DIR "/sample.geojson");
  REQUIRE(polygons.size() == 1);
  CHECK(polygons[0].outer ==
        lers::Ring{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}});
  CHECK(polygons[0].holes.empty());
}

TEST_CASE("Polygon with hole, closing vertex removed", "[geojson]") {
  const auto polygons = parse_geojson(R"({"type": "Polygon", "coordinates": [
      [[0,0],[10,0],[10,10],[0,10],[0,0]],
      [[2,2],[2,4],[4,4],[4,2],[2,2]]]})");
  REQUIRE(polygons.size() == 1);
  CHECK(polygons[0].outer.size() == 4);
  REQUIRE(polygons[0].holes.size() == 1);
  CHECK(polygons[0].holes[0].size() == 4);
}

TEST_CASE("MultiPolygon, nested collections, other geometries", "[geojson]") {
  const auto polygons = parse_geojson(R"({"type": "FeatureCollection",
    "features": [
      {"type": "Feature", "properties": {}, "geometry": {"type": "MultiPolygon",
       "coordinates": [[[[0,0],[1,0],[1,1],[0,0]]], [[[5,5],[6,5],[6,6],[5,5]]]]}},
      {"type": "Feature", "properties": {}, "geometry": null},
      {"type": "Feature", "properties": {},
       "geometry": {"type": "Point", "coordinates": [1, 2]}},
      {"type": "Feature", "properties": {}, "geometry": {
        "type": "GeometryCollection", "geometries": [
          {"type": "Polygon", "coordinates": [[[0,0],[2,0],[0,2,99],[0,0]]]}]}}
    ]})");
  REQUIRE(polygons.size() == 3);
  CHECK(polygons[1].outer[0] == lers::Vec2{5, 5});
  CHECK(polygons[2].outer[2] == lers::Vec2{0, 2}); // z ignored
}

TEST_CASE("malformed GeoJSON is rejected", "[geojson]") {
  using lers::io::GeoJsonError;
  CHECK_THROWS_AS(parse_geojson("{"), GeoJsonError);
  CHECK_THROWS_AS(parse_geojson("[]"), GeoJsonError);
  CHECK_THROWS_AS(parse_geojson(R"({"coordinates": []})"), GeoJsonError);
  CHECK_THROWS_AS(parse_geojson(R"({"type":"Polygon","coordinates":[]})"),
                  GeoJsonError);
  CHECK_THROWS_AS(
      parse_geojson(R"({"type":"Polygon","coordinates":[[[0,0],[1,1],[0,0]]]})"),
      GeoJsonError); // fewer than 3 distinct vertices
  CHECK_THROWS_AS(
      parse_geojson(R"({"type":"Polygon","coordinates":[[[0,"a"],[1,1],[2,0]]]})"),
      GeoJsonError);
  CHECK_THROWS_AS(lers::io::read_geojson("/does/not/exist.geojson"),
                  GeoJsonError);
}

TEST_CASE("rectangle round trip", "[geojson]") {
  const lers::Rectangle r{{{{0, 0}, {2, 0}, {2, 1}, {0, 1}}}};
  const auto polygons = parse_geojson(lers::io::to_geojson(r));
  REQUIRE(polygons.size() == 1);
  CHECK(polygons[0].outer ==
        lers::Ring(r.corners.begin(), r.corners.end()));
}
