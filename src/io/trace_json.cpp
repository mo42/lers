#include "lers/io/trace_json.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include <nlohmann/json.hpp>

namespace lers::io {
namespace {

using nlohmann::json;

/// Round to 10 significant digits: plenty for drawing, much smaller output.
double round10(double v) {
  if (!std::isfinite(v) || v == 0.0)
    return v;
  char buffer[32];
  std::snprintf(buffer, sizeof buffer, "%.10g", v);
  return std::strtod(buffer, nullptr);
}

json point(Vec2 v) { return json::array({round10(v.x), round10(v.y)}); }

json segment(const Segment& s) {
  return json::array({point(s.start()), point(s.target())});
}

json rectangle(const Rectangle& r) {
  json a = json::array();
  for (Vec2 c : r.corners)
    a.push_back(point(c));
  return a;
}

json polyline(const std::vector<Vec2>& points) {
  json a = json::array();
  for (Vec2 v : points)
    a.push_back(point(v));
  return a;
}

/// Infinite slab walls become null.
json coordinate(double v) { return std::isfinite(v) ? json(round10(v)) : json(nullptr); }

json ring(const Ring& r) {
  json a = json::array();
  for (Vec2 v : r)
    a.push_back(point(v));
  return a;
}

} // namespace

struct JsonTraceRecorder::Impl {
  std::size_t max_events;
  std::size_t dropped = 0;
  double aspect = 1.0;
  std::string method = "sweep";
  double runtime_ms = -1.0;
  nlohmann::json polygons = nlohmann::json::array();
  nlohmann::json events = nlohmann::json::array();
  nlohmann::json result = nullptr;

  void add(nlohmann::json event) {
    if (events.size() >= max_events) {
      ++dropped;
      return;
    }
    events.push_back(std::move(event));
  }
};

JsonTraceRecorder::JsonTraceRecorder(std::size_t max_events)
    : impl_(std::make_unique<Impl>()) {
  impl_->max_events = max_events;
}

JsonTraceRecorder::~JsonTraceRecorder() = default;

void JsonTraceRecorder::set_aspect_ratio(double aspect) {
  impl_->aspect = aspect;
}

void JsonTraceRecorder::set_method(const std::string& method) {
  impl_->method = method;
}

void JsonTraceRecorder::set_runtime_ms(double ms) { impl_->runtime_ms = ms; }

void JsonTraceRecorder::set_result(const std::optional<Rectangle>& r) {
  impl_->result = r ? rectangle(*r) : nlohmann::json(nullptr);
}

std::string JsonTraceRecorder::json() const {
  const nlohmann::json document = {
      {"format", "lers-trace"},
      {"version", 3},
      {"algorithm", "ap"},
      {"method", impl_->method},
      {"runtime_ms", impl_->runtime_ms >= 0.0
                         ? nlohmann::json(impl_->runtime_ms)
                         : nlohmann::json(nullptr)},
      {"aspect_ratio", impl_->aspect},
      {"polygons", impl_->polygons},
      {"events", impl_->events},
      {"dropped_events", impl_->dropped},
      {"result", impl_->result},
  };
  return document.dump();
}

void JsonTraceRecorder::begin_polygon(const Polygon& polygon) {
  nlohmann::json holes = nlohmann::json::array();
  for (const Ring& h : polygon.holes)
    holes.push_back(ring(h));
  impl_->polygons.push_back({{"outer", ring(polygon.outer)}, {"holes", holes}});
  impl_->add({{"t", "polygon"}, {"i", impl_->polygons.size() - 1}});
}

void JsonTraceRecorder::begin_family(const SweepFamily& f) {
  nlohmann::json e = {{"t", "family"}, {"id", f.id}, {"which", f.which}};
  if (f.kind == SweepFamily::Kind::edge_corner) {
    e["kind"] = "edge";
    e["edge"] = segment(f.edge);
  } else {
    e["kind"] = "vertex";
    e["vertex"] = point(f.vertex);
  }
  impl_->add(std::move(e));
}

void JsonTraceRecorder::probe(double size, const Segment& track,
                              const std::vector<Segment>& forbidden,
                              const std::optional<Rectangle>& r) {
  nlohmann::json blocked = nlohmann::json::array();
  for (const Segment& s : forbidden)
    blocked.push_back(segment(s));
  impl_->add({{"t", "probe"},
              {"size", round10(size)},
              {"track", segment(track)},
              {"blocked", blocked},
              {"rect", r ? rectangle(*r) : nlohmann::json(nullptr)}});
}

void JsonTraceRecorder::reject_family(double best_size) {
  impl_->add({{"t", "reject"}, {"best", round10(best_size)}});
}

void JsonTraceRecorder::family_result(const Rectangle& r) {
  impl_->add({{"t", "result"}, {"rect", rectangle(r)}});
}

void JsonTraceRecorder::begin_slab(double x_min, double x_max,
                                   std::size_t depth, std::size_t edges,
                                   std::size_t vertices) {
  impl_->add({{"t", "slab"},
              {"a", coordinate(x_min)},
              {"b", coordinate(x_max)},
              {"d", depth},
              {"e", edges},
              {"v", vertices}});
}

void JsonTraceRecorder::end_slab() { impl_->add({{"t", "endslab"}}); }

void JsonTraceRecorder::band(const std::array<Vec2, 4>& quad) {
  nlohmann::json q = nlohmann::json::array();
  for (Vec2 v : quad)
    q.push_back(point(v));
  impl_->add({{"t", "band"}, {"quad", q}});
}

void JsonTraceRecorder::split(double x) {
  impl_->add({{"t", "split"}, {"x", round10(x)}});
}

void JsonTraceRecorder::chord(const Segment& c, const std::vector<Vec2>& left,
                              const std::vector<Vec2>& right) {
  impl_->add({{"t", "chord"},
              {"seg", segment(c)},
              {"left", polyline(left)},
              {"right", polyline(right)}});
}

void JsonTraceRecorder::try_square(double size, const Rectangle& r,
                                   bool fits) {
  impl_->add({{"t", "try"},
              {"size", round10(size)},
              {"rect", rectangle(r)},
              {"fits", fits}});
}

void JsonTraceRecorder::new_best(const Rectangle& r) {
  impl_->add({{"t", "best"}, {"rect", rectangle(r)}});
}

} // namespace lers::io
