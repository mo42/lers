#pragma once

#include <memory>
#include <string>

#include "lers/axis_parallel.hpp"

namespace lers::io {

/// Records the steps of the `ap` search (sweep or divide and conquer) and
/// serializes them as JSON for tools/trace_viewer.html.
///
/// Usage:
///   JsonTraceRecorder trace;
///   options.observer = &trace;
///   auto r = largest_axis_parallel_rectangle(polygons, options);
///   trace.set_result(r);
///   write(trace.json());
class JsonTraceRecorder : public AxisParallelObserver {
public:
  /// `max_events` bounds the trace size; later events are counted, not kept.
  explicit JsonTraceRecorder(std::size_t max_events = 2'000'000);
  ~JsonTraceRecorder() override;

  void set_aspect_ratio(double aspect);
  /// "sweep" or "dc"; shown by the viewer.
  void set_method(const std::string& method);
  /// Running time of the search without recording, in milliseconds.
  void set_runtime_ms(double ms);
  void set_result(const std::optional<Rectangle>& result);
  std::string json() const;

  void begin_polygon(const Polygon& polygon) override;
  void begin_family(const SweepFamily& family) override;
  void probe(double size, const Segment& track,
             const std::vector<Segment>& forbidden,
             const std::optional<Rectangle>& rectangle) override;
  void reject_family(double best_size) override;
  void family_result(const Rectangle& rectangle) override;
  void begin_slab(double x_min, double x_max, std::size_t depth,
                  std::size_t edges, std::size_t vertices) override;
  void end_slab() override;
  void band(const std::array<Vec2, 4>& quad) override;
  void split(double x) override;
  void chord(const Segment& chord, const std::vector<Vec2>& left,
             const std::vector<Vec2>& right) override;
  void try_square(double size, const Rectangle& rectangle,
                  bool fits) override;
  void new_best(const Rectangle& rectangle) override;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace lers::io
