// Benchmark of `rr` methods (rectangles of fixed aspect, any orientation).
//
//   bench_rr [-a aspect] -m methods --csv file files...
//
// methods: comma separated list of
//   bnb:E        certified branch and bound with a budget of E evaluations
//   grid-dc:K    K uniformly spaced angles, D&C oracle without thresholds
//   grid-linf:K  K uniformly spaced angles, CGAL L-infinity Voronoi oracle
//   sampling:R   sampling heuristic with R rounds
//
// External methods (largestRect, run in Node):
//   bench_rr --export polygons.json files...    write the parsed polygons
//   bench_rr --eval rects.csv --csv out.csv files...
//        rects.csv: input,method,seconds,x0,y0,x1,y1,x2,y2,x3,y3 (corners
//        empty if no rectangle); evaluated exactly against the polygons.
//
// One CSV row per polygon and method: time, area, exact containment factor
// and, for bnb, the certified precision. Failures of the CGAL oracle
// (crashes) are isolated in a child process and recorded.

#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "lers/lers.hpp"
#include "lers/geometry/containment.hpp"
#include "axis_parallel/divide_conquer.hpp"
#include "core/certify.hpp"
#ifdef LERS_HAVE_CGAL
#include "linf_cgal.hpp"
#endif

namespace {

using lers::Polygon;
using lers::Rectangle;
using lers::Vec2;
using Result = std::optional<Rectangle>;

struct Run {
  Result rectangle;
  double seconds = 0.0;
  double certified = NAN; // bnb only
  bool failed = false;
};

/// The `ap` oracle at angle theta: rotate the polygon by -theta about c,
/// solve, rotate the rectangle back.
template <class Ap>
Result at_angle(const Polygon& polygon, Vec2 c, double theta, Ap&& ap) {
  const double co = std::cos(theta), si = std::sin(theta);
  auto rot = [&](lers::Ring r) {
    for (Vec2& v : r) {
      const Vec2 d = v - c;
      v = Vec2(co * d.x + si * d.y, -si * d.x + co * d.y);
    }
    return r;
  };
  Polygon p;
  p.outer = rot(polygon.outer);
  for (const lers::Ring& h : polygon.holes)
    p.holes.push_back(rot(h));
  Result r = ap(p);
  if (r)
    for (Vec2& v : r->corners)
      v = Vec2(co * v.x - si * v.y, si * v.x + co * v.y) + c;
  return r;
}

Vec2 bbox_center(const Polygon& p) {
  const lers::BoundingBox b = lers::bounding_box(p);
  return (b.min + b.max) * 0.5;
}

template <class Ap>
Result grid(const Polygon& polygon, double aspect, int k, Ap&& ap) {
  const double period =
      aspect == 1.0 ? std::numbers::pi / 2.0 : std::numbers::pi;
  const Vec2 c = bbox_center(polygon);
  Result best;
  for (int i = 0; i < k; ++i) {
    Result r = at_angle(polygon, c, period * i / k, ap);
    if (r && (!best || r->area() > best->area()))
      best = r;
  }
  // Certify the final rectangle in world coordinates, as the branch and
  // bound does (rotating back can overlap the boundary by rounding).
  if (best)
    best = lers::detail::certified(polygon, *best);
  return best;
}

Run run_method(const std::string& method, const Polygon& polygon,
               double aspect) {
  const auto colon = method.find(':');
  const std::string kind = method.substr(0, colon);
  const long param = std::stol(method.substr(colon + 1));
  Run run;
  const auto t0 = std::chrono::steady_clock::now();
  if (kind == "bnb") {
    lers::RotatedOptions o;
    o.aspect_ratio = aspect;
    o.method = lers::RotatedMethod::exact;
    o.max_evaluations = static_cast<std::size_t>(param);
    lers::RotatedStats stats;
    o.stats = &stats;
    run.rectangle = lers::largest_rotated_rectangle(polygon, o);
    run.certified = stats.certified_precision;
  } else if (kind == "sampling") {
    lers::RotatedOptions o;
    o.aspect_ratio = aspect;
    o.iterations = static_cast<std::size_t>(param);
    run.rectangle = lers::largest_rotated_rectangle(polygon, o);
  } else if (kind == "grid-dc") {
    run.rectangle = grid(polygon, aspect, static_cast<int>(param),
                         [&](const Polygon& p) {
                           lers::AxisParallelOptions o;
                           o.aspect_ratio = aspect;
                           o.method =
                               lers::AxisParallelMethod::divide_and_conquer;
                           return lers::largest_axis_parallel_rectangle(p, o);
                         });
#ifdef LERS_HAVE_CGAL
  } else if (kind == "grid-linf") {
    run.rectangle = grid(polygon, aspect, static_cast<int>(param),
                         [&](const Polygon& p) {
                           return lers::bench::linf_voronoi_rectangle(p,
                                                                       aspect);
                         });
#endif
  } else {
    throw std::invalid_argument("unknown method " + method);
  }
  run.seconds = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - t0)
                    .count();
  return run;
}

/// Runs `run_method` in a child process (third-party crashes become
/// failures). The child measures its own time.
Run run_isolated(const std::string& method, const Polygon& polygon,
                 double aspect) {
  struct Message {
    double seconds, certified;
    int has;
    double corners[8];
  };
  int fd[2];
  if (pipe(fd) != 0)
    return run_method(method, polygon, aspect);
  std::fflush(nullptr);
  const pid_t pid = fork();
  if (pid == 0) {
    close(fd[0]);
    const Run r = run_method(method, polygon, aspect);
    Message m{r.seconds, r.certified, r.rectangle.has_value(), {}};
    if (r.rectangle)
      for (std::size_t i = 0; i < 4; ++i) {
        m.corners[2 * i] = r.rectangle->corners[i].x;
        m.corners[2 * i + 1] = r.rectangle->corners[i].y;
      }
    const ssize_t w = write(fd[1], &m, sizeof m);
    _exit(w == static_cast<ssize_t>(sizeof m) ? 0 : 1);
  }
  close(fd[1]);
  Message m{};
  const ssize_t got = read(fd[0], &m, sizeof m);
  close(fd[0]);
  int status = 0;
  waitpid(pid, &status, 0);
  Run out;
  if (got != static_cast<ssize_t>(sizeof m) || !WIFEXITED(status) ||
      WEXITSTATUS(status) != 0) {
    out.failed = true;
    return out;
  }
  out.seconds = m.seconds;
  out.certified = m.certified;
  if (m.has) {
    Rectangle r;
    for (std::size_t i = 0; i < 4; ++i)
      r.corners[i] = {m.corners[2 * i], m.corners[2 * i + 1]};
    out.rectangle = r;
  }
  return out;
}

struct Named {
  std::string name;
  Polygon polygon;
};

std::vector<Named> read_inputs(const std::vector<std::string>& files) {
  std::vector<Named> out;
  for (const std::string& file : files) {
    lers::MultiPolygon mp;
    try {
      mp = lers::io::read_geojson(file);
    } catch (const std::exception& e) {
      std::cerr << file << ": " << e.what() << '\n';
      continue;
    }
    for (std::size_t p = 0; p < mp.size(); ++p)
      out.push_back({file.substr(file.find_last_of('/') + 1) +
                         (mp.size() > 1 ? "#" + std::to_string(p) : ""),
                     std::move(mp[p])});
  }
  return out;
}

void export_json(const std::vector<Named>& inputs, const std::string& path) {
  std::ofstream out(path);
  out.precision(17);
  auto ring = [&](const lers::Ring& r) {
    out << '[';
    for (std::size_t i = 0; i < r.size(); ++i)
      out << (i ? "," : "") << '[' << r[i].x << ',' << r[i].y << ']';
    out << ']';
  };
  out << "[\n";
  for (std::size_t k = 0; k < inputs.size(); ++k) {
    std::string name;
    for (char ch : inputs[k].name) {
      if (ch == '"' || ch == '\\')
        name += '\\';
      name += ch;
    }
    out << "{\"name\":\"" << name << "\",\"outer\":";
    ring(inputs[k].polygon.outer);
    out << ",\"holes\":[";
    for (std::size_t h = 0; h < inputs[k].polygon.holes.size(); ++h) {
      if (h)
        out << ',';
      ring(inputs[k].polygon.holes[h]);
    }
    out << "]}" << (k + 1 < inputs.size() ? ",\n" : "\n");
  }
  out << "]\n";
}

/// Evaluates externally computed rectangles exactly against the polygons.
int eval_csv(const std::vector<Named>& inputs, const std::string& in_path,
             std::ofstream& csv) {
  std::map<std::string, const Named*> by_name;
  for (const Named& n : inputs)
    by_name[n.name] = &n;
  std::ifstream in(in_path);
  std::string line;
  std::getline(in, line); // header
  int missing = 0;
  while (std::getline(in, line)) {
    std::vector<std::string> f;
    std::size_t start = 0;
    while (true) {
      const auto k = line.find(',', start);
      f.push_back(line.substr(start, k - start));
      if (k == std::string::npos)
        break;
      start = k + 1;
    }
    if (f.size() < 3 || !by_name.count(f[0])) {
      ++missing;
      continue;
    }
    const Named& named = *by_name[f[0]];
    Result r;
    if (f.size() >= 11 && !f[3].empty()) {
      Rectangle q;
      for (std::size_t i = 0; i < 4; ++i)
        q.corners[i] = {std::stod(f[3 + 2 * i]), std::stod(f[4 + 2 * i])};
      r = q;
    }
    const double factor =
        r ? lers::containment_factor(named.polygon, *r) : 1.0;
    csv << f[0] << ',' << lers::vertex_count(named.polygon) << ',' << f[1]
        << ',' << f[2] << ',' << (r ? r->area() : 0.0) << ',' << factor
        << ",nan,0\n";
  }
  if (missing)
    std::cerr << missing << " rows without a matching polygon\n";
  return 0;
}

std::vector<std::string> split(std::string_view s) {
  std::vector<std::string> out;
  while (!s.empty()) {
    const auto k = s.find(',');
    out.emplace_back(s.substr(0, k));
    s = k == std::string_view::npos ? std::string_view{} : s.substr(k + 1);
  }
  return out;
}

} // namespace

int main(int argc, char** argv) {
  double aspect = 1.0;
  std::vector<std::string> methods;
  std::string csv_path, export_path, eval_path;
  std::vector<std::string> files;
  for (int i = 1; i < argc; ++i) {
    const std::string_view arg = argv[i];
    if (arg == "--export" && i + 1 < argc)
      export_path = argv[++i];
    else if (arg == "--eval" && i + 1 < argc)
      eval_path = argv[++i];
    else if (arg == "-a" && i + 1 < argc)
      aspect = std::stod(argv[++i]);
    else if (arg == "-m" && i + 1 < argc)
      methods = split(argv[++i]);
    else if (arg == "--csv" && i + 1 < argc)
      csv_path = argv[++i];
    else
      files.emplace_back(arg);
  }
  if (!export_path.empty()) {
    export_json(read_inputs(files), export_path);
    return 0;
  }
  if ((methods.empty() && eval_path.empty()) || csv_path.empty() ||
      files.empty()) {
    std::cerr << "usage: bench_rr [-a aspect] -m methods --csv file files...\n"
                 "       bench_rr --export polygons.json files...\n"
                 "       bench_rr --eval rects.csv --csv file files...\n";
    return 1;
  }
  const std::vector<Named> inputs = read_inputs(files);
  std::ofstream csv(csv_path);
  csv.precision(17);
  csv << "input,n,method,seconds,area,factor,certified,failed\n";
  if (!eval_path.empty())
    return eval_csv(inputs, eval_path, csv);
  for (const Named& input : inputs) {
    const std::size_t n = lers::vertex_count(input.polygon);
    for (const std::string& m : methods) {
      const bool isolate = m.rfind("grid-linf", 0) == 0;
      const Run r = isolate ? run_isolated(m, input.polygon, aspect)
                            : run_method(m, input.polygon, aspect);
      const double factor =
          r.rectangle ? lers::containment_factor(input.polygon, *r.rectangle)
                      : 1.0;
      csv << input.name << ',' << n << ',' << m << ',' << r.seconds << ','
          << (r.rectangle ? r.rectangle->area() : 0.0) << ',' << factor << ','
          << r.certified << ',' << int(r.failed) << '\n';
      csv.flush();
    }
  }
  return 0;
}
