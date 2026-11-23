// Benchmark and cross-check of the `ap` methods.
//
//   bench_ap [-m methods] [-a aspect] [-r repeats] [--csv file]
//               (files... | --grid g [--seed s])
//
// methods: comma separated list of
//   sweep      contact sweep (public API)
//   dc         divide and conquer, sorting per slab, exact walk (default)
//   dc-ord     divide and conquer with inherited ranks, exact walk
//   dc-bisect  divide and conquer, sorting per slab, bisection over the size
//   linf       CGAL L-infinity segment Voronoi diagram (if built with CGAL)
//   polylabel-k  L-infinity polylabel, relative precision 10^-k (k = 2, 3, 4, 6)
//
// Every result is checked with exact predicates (containment factor) and
// compared with `dc`. Times are the minimum over the repeats.

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <functional>
#include <iostream>
#include <map>
#include <optional>
#include <random>
#include <string>
#include <string_view>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "lers/lers.hpp"
#include "lers/geometry/containment.hpp"
#include "axis_parallel/divide_conquer.hpp"
#include "hole_grid.hpp"
#include "polylabel_linf.hpp"
#ifdef LERS_HAVE_CGAL
#include "linf_cgal.hpp"
#endif

namespace {

using lers::Polygon;
using lers::Rectangle;
using Result = std::optional<Rectangle>;
using Method = std::function<Result(const Polygon&, double aspect)>;

struct Outcome {
  Result rectangle;
  double seconds = INFINITY; ///< minimum over the repeats
  bool failed = false;       ///< crashed (isolated methods only)
};

Outcome run(const Method& method, const Polygon& polygon, double aspect,
            int repeats) {
  Outcome out;
  for (int k = 0; k < repeats; ++k) {
    const auto t0 = std::chrono::steady_clock::now();
    out.rectangle = method(polygon, aspect);
    out.seconds = std::min(
        out.seconds, std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - t0)
                         .count());
  }
  return out;
}

/// Runs the method in a child process, so that a crash of a third-party
/// library is recorded as a failure instead of ending the benchmark. The
/// child measures its own time.
Outcome run_isolated(const Method& method, const Polygon& polygon,
                     double aspect, int repeats) {
  struct Message {
    double seconds;
    int has;
    double corners[8];
  };
  int fd[2];
  if (pipe(fd) != 0)
    return run(method, polygon, aspect, repeats);
  std::fflush(nullptr);
  const pid_t pid = fork();
  if (pid == 0) {
    close(fd[0]);
    const Outcome o = run(method, polygon, aspect, repeats);
    Message m{o.seconds, o.rectangle.has_value(), {}};
    if (o.rectangle)
      for (std::size_t i = 0; i < 4; ++i) {
        m.corners[2 * i] = o.rectangle->corners[i].x;
        m.corners[2 * i + 1] = o.rectangle->corners[i].y;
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
  Outcome out;
  if (got != static_cast<ssize_t>(sizeof m) || !WIFEXITED(status) ||
      WEXITSTATUS(status) != 0) {
    out.failed = true;
    return out;
  }
  out.seconds = m.seconds;
  if (m.has) {
    Rectangle r;
    for (std::size_t i = 0; i < 4; ++i)
      r.corners[i] = {m.corners[2 * i], m.corners[2 * i + 1]};
    out.rectangle = r;
  }
  return out;
}

Result dc_variant(const Polygon& polygon, double aspect,
                  const lers::detail::DcOptions& o) {
  const Polygon stretched = lers::detail::prepare_stretched(polygon, aspect);
  double size = 0.0;
  Rectangle square;
  lers::detail::divide_and_conquer_square(stretched, aspect, 1e-12, nullptr,
                                           size, square, nullptr, o);
  if (!(size > 0.0))
    return std::nullopt;
  for (lers::Vec2& v : square.corners)
    v.y /= aspect;
  return square;
}

std::map<std::string, Method> methods() {
  std::map<std::string, Method> m;
  m["sweep"] = [](const Polygon& p, double a) {
    lers::AxisParallelOptions o;
    o.aspect_ratio = a;
    o.method = lers::AxisParallelMethod::sweep;
    return lers::largest_axis_parallel_rectangle(p, o);
  };
  m["dc"] = [](const Polygon& p, double a) {
    lers::AxisParallelOptions o;
    o.aspect_ratio = a;
    o.method = lers::AxisParallelMethod::divide_and_conquer;
    return lers::largest_axis_parallel_rectangle(p, o);
  };
  m["dc-ord"] = [](const Polygon& p, double a) {
    lers::detail::DcOptions o;
    o.ordered = true;
    return dc_variant(p, a, o);
  };
  m["dc-bisect"] = [](const Polygon& p, double a) {
    lers::detail::DcOptions o;
    o.exact_size = false;
    return dc_variant(p, a, o);
  };
  for (int k : {2, 3, 4, 6})
    m["polylabel-" + std::to_string(k)] = [k](const Polygon& p, double a) {
      return lers::bench::polylabel_linf_rectangle(p, a, std::pow(10.0, -k));
    };
#ifdef LERS_HAVE_CGAL
  m["linf"] = [](const Polygon& p, double a) {
    return lers::bench::linf_voronoi_rectangle(p, a);
  };
#endif
  return m;
}

struct Totals {
  double seconds = 0.0;
  int failed = 0;    // crashed
  int valid = 0;
  int invalid = 0;   // containment factor < 1 (needs shrinking)
  double worst_factor = 1.0;
  int smaller = 0;   // more than 1e-9 smaller than dc
  int larger = 0;    // more than 1e-9 larger than dc
  double worst_ratio = 1.0;
};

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
  std::vector<std::string> names = {"dc"};
  double aspect = 1.0;
  int repeats = 1;
  int grid = 0;
  std::uint64_t seed = 1;
  std::string csv_path;
  std::vector<std::string> files;
  for (int i = 1; i < argc; ++i) {
    const std::string_view arg = argv[i];
    auto next = [&] { return std::string_view(argv[++i]); };
    if (arg == "-m" && i + 1 < argc)
      names = split(next());
    else if (arg == "-a" && i + 1 < argc)
      aspect = std::stod(std::string(next()));
    else if (arg == "-r" && i + 1 < argc)
      repeats = std::stoi(std::string(next()));
    else if (arg == "--grid" && i + 1 < argc)
      grid = std::stoi(std::string(next()));
    else if (arg == "--seed" && i + 1 < argc)
      seed = std::stoull(std::string(next()));
    else if (arg == "--csv" && i + 1 < argc)
      csv_path = next();
    else
      files.emplace_back(arg);
  }
  const auto all = methods();
  for (const std::string& n : names)
    if (!all.count(n)) {
      std::cerr << "unknown method " << n << '\n';
      return 1;
    }
  if (std::find(names.begin(), names.end(), "dc") == names.end())
    names.insert(names.begin(), "dc"); // reference

  std::vector<std::pair<std::string, Polygon>> inputs;
  if (grid > 0) {
    inputs.emplace_back("grid" + std::to_string(grid), lers::bench::hole_grid(grid, seed));
  }
  for (const std::string& file : files) {
    lers::MultiPolygon mp;
    try {
      mp = lers::io::read_geojson(file);
    } catch (const std::exception& e) {
      std::cerr << file << ": " << e.what() << '\n';
      continue;
    }
    for (std::size_t p = 0; p < mp.size(); ++p)
      inputs.emplace_back(file.substr(file.find_last_of('/') + 1) +
                              (mp.size() > 1 ? "#" + std::to_string(p) : ""),
                          std::move(mp[p]));
  }
  if (inputs.empty()) {
    std::cerr << "usage: bench_ap [-m methods] [-a aspect] [-r repeats] "
                 "[--csv file] (files... | --grid g [--seed s])\n";
    return 1;
  }

  std::ofstream csv;
  if (!csv_path.empty()) {
    csv.open(csv_path);
    csv.precision(17);
    csv << "input,n,method,seconds,size,ratio_to_dc,factor\n";
  }
  std::map<std::string, Totals> totals;
  for (const auto& [name, polygon] : inputs) {
    const std::size_t n = lers::vertex_count(polygon);
    double reference = 0.0;
    for (const std::string& m : names) {
      const bool isolate = m == "linf";
      const Outcome o = isolate ? run_isolated(all.at(m), polygon, aspect, repeats)
                                : run(all.at(m), polygon, aspect, repeats);
      const Result& r = o.rectangle;
      const double best = o.seconds;
      if (o.failed) {
        ++totals[m].failed;
        std::printf("%-8s %-45s n=%zu FAILED (crashed)\n", m.c_str(),
                    name.c_str(), n);
        if (csv)
          csv << name << ',' << n << ',' << m << ",nan,nan,nan,nan\n";
        continue;
      }
      Totals& t = totals[m];
      t.seconds += best;
      const double size = r ? r->width() : 0.0;
      if (m == "dc")
        reference = size;
      const double factor = r ? lers::containment_factor(polygon, *r) : 1.0;
      if (factor == 1.0)
        ++t.valid;
      else {
        ++t.invalid;
        t.worst_factor = std::min(t.worst_factor, factor);
      }
      const double ratio = reference > 0.0 ? size / reference : 1.0;
      if (ratio < 1.0 - 1e-9)
        ++t.smaller;
      if (ratio > 1.0 + 1e-9)
        ++t.larger;
      if (std::abs(ratio - 1.0) > std::abs(t.worst_ratio - 1.0))
        t.worst_ratio = ratio;
      if (std::abs(ratio - 1.0) > 1e-9 || factor < 1.0 - 1e-9)
        std::printf("%-8s %-45s n=%zu size=%.12g ratio=%.12f factor=%.12f\n",
                    m.c_str(), name.c_str(), n, size, ratio, factor);
      if (csv)
        csv << name << ',' << n << ',' << m << ',' << best << ','
            << size << ',' << ratio << ',' << factor << '\n';
    }
  }
  std::printf("%zu inputs, aspect %g, min of %d runs\n", inputs.size(), aspect,
              repeats);
  for (const std::string& m : names) {
    const Totals& t = totals[m];
    std::printf("%-10s time=%9.3fs valid=%d invalid=%d failed=%d "
                "worst_violation=%.3e smaller=%d larger=%d "
                "worst_ratio=%.12f\n",
                m.c_str(), t.seconds, t.valid, t.invalid, t.failed,
                1.0 - t.worst_factor, t.smaller, t.larger, t.worst_ratio);
  }
  return 0;
}
