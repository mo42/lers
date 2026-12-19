// Run the algorithms on GeoJSON inputs and check the results exactly.
//
// For every polygon the tool reports whether the rectangle found lies within
// the polygon and, if not, the containment factor (the scale about the
// centre at which it would be valid). Both `ap` methods (sweep and divide
// and conquer) are run and compared: they are exact, so their sizes must
// agree up to the relative precision. Exit status is 1 if any result is
// invalid or the methods disagree.

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "lers/lers.hpp"
#include "lers/geometry/containment.hpp"

namespace {

struct Stats {
  int valid = 0;
  int invalid = 0;
  int none = 0;
  double worst_factor = 1.0;
  double seconds = 0.0;
};

template <class F> auto timed(double& seconds, F&& f) {
  const auto t0 = std::chrono::steady_clock::now();
  auto result = f();
  seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                           t0)
                 .count();
  return result;
}

void record(Stats& stats, const char* algorithm, const std::string& name,
            const lers::Polygon& polygon,
            const std::optional<lers::Rectangle>& r, bool verbose) {
  if (!r) {
    ++stats.none;
    if (verbose)
      std::printf("%-6s %-50s none\n", algorithm, name.c_str());
    return;
  }
  const double f = lers::containment_factor(polygon, *r);
  const double rel_area = r->area() / lers::area(polygon);
  if (f == 1.0) {
    ++stats.valid;
  } else {
    ++stats.invalid;
    stats.worst_factor = std::min(stats.worst_factor, f);
  }
  if (verbose || f != 1.0)
    std::printf("%-6s %-50s %-7s factor=%.12f area/polygon=%.4f\n", algorithm,
                name.c_str(), f == 1.0 ? "valid" : "INVALID", f, rel_area);
}

void summary(const char* algorithm, const Stats& s) {
  std::printf("%s: valid=%d invalid=%d none=%d worst_factor=%.12f "
              "time=%.2fs\n",
              algorithm, s.valid, s.invalid, s.none, s.worst_factor,
              s.seconds);
}

} // namespace

constexpr const char* kUsage =
    "Usage: lers_validate [options] files...\n"
    "\n"
    "Runs ap (sweep, divide and conquer) and rr (sampling, exact) on every\n"
    "polygon of the GeoJSON files, checks each result exactly and compares\n"
    "the two ap methods. Exit status 1 if any check fails.\n"
    "\n"
    "Options:\n"
    "  -v          print one line per polygon\n"
    "  --no-rr     skip rr sampling\n"
    "  --no-exact  skip rr exact\n"
    "  -k K        rr sampling: rounds per polygon (default n^2)\n"
    "  -b N        rr exact: evaluation budget (default 2000)\n"
    "  -h, --help  show this help\n";

int main(int argc, char** argv) {
  std::vector<std::string> files;
  std::optional<std::size_t> iterations;
  bool verbose = false;
  bool run_rr = true;
  bool run_exact = true;
  std::size_t budget = 2000;
  for (int i = 1; i < argc; ++i) {
    const std::string_view arg = argv[i];
    if (arg == "-h" || arg == "--help") {
      std::cout << kUsage;
      return 0;
    } else if (arg == "-v") {
      verbose = true;
    } else if (arg == "--no-rr") {
      run_rr = false;
    } else if (arg == "--no-exact") {
      run_exact = false;
    } else if (arg == "-b" && i + 1 < argc) {
      const std::string_view v = argv[++i];
      std::from_chars(v.data(), v.data() + v.size(), budget);
    } else if (arg == "-k" && i + 1 < argc) {
      std::size_t k = 0;
      const std::string_view v = argv[++i];
      std::from_chars(v.data(), v.data() + v.size(), k);
      iterations = k;
    } else {
      files.emplace_back(arg);
    }
  }
  if (files.empty()) {
    std::cerr << kUsage;
    return 1;
  }

  Stats sweep;
  Stats dc;
  Stats rr;
  Stats exact;
  int mismatches = 0;
  std::size_t budget_hits = 0;
  double worst_precision = 0.0;
  int bound_violations = 0;
  for (const std::string& file : files) {
    lers::MultiPolygon polygons;
    try {
      polygons = lers::io::read_geojson(file);
    } catch (const std::exception& e) {
      std::cerr << file << ": " << e.what() << '\n';
      continue;
    }
    for (std::size_t p = 0; p < polygons.size(); ++p) {
      const std::string name =
          file.substr(file.find_last_of('/') + 1) +
          (polygons.size() > 1 ? "#" + std::to_string(p) : "");
      lers::AxisParallelOptions ap_options;
      const auto a = timed(sweep.seconds, [&] {
        return lers::largest_axis_parallel_rectangle(polygons[p], ap_options);
      });
      ap_options.method = lers::AxisParallelMethod::divide_and_conquer;
      const auto b = timed(dc.seconds, [&] {
        return lers::largest_axis_parallel_rectangle(polygons[p], ap_options);
      });
      record(sweep, "sweep", name, polygons[p], a, verbose);
      record(dc, "dc", name, polygons[p], b, verbose);
      const double wa = a ? a->width() : 0.0;
      const double wb = b ? b->width() : 0.0;
      if (std::abs(wa - wb) > 1e-9 * std::max(wa, wb)) {
        ++mismatches;
        std::printf("MISMATCH %-50s sweep=%.12g dc=%.12g ratio=%.12f\n",
                    name.c_str(), wa, wb, wb / wa);
      }
      std::optional<lers::Rectangle> sampled;
      if (run_rr) {
        lers::RotatedOptions options;
        options.method = lers::RotatedMethod::sampling;
        options.iterations = iterations;
        sampled = timed(rr.seconds, [&] {
          return lers::largest_rotated_rectangle(polygons[p], options);
        });
        record(rr, "rr", name, polygons[p], sampled, verbose);
      }
      if (run_exact) {
        lers::RotatedOptions options;
        options.method = lers::RotatedMethod::exact;
        options.max_evaluations = budget;
        lers::RotatedStats stats;
        options.stats = &stats;
        const auto e = timed(exact.seconds, [&] {
          return lers::largest_rotated_rectangle(polygons[p], options);
        });
        record(exact, "exact", name, polygons[p], e, verbose);
        budget_hits += stats.budget_exhausted ? 1 : 0;
        worst_precision = std::max(worst_precision, stats.certified_precision);
        if (verbose)
          std::printf("exact  %-50s evaluations=%zu certified=%.2e\n",
                      name.c_str(), stats.evaluations,
                      stats.certified_precision);
        // No rectangle of any rotation may beat the certified bound.
        const double f = 1.0 + stats.certified_precision;
        const double bound = (e ? e->area() : 0.0) * f * f * (1.0 + 1e-9);
        const std::optional<lers::Rectangle>* others[] = {&a, &sampled};
        for (const std::optional<lers::Rectangle>* other : others) {
          if (*other && (*other)->area() > bound) {
            ++bound_violations;
            std::printf("BOUND %-50s exact=%.12g other=%.12g\n",
                        name.c_str(), e ? e->area() : 0.0, (*other)->area());
          }
        }
      }
    }
  }
  summary("ap sweep", sweep);
  summary("ap dc", dc);
  std::printf("ap sweep vs dc: mismatches=%d\n", mismatches);
  if (run_rr)
    summary("rr sampling", rr);
  if (run_exact) {
    summary("rr exact", exact);
    std::printf("rr exact: budget %zu exhausted on %zu, worst certified "
                "precision %.2e, bound violations=%d\n",
                budget, budget_hits, worst_precision, bound_violations);
  }
  return sweep.invalid + dc.invalid + rr.invalid + exact.invalid +
                     mismatches + bound_violations >
                 0
             ? 1
             : 0;
}
