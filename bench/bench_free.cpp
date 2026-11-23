// Benchmark for the free-aspect problem (largest-area axis-parallel
// rectangle).
//
//   bench_free [-m methods] [-r repeats] [--csv file]
//              (files... | --grid g [--seed s])
//
// Methods (comma separated; "free" is the reference):
//   free       divide and conquer with exact area per chord and band
//   aspects:K  best of the fixed-aspect D&C at K aspect ratios, log-spaced
//              in [1/50, 50] (the obvious practical baseline)
//
// Every result is checked exactly (containment factor) and compared with
// "free". Times are the minimum over the repeats.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "lers/lers.hpp"
#include "lers/geometry/containment.hpp"
#include "hole_grid.hpp"

namespace {

using lers::Polygon;
using lers::Rectangle;
using Result = std::optional<Rectangle>;
using Method = std::function<Result(const Polygon&)>;

Method make(const std::string& name) {
  if (name == "free")
    return [](const Polygon& p) {
      return lers::largest_axis_parallel_rectangle_free_aspect(p);
    };
  if (name.rfind("aspects:", 0) == 0) {
    const int K = std::stoi(name.substr(8));
    return [K](const Polygon& p) {
      Result best;
      lers::AxisParallelOptions o;
      o.method = lers::AxisParallelMethod::divide_and_conquer;
      for (int k = 0; k < K; ++k) {
        o.aspect_ratio =
            K == 1 ? 1.0 : std::exp(std::log(50.0) * (2.0 * k / (K - 1) - 1.0));
        const Result r = lers::largest_axis_parallel_rectangle(p, o);
        if (r && (!best || r->area() > best->area()))
          best = r;
      }
      return best;
    };
  }
  return {};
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
  std::vector<std::string> names = {"free"};
  int repeats = 1;
  int grid = 0;
  std::uint64_t seed = 1;
  std::string csv_path;
  std::vector<std::string> files;
  for (int i = 1; i < argc; ++i) {
    const std::string_view arg = argv[i];
    if (arg == "-m" && i + 1 < argc)
      names = split(argv[++i]);
    else if (arg == "-r" && i + 1 < argc)
      repeats = std::stoi(argv[++i]);
    else if (arg == "--grid" && i + 1 < argc)
      grid = std::stoi(argv[++i]);
    else if (arg == "--seed" && i + 1 < argc)
      seed = std::stoull(argv[++i]);
    else if (arg == "--csv" && i + 1 < argc)
      csv_path = argv[++i];
    else
      files.emplace_back(arg);
  }
  if (std::find(names.begin(), names.end(), "free") == names.end())
    names.insert(names.begin(), "free");
  std::vector<std::pair<std::string, Method>> methods;
  for (const std::string& n : names) {
    Method m = make(n);
    if (!m) {
      std::cerr << "unknown method " << n << '\n';
      return 1;
    }
    methods.emplace_back(n, std::move(m));
  }

  std::vector<std::pair<std::string, Polygon>> inputs;
  if (grid > 0)
    inputs.emplace_back("grid" + std::to_string(grid),
                        lers::bench::hole_grid(grid, seed));
  for (const std::string& f : files) {
    lers::MultiPolygon mp;
    try {
      mp = lers::io::read_geojson(f);
    } catch (const std::exception& e) {
      std::cerr << f << ": " << e.what() << '\n';
      continue;
    }
    for (std::size_t k = 0; k < mp.size(); ++k)
      inputs.emplace_back(f.substr(f.find_last_of('/') + 1) +
                              (mp.size() > 1 ? "#" + std::to_string(k) : ""),
                          std::move(mp[k]));
  }

  std::ofstream csv;
  if (!csv_path.empty()) {
    csv.open(csv_path);
    csv.precision(17);
    csv << "input,n,method,seconds,area,factor,ratio_to_free\n";
  }
  struct Totals {
    double seconds = 0.0, worst_ratio = 1.0, sum_ratio = 0.0;
    int invalid = 0, count = 0;
  };
  std::map<std::string, Totals> totals;
  for (const auto& [name, polygon] : inputs) {
    double ref = 0.0;
    for (const auto& [m, run] : methods) {
      Result r;
      double best_t = 1e300;
      for (int k = 0; k < repeats; ++k) {
        const auto t0 = std::chrono::steady_clock::now();
        r = run(polygon);
        best_t = std::min(best_t, std::chrono::duration<double>(
                                      std::chrono::steady_clock::now() - t0)
                                      .count());
      }
      const double A = r ? r->area() : 0.0;
      const double factor = r ? lers::containment_factor(polygon, *r) : 1.0;
      if (m == "free")
        ref = A;
      const double ratio = ref > 0.0 ? A / ref : 1.0;
      Totals& t = totals[m];
      t.seconds += best_t;
      t.invalid += factor < 1.0;
      t.worst_ratio = std::min(t.worst_ratio, ratio);
      t.sum_ratio += ratio;
      ++t.count;
      if (ratio > 1.0 + 1e-9)
        std::printf("%s: %s larger than free by %.3g\n", name.c_str(),
                    m.c_str(), ratio - 1.0);
      if (csv.is_open())
        csv << name << ',' << lers::vertex_count(polygon) << ',' << m << ','
            << best_t << ',' << A << ',' << factor << ',' << ratio << '\n';
    }
  }
  std::printf("%zu inputs, min of %d runs\n", inputs.size(), repeats);
  for (const auto& [m, run] : methods) {
    const Totals& t = totals[m];
    std::printf("%-12s time=%9.3fs invalid=%d mean_ratio=%.6f worst_ratio=%.6f\n",
                m.c_str(), t.seconds, t.invalid,
                t.count ? t.sum_ratio / t.count : 1.0, t.worst_ratio);
  }
}
