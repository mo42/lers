// Command line front end for the LERS algorithms.

#include <charconv>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "lers/lers.hpp"

namespace {

constexpr std::string_view kUsage =
    R"(Usage: lers <ap|free|rr> <input.geojson> [options]

Largest empty rectangle inside a polygon with holes.

Problems:
  ap                 axis-parallel rectangle of a given aspect ratio (exact)
  free               axis-parallel rectangle of largest area, any aspect
                     ratio (exact)
  rr                 rectangle of a given aspect ratio at any rotation
                     (certified branch and bound)

Options:
  -a, --aspect R     ap, rr: width/height ratio of the rectangle (default 1)
  -m, --method M     ap: dc (divide and conquer, default) or sweep
                     rr: exact (certified, default) or sampling
  -p, --precision P  rr exact: target relative precision (default 1e-9)
  -b, --budget N     rr exact: maximum number of angle evaluations
                     (default 2000); the certified precision is printed
                     to stderr
  -s, --seed S       rr sampling: random seed (default 42)
  -k, --iterations K rr sampling: rounds per polygon (default n^2)
  -f, --format F     output format: text (default) or geojson
  -t, --trace FILE   ap only: write the search steps as JSON for
                     tools/trace_viewer.html
  -h, --help         show this help

Text output prints the four corners as "x,y" lines; nothing is printed and
the exit status is 2 if no rectangle was found.
)";

struct Arguments {
  std::string algorithm;
  std::string input;
  double aspect = 1.0;
  std::uint64_t seed = 42;
  std::optional<std::size_t> iterations;
  std::string format = "text";
  std::string trace;
  std::string method; // default per algorithm
  double precision = 1e-9;
  std::size_t budget = 2000;
};

[[noreturn]] void fail(std::string_view message) {
  std::cerr << "lers: " << message << "\n\n" << kUsage;
  std::exit(1);
}

template <class T> T parse_number(std::string_view option, std::string_view s) {
  T value{};
  const auto [end, ec] = std::from_chars(s.data(), s.data() + s.size(), value);
  if (ec != std::errc() || end != s.data() + s.size())
    fail("invalid value for " + std::string(option) + ": " + std::string(s));
  return value;
}

Arguments parse_arguments(int argc, char** argv) {
  Arguments args;
  std::vector<std::string_view> positional;
  for (int i = 1; i < argc; ++i) {
    const std::string_view arg = argv[i];
    auto value = [&]() -> std::string_view {
      if (i + 1 >= argc)
        fail("missing value for " + std::string(arg));
      return argv[++i];
    };
    if (arg == "-h" || arg == "--help") {
      std::cout << kUsage;
      std::exit(0);
    } else if (arg == "-a" || arg == "--aspect") {
      args.aspect = parse_number<double>(arg, value());
    } else if (arg == "-s" || arg == "--seed") {
      args.seed = parse_number<std::uint64_t>(arg, value());
    } else if (arg == "-k" || arg == "--iterations") {
      args.iterations = parse_number<std::size_t>(arg, value());
    } else if (arg == "-m" || arg == "--method") {
      args.method = value();
    } else if (arg == "-p" || arg == "--precision") {
      args.precision = parse_number<double>(arg, value());
    } else if (arg == "-b" || arg == "--budget") {
      args.budget = parse_number<std::size_t>(arg, value());
    } else if (arg == "-t" || arg == "--trace") {
      args.trace = value();
    } else if (arg == "-f" || arg == "--format") {
      args.format = value();
    } else if (arg.starts_with('-') && arg.size() > 1) {
      fail("unknown option " + std::string(arg));
    } else {
      positional.push_back(arg);
    }
  }
  if (positional.size() != 2)
    fail("expected an algorithm and an input file");
  args.algorithm = positional[0];
  args.input = positional[1];
  if (args.algorithm != "ap" && args.algorithm != "free" &&
      args.algorithm != "rr")
    fail("unknown algorithm " + args.algorithm);
  if (args.format != "text" && args.format != "geojson")
    fail("unknown format " + args.format);
  if (!args.trace.empty() && args.algorithm != "ap")
    fail("--trace is only supported for ap");
  if (args.method.empty())
    args.method = args.algorithm == "rr" ? "exact" : "dc";
  if (args.algorithm == "ap" && args.method != "sweep" && args.method != "dc")
    fail("unknown ap method: " + args.method);
  if (args.algorithm == "rr" && args.method != "sampling" &&
      args.method != "exact")
    fail("unknown rr method: " + args.method);
  if (!(args.precision > 0.0 && args.precision < 1.0))
    fail("precision must be in (0, 1)");
  if (!(args.aspect > 0.0))
    fail("aspect ratio must be positive");
  return args;
}

} // namespace

int main(int argc, char** argv) {
  const Arguments args = parse_arguments(argc, argv);
  try {
    const lers::MultiPolygon polygons = lers::io::read_geojson(args.input);
    if (polygons.empty()) {
      std::cerr << "lers: no polygons in " << args.input << '\n';
      return 1;
    }

    std::optional<lers::Rectangle> result;
    if (args.algorithm == "ap") {
      lers::AxisParallelOptions options;
      options.aspect_ratio = args.aspect;
      options.method = args.method == "sweep"
                           ? lers::AxisParallelMethod::sweep
                           : lers::AxisParallelMethod::divide_and_conquer;
      const auto t0 = std::chrono::steady_clock::now();
      result = lers::largest_axis_parallel_rectangle(polygons, options);
      const double ms = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - t0)
                            .count();
      lers::io::JsonTraceRecorder trace;
      if (!args.trace.empty()) {
        // Record in a second run, so the reported time excludes recording.
        trace.set_aspect_ratio(args.aspect);
        trace.set_method(args.method);
        trace.set_runtime_ms(ms);
        options.observer = &trace;
        result = lers::largest_axis_parallel_rectangle(polygons, options);
      }
      if (!args.trace.empty()) {
        trace.set_result(result);
        std::ofstream out(args.trace, std::ios::binary);
        out << trace.json();
        if (!out)
          throw std::runtime_error("cannot write trace " + args.trace);
      }
    } else if (args.algorithm == "free") {
      if (args.method != "dc")
        throw std::invalid_argument("free: only the dc method exists");
      result = lers::largest_axis_parallel_rectangle_free_aspect(polygons);
    } else {
      lers::RotatedOptions options;
      options.aspect_ratio = args.aspect;
      options.seed = args.seed;
      options.iterations = args.iterations;
      lers::RotatedStats stats;
      if (args.method == "exact") {
        options.method = lers::RotatedMethod::exact;
        options.relative_precision = args.precision;
        options.max_evaluations = args.budget;
        options.stats = &stats;
      }
      result = lers::largest_rotated_rectangle(polygons, options);
      if (args.method == "exact")
        std::cerr << "rr exact: " << stats.evaluations
                  << " evaluations, certified relative precision "
                  << stats.certified_precision
                  << (stats.budget_exhausted ? " (budget exhausted)" : "")
                  << '\n';
    }

    if (!result) {
      std::cerr << "lers: no rectangle found\n";
      return 2;
    }
    if (args.format == "geojson") {
      std::cout << lers::io::to_geojson(*result) << '\n';
    } else {
      std::cout.precision(std::numeric_limits<double>::max_digits10);
      for (const lers::Vec2 c : result->corners)
        std::cout << c.x << ',' << c.y << '\n';
    }
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "lers: " << e.what() << '\n';
    return 1;
  }
}
