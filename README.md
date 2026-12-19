# LERS: largest empty rectangles in polygons with holes

[![CI](https://github.com/mo42/lers/actions/workflows/ci.yml/badge.svg)](https://github.com/mo42/lers/actions/workflows/ci.yml)

LERS finds the largest rectangle that fits inside a polygon with holes.
It does this exactly, and it checks every answer with exact arithmetic.
It is a small C++20 library with a command line tool.

![The three problems on a lake with three islands](docs/images/problems.svg)

| problem | function | what you get |
|---|---|---|
| `ap`: axis-parallel, given aspect ratio | `largest_axis_parallel_rectangle` | the optimum (relative precision 1e-12) |
| `free`: axis-parallel, any aspect ratio (largest area) | `largest_axis_parallel_rectangle_free_aspect` | the optimum (up to rounding) |
| `rr`: any rotation, given aspect ratio | `largest_rotated_rectangle` | a rectangle with a certified bound on how far it can be from the optimum (1e-9 by default) |

Every rectangle returned lies inside the polygon. This is verified with exact
predicates before the result is returned: the rectangle may touch the
boundary but never crosses it.

A typical use is placing labels on maps. The label's shape, and so its
aspect ratio, is known, and the region (a country, a lake with islands) is a
polygon with holes.

## Why another implementation?

The fastest known algorithms for these problems go through Voronoi diagrams,
which are hard to implement robustly. LERS uses a divide and conquer over
vertical slabs instead. It needs only orientation tests and comparisons. On
669 OpenStreetMap boundary polygons (up to 12 204 vertices) it compares with
the alternatives as follows:

| method for `ap` | time (669 polygons) | results |
|---|---|---|
| **LERS** divide and conquer | **1.06 s** | all optimal, all certified |
| CGAL 6.2.1 L∞ Voronoi diagram | 11.7 s | crashed on 1 polygon, wrong (3010× too large) on 1 |
| polylabel (L∞ port), precision 10⁻³ | 1.12 s | within 0.1 %, 172 slightly outside |
| d3plus `largestRect` (JavaScript) | 0.16 – 1.37 s | 79 % of the optimal area on average, 34 % outside with simplification |

For `free`, LERS needs 0.91 s for all 669 polygons. Trying 16 fixed aspect
ratios instead takes 15.8 s and loses 6 % of the area on average. On inputs
with many holes it loses much more:

![Largest square and largest rectangle on a field with 144 holes](docs/images/free_vs_square.svg)

## Building

Requirements: a C++20 compiler (GCC ≥ 11 or Clang ≥ 16) and CMake ≥ 3.20.
[nlohmann/json](https://github.com/nlohmann/json) and, for the tests,
[Catch2 v3](https://github.com/catchorg/Catch2) are taken from the system if
installed, and otherwise downloaded at configure time.

```sh
cmake --preset release          # or: debug, asan
cmake --build --preset release
ctest --test-dir build/release
```

Without presets: `cmake -S . -B build && cmake --build build`.

## Command line

```sh
build/release/apps/lers ap   input.geojson --aspect 2     # axis-parallel, aspect 2
build/release/apps/lers free input.geojson                # largest area, any aspect
build/release/apps/lers rr   input.geojson --aspect 2     # any rotation
build/release/apps/lers ap   input.geojson --format geojson
```

The input can be any GeoJSON document with `Polygon` or `MultiPolygon`
geometries: bare, or in a `Feature`, `FeatureCollection` or
`GeometryCollection`. For a multipolygon, the largest rectangle over all its
parts is returned. Text output prints the four corners as `x,y` lines. Run
`lers --help` for all options.

`lers_validate files...` runs both `ap` methods (divide and conquer and
sweep) and both `rr` methods (exact and sampling), checks each result
exactly, compares the two `ap` methods, and reports running times. `free` is
covered by the unit tests and `bench_free`.

## Library

```cpp
#include "lers/lers.hpp"

const lers::Polygon room{
    {{0, 0}, {12, 0}, {12, 8}, {7, 8}, {7, 5}, {0, 5}},  // outer ring
    {{{8, 2}, {10, 2}, {10, 3}, {8, 3}}},                // holes
};

lers::AxisParallelOptions ap;
ap.aspect_ratio = 2.0;                                   // width / height
auto a = lers::largest_axis_parallel_rectangle(room, ap);     // 8 x 4
auto f = lers::largest_axis_parallel_rectangle_free_aspect(room); // 8 x 5

lers::RotatedOptions rr;
rr.aspect_ratio = 2.0;
auto r = lers::largest_rotated_rectangle(room, rr);

if (a) std::cout << *a << " area " << a->area() << '\n';  // corners, area
```

Results are `std::optional<lers::Rectangle>` holding four corners;
`std::nullopt` means the polygon has no interior. Rings may have either
orientation. The full program is in
[`examples/quickstart.cpp`](examples/quickstart.cpp).

To use LERS from another CMake project:

```cmake
include(FetchContent)
FetchContent_Declare(lers GIT_REPOSITORY https://github.com/mo42/lers.git GIT_TAG main)
FetchContent_MakeAvailable(lers)
target_link_libraries(your_target PRIVATE lers::lers)
```

## How it works, in one picture

![The chord of the split line and the nearest boundary to its left and right](docs/images/dc_chord.svg)

For a fixed aspect ratio, stretch the plane so that the rectangle becomes a
square. A square inside the polygon is then a disk in the L∞ (maximum)
metric. The divide and conquer cuts the polygon with vertical lines at
median vertices. A square that crosses a cut line meets it in a segment
inside the polygon (dashed: a *chord*). For each height on the chord, it
can extend left up to the nearest boundary (green) and right up to the
nearest boundary on that side (purple). So the largest square on a chord is
the largest window `[y, y+s]` where (right − left) ≥ s throughout. This 1-D
problem is solved exactly by a two-pointer walk.

`free` solves the same chords with the objective height × width. `rr` runs a
branch and bound over the rotation angle and uses `ap` as its oracle, with a
certified bound on how much the optimum can grow between two angles.

The design notes in [docs/](docs) describe the implementation:
[DC_DESIGN.md](docs/DC_DESIGN.md) (`ap`),
[FREE_ASPECT_DESIGN.md](docs/FREE_ASPECT_DESIGN.md) (`free`) and
[RR_DESIGN.md](docs/RR_DESIGN.md) (`rr`).

## Watching the search

```sh
build/release/apps/lers ap input.geojson --trace dc.json
build/release/apps/lers ap input.geojson -m sweep --trace sweep.json
```

Open [`tools/trace_viewer.html`](tools/trace_viewer.html) in a browser and
load one or two traces (file picker or drag and drop). It replays slabs,
chords, the tested squares and every improvement, and compares two runs side
by side.

## Benchmarks and pictures

- [`bench/`](bench/README.md): the comparisons above (`bench_ap`,
  `bench_free`, `bench_rr`; CGAL, polylabel and d3plus baselines). The OSM
  polygons are not included. `tools/graph2geojson.py` converts an OSM
  boundary extract into the GeoJSON files used here. Synthetic inputs ("hole
  grids") are built in: `bench_ap --grid 400`.
- [`examples/gallery.cpp`](examples/gallery.cpp) draws the pictures in this
  README: `build/release/examples/lers_gallery docs/images`.

## Limitations

- `ap` and `free` work in double precision. Every returned rectangle is
  certified with exact predicates (and shrunk if rounding pushed it out by a
  hair), but some internal steps still compare rounded values, for example
  the order of spanning edges in a slab. A wrong order there can make a
  result smaller than the optimum, never invalid.
- `rr` stops after `max_evaluations` angles (default 2,000). On polygons
  whose optimum is a smooth peak over the angle (about a quarter of the OSM
  test set), it then reports a certified precision around 1e-5 instead of
  1e-9. See [RR_DESIGN.md](docs/RR_DESIGN.md) §7–8.
- `free` has a quadratic worst case per chord for polygons with slanted
  edges ([FREE_ASPECT_DESIGN.md](docs/FREE_ASPECT_DESIGN.md)); it is fast on
  all inputs measured.

## Repository layout

| path | contents |
|---|---|
| `include/lers/` | public headers (`lers.hpp` includes all of them) |
| `src/` | implementation (`axis_parallel/`, `rotated/`, `geometry/`, `io/`) |
| `apps/` | `lers` command line tool, `lers_validate` |
| `examples/` | quickstart and the gallery |
| `tests/` | unit tests (Catch2): exact checks against brute force and between methods |
| `bench/` | benchmarks and baselines |
| `docs/` | design notes |
| `tools/` | trace viewer, OSM converter |

## Contributing

Bug reports and pull requests are welcome. A polygon (GeoJSON) on which a
method returns an invalid or clearly suboptimal rectangle is the most
useful bug report. Please run `ctest` (ideally also with the `asan` preset)
before opening a pull request, and format new code with the provided
`.clang-format`.

## License

MIT, see [LICENSE](LICENSE). The pictures are generated from synthetic
shapes. OpenStreetMap data used in the benchmarks is © OpenStreetMap
contributors (ODbL) and is not part of this repository.
