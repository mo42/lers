# Benchmarks and baselines

Built with `-DLERS_BUILD_BENCH=ON`; the CGAL baseline is included if CGAL is
found (`CGAL-devel`, tested with 6.2.1).

```sh
cmake --preset release -DLERS_BUILD_BENCH=ON
cmake --build build/release --target bench_ap bench_rr bench_free
```

## `ap`: `bench_ap`

```sh
build/release/bench/bench_ap -m dc,dc-ord,dc-bisect,linf,polylabel-3,sweep \
    -r 3 --csv out.csv data/geojson/*.geojson
build/release/bench/bench_ap -m dc,linf --grid 400     # hole grid, n = 3g^2 + 4
```

| method | |
|---|---|
| `dc`, `dc-ord`, `dc-bisect` | divide and conquer: sorting per slab / inherited ranks, exact walk / bisection |
| `linf` | CGAL L∞ segment Voronoi diagram (`linf_cgal.cpp`), run in a child process |
| `polylabel-k` | L∞ port of Mapbox polylabel (`polylabel_linf.cpp`), relative precision 10^-k |
| `sweep` | contact sweep |

Every result is checked exactly (containment factor) and compared with `dc`.

## Free aspect: `bench_free`

```sh
build/release/bench/bench_free -m free,aspects:16,aspects:64 -r 3 \
    --csv free.csv data/geojson/*.geojson
build/release/bench/bench_free -m free --grid 400
```

`free` is the free-aspect D&C (docs/FREE_ASPECT_DESIGN.md), `aspects:K` the
best fixed-aspect D&C result over K log-spaced aspects in [1/50, 50].

## `rr`: `bench_rr`

```sh
M=bnb:2000,bnb:16,bnb:64,grid-dc:64,grid-linf:16,sampling:300
build/release/bench/bench_rr -m $M --csv rr.csv data/geojson/*.geojson
python3 bench/summarize_rr.py --ref bnb:2000 rr.csv
```

## largestRect (d3plus-shape, Node.js)

```sh
mkdir -p build/third_party/js && (cd build/third_party/js && npm init -y && npm install d3plus-shape@1.1.4)
build/release/bench/bench_rr --export polygons.json data/geojson/*.geojson
node bench/largest_rect.mjs build/third_party/js/node_modules/d3plus-shape polygons.json rects.csv 1
build/release/bench/bench_rr --eval rects.csv --csv lr.csv data/geojson/*.geojson
python3 bench/summarize_rr.py --ref bnb:2000 rr.csv lr.csv
```

The harness translates coordinates to the origin (largestRect fails on raw
coordinates of about 1e8) and seeds `Math.random`.
