// The three problems of LERS on a small polygon with a hole.

#include <iostream>

#include "lers/lers.hpp"

int main() {
  // Outer ring and holes, in any orientation. Touching the boundary is
  // allowed; crossing it is not.
  const lers::Polygon room{
      {{0, 0}, {12, 0}, {12, 8}, {7, 8}, {7, 5}, {0, 5}}, // an L-shaped room
      {{{8, 2}, {10, 2}, {10, 3}, {8, 3}}},               // a table (hole)
  };

  // 1. Axis-parallel, fixed aspect ratio (width / height = 2): exact.
  lers::AxisParallelOptions ap;
  ap.aspect_ratio = 2.0;
  if (const auto r = lers::largest_axis_parallel_rectangle(room, ap))
    std::cout << "ap   (aspect 2):  " << *r << "  area " << r->area() << '\n';

  // 2. Axis-parallel, any aspect ratio, largest area: exact.
  if (const auto r = lers::largest_axis_parallel_rectangle_free_aspect(room))
    std::cout << "free (any aspect): " << *r << "  area " << r->area() << '\n';

  // 3. Any rotation, fixed aspect ratio: certified branch and bound.
  lers::RotatedOptions rr;
  rr.aspect_ratio = 2.0;
  lers::RotatedStats stats;
  rr.stats = &stats;
  if (const auto r = lers::largest_rotated_rectangle(room, rr))
    std::cout << "rr   (aspect 2):  " << *r << "  area " << r->area()
              << "  (optimal up to " << stats.certified_precision << ")\n";

  // Every result is verified with exact predicates; you can check it too.
  const auto r = lers::largest_axis_parallel_rectangle(room, ap);
  std::cout << "contained: " << std::boolalpha << lers::contains(room, *r)
            << '\n';
}
