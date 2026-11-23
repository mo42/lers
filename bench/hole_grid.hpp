#pragma once

#include <cstdint>
#include <random>

#include "lers/geometry/polygon.hpp"

namespace lers::bench {

/// g x g square with one small triangular hole per unit cell at a jittered
/// position: n = 3 g^2 + 4.
inline Polygon hole_grid(int g, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> jitter(-0.3, 0.3);
  Polygon p;
  const double G = g;
  p.outer = {{0, 0}, {G, 0}, {G, G}, {0, G}};
  for (int i = 0; i < g; ++i)
    for (int j = 0; j < g; ++j) {
      const double cx = i + 0.5 + jitter(rng);
      const double cy = j + 0.5 + jitter(rng);
      const double r = 0.04;
      p.holes.push_back({{cx - r, cy - r}, {cx, cy + r}, {cx + r, cy - r}});
    }
  return p;
}

} // namespace lers::bench
