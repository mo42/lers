// Renders the pictures of the README (docs/images/*.svg) with the library.
//
//   gallery <output directory>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numbers>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "lers/lers.hpp"

namespace {

using lers::Polygon;
using lers::Rectangle;
using lers::Ring;
using lers::Vec2;

// --- shapes ----------------------------------------------------------------

Ring blob(Vec2 c, double r, int n, double wobble, double phase) {
  Ring ring;
  for (int i = 0; i < n; ++i) {
    const double t = 2.0 * std::numbers::pi * i / n;
    const double s = r * (1.0 + wobble * std::sin(3 * t + phase) +
                          0.5 * wobble * std::cos(5 * t + 2 * phase));
    ring.push_back({c.x + s * std::cos(t), c.y + s * std::sin(t)});
  }
  return ring;
}

/// A lake with three islands.
Polygon lake() {
  Polygon p;
  for (int i = 0; i < 160; ++i) {
    const double t = 2.0 * std::numbers::pi * i / 160;
    const double r = 10 + 2.2 * std::sin(3 * t) + 1.3 * std::cos(5 * t + 1) +
                     0.6 * std::sin(11 * t);
    p.outer.push_back({1.4 * r * std::cos(t), r * std::sin(t)});
  }
  p.holes.push_back(blob({3.0, 1.5}, 1.6, 9, 0.15, 0.3));
  p.holes.push_back(blob({-4.5, -2.2}, 1.2, 7, 0.2, 1.1));
  p.holes.push_back(blob({-1.5, 4.0}, 1.0, 6, 0.1, 2.0));
  return p;
}

/// A square field with small triangular holes on a jittered grid.
Polygon field(int g) {
  Polygon p;
  p.outer = {{0, 0}, {double(g), 0}, {double(g), double(g)}, {0, double(g)}};
  std::uint64_t x = 12345;
  auto rnd = [&] { // xorshift, in [-0.3, 0.3]
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return (double(x % 10000) / 10000.0 - 0.5) * 0.6;
  };
  for (int i = 0; i < g; ++i)
    for (int j = 0; j < g; ++j) {
      const double cx = i + 0.5 + rnd(), cy = j + 0.5 + rnd(), r = 0.08;
      p.holes.push_back({{cx - r, cy - r}, {cx, cy + r}, {cx + r, cy - r}});
    }
  return p;
}

// --- SVG -------------------------------------------------------------------

struct Panel {
  const Polygon* polygon = nullptr;
  std::vector<Rectangle> rects;
  std::vector<std::vector<Vec2>> lines; // polylines (profiles)
  std::vector<std::pair<Vec2, Vec2>> dashed;
  std::string title;
};

class Svg {
public:
  Svg(double panel_w, double panel_h) : w_(panel_w), h_(panel_h) {}

  void add(const Panel& p) { panels_.push_back(p); }

  std::string str() const {
    const double pad = 12, title_h = 26;
    const double W = double(panels_.size()) * (w_ + pad) + pad;
    const double H = h_ + 2 * pad + title_h;
    std::ostringstream o;
    o.precision(5);
    o << "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 " << W << ' '
      << H << "' width='" << W << "' height='" << H
      << "' font-family='Helvetica, Arial, sans-serif'>\n"
      << "<rect width='100%' height='100%' fill='#ffffff'/>\n";
    for (std::size_t k = 0; k < panels_.size(); ++k) {
      const Panel& p = panels_[k];
      const lers::BoundingBox b = lers::bounding_box(p.polygon->outer);
      const double s = std::min(w_ / b.width(), h_ / b.height());
      const double ox = pad + double(k) * (w_ + pad) + (w_ - s * b.width()) / 2;
      const double oy = pad + (h_ - s * b.height()) / 2;
      auto X = [&](Vec2 v) { return ox + (v.x - b.min.x) * s; };
      auto Y = [&](Vec2 v) { return oy + (b.max.y - v.y) * s; };
      auto path = [&](const Ring& r) {
        std::ostringstream d;
        d.precision(6);
        for (std::size_t i = 0; i < r.size(); ++i)
          d << (i ? 'L' : 'M') << X(r[i]) << ',' << Y(r[i]);
        d << 'Z';
        return d.str();
      };
      std::string d = path(p.polygon->outer);
      for (const Ring& hole : p.polygon->holes)
        d += path(hole);
      o << "<path d='" << d
        << "' fill='#dbe7f3' stroke='#35506b' stroke-width='1' "
           "fill-rule='evenodd'/>\n";
      for (const auto& [a, c] : p.dashed)
        o << "<line x1='" << X(a) << "' y1='" << Y(a) << "' x2='" << X(c)
          << "' y2='" << Y(c)
          << "' stroke='#7a7a7a' stroke-width='1' stroke-dasharray='4 3'/>\n";
      for (std::size_t i = 0; i < p.lines.size(); ++i) {
        o << "<polyline fill='none' stroke='"
          << (i % 2 == 0 ? "#2a9d8f" : "#8e44ad")
          << "' stroke-width='2' points='";
        for (Vec2 v : p.lines[i])
          o << X(v) << ',' << Y(v) << ' ';
        o << "'/>\n";
      }
      for (const Rectangle& r : p.rects) {
        o << "<polygon points='";
        for (Vec2 v : r.corners)
          o << X(v) << ',' << Y(v) << ' ';
        o << "' fill='#f4a261' fill-opacity='0.75' stroke='#c0582a' "
             "stroke-width='1.5'/>\n";
      }
      o << "<text x='" << pad + double(k) * (w_ + pad) + w_ / 2 << "' y='"
        << H - pad / 2 - 4
        << "' text-anchor='middle' font-size='14' fill='#222'>" << p.title
        << "</text>\n";
    }
    o << "</svg>\n";
    return o.str();
  }

private:
  double w_, h_;
  std::vector<Panel> panels_;
};

void write(const std::string& path, const std::string& text) {
  std::ofstream out(path);
  out << text;
  std::cout << "wrote " << path << '\n';
}

std::string fmt(double v) {
  std::ostringstream o;
  o.precision(3);
  o << v;
  return o.str();
}

/// Records the chord on which the final best square was found.
class ChordRecorder : public lers::AxisParallelObserver {
public:
  void chord(const lers::Segment& c, const std::vector<Vec2>& left,
             const std::vector<Vec2>& right) override {
    cur_ = {c.start(), c.target()};
    cl_ = left;
    cr_ = right;
  }
  void new_best(const Rectangle&) override {
    chord_ = cur_;
    left_ = cl_;
    right_ = cr_;
  }
  std::pair<Vec2, Vec2> chord_;
  std::vector<Vec2> left_, right_;

private:
  std::pair<Vec2, Vec2> cur_;
  std::vector<Vec2> cl_, cr_;
};

} // namespace

int main(int argc, char** argv) {
  const std::string dir = argc > 1 ? argv[1] : "docs/images";

  // 1. The three problems on the lake.
  {
    const Polygon p = lake();
    const double aspect = 2.5;
    lers::AxisParallelOptions ap;
    ap.aspect_ratio = aspect;
    lers::RotatedOptions rr;
    rr.aspect_ratio = aspect;
    const auto a = lers::largest_axis_parallel_rectangle(p, ap);
    const auto f = lers::largest_axis_parallel_rectangle_free_aspect(p);
    const auto r = lers::largest_rotated_rectangle(p, rr);
    Svg svg(300, 230);
    svg.add({&p, {*a}, {}, {}, "ap: aspect 2.5, area " + fmt(a->area())});
    svg.add({&p, {*f}, {}, {}, "free: any aspect, area " + fmt(f->area())});
    svg.add({&p, {*r}, {}, {}, "rr: aspect 2.5, rotated, area " + fmt(r->area())});
    write(dir + "/problems.svg", svg.str());
  }

  // 2. Free aspect versus the best square on a field with many holes.
  {
    const Polygon p = field(12);
    const auto f = lers::largest_axis_parallel_rectangle_free_aspect(p);
    const auto s = lers::largest_axis_parallel_rectangle(p);
    const double w = std::abs(f->corners[1].x - f->corners[0].x);
    const double h = std::abs(f->corners[3].y - f->corners[0].y);
    Svg svg(300, 300);
    svg.add({&p, {*s}, {}, {}, "largest square, area " + fmt(s->area())});
    svg.add({&p, {*f}, {}, {}, "largest rectangle (aspect " +
                                  fmt(std::max(w / h, h / w)) + "), area " +
                                  fmt(f->area())});
    write(dir + "/free_vs_square.svg", svg.str());
  }

  // 3. How the divide and conquer finds the square: the chord of the split
  //    line and the nearest boundary to its left and right.
  {
    const Polygon p = lake();
    ChordRecorder rec;
    lers::AxisParallelOptions ap;
    ap.observer = &rec;
    const auto a = lers::largest_axis_parallel_rectangle(p, ap);
    Svg svg(420, 320);
    svg.add({&p, {*a}, {rec.left_, rec.right_}, {rec.chord_},
             "chord of the split line (dashed), nearest boundary left / right"});
    write(dir + "/dc_chord.svg", svg.str());
  }
}
