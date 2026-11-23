// Chan's algorithm for laminar segment pairs (Problem 2.1 of [Chan, SoCG
// 2021]) and its use for chords with step profiles. See laminar_pairs.hpp.
//
// Notation. A pair (s, t) is "good" for r if t.lo < s.lo < t.hi < s.hi and
// (x[t.hi] - x[s.lo]) (t.y - s.y) > r. For s define the curve
//   g_s(x) = s.y + r / (x - x[s.lo])     (x > x[s.lo]; +inf otherwise).
// The pair is good iff the right endpoint (x[t.hi], t.y) of t lies above
// g_s (and the index conditions hold). For a > a', g_a - g_a' is decreasing
// where both are finite, so the curves are pseudo-lines: the one with the
// larger x[s.lo] ("smaller pseudo-slope") is above to the left of their
// single crossing and below to the right.

#include "axis_parallel/laminar_pairs.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <utility>

namespace lers::detail::laminar {
namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
/// Base case: brute force at or below this many pairs or segments.
constexpr std::size_t kBrutePairs = 1024;
constexpr std::size_t kBruteSegs = 64;
/// Randomized optimization: S and T are each cut into this many groups.
constexpr std::size_t kGroups = 8;

using u32 = std::uint32_t;

std::size_t idx(u32 v) { return static_cast<std::size_t>(v); }
u32 u(std::size_t v) { return static_cast<u32>(v); }

/// A curve g_s: a = x[s.lo], y = s.y.
struct Curve {
  double a = 0.0;
  double y = 0.0;
};

double eval(const Curve& c, double r, double x) {
  if (x == kInf)
    return c.y;
  return x > c.a ? c.y + r / (x - c.a) : kInf;
}

/// x* where the curve with the larger a (call it c) goes below the other
/// (e): c < e exactly for x > x*. +inf if c is never below e.
double crossing(const Curve& p, const Curve& q, double r) {
  const Curve& c = p.a >= q.a ? p : q;
  const Curve& e = p.a >= q.a ? q : p;
  if (!(c.y < e.y))
    return kInf;
  const double d = c.a - e.a;
  const double k = r * d / (e.y - c.y);
  return 0.5 * ((c.a + e.a) + std::sqrt(d * d + 4.0 * k));
}

/// Lower envelope swept from right to left. Every inserted curve has a
/// larger a than all curves inserted before, so where it is below the
/// envelope, it is so on an interval ending at the current position.
/// Optionally records the envelope as pieces (curve, (xl, xr]).
class LeftSweep {
public:
  struct Piece {
    u32 c;
    double xl, xr;
  };

  LeftSweep(const std::vector<Curve>& curves, double r,
            std::vector<Piece>* record)
      : C_(curves), r_(r), rec_(record) {}

  /// Move to position x (non-increasing over calls).
  void advance(double x) {
    while (!st_.empty() && st_.back().left >= x) {
      emit(st_.back().c, st_.back().left, since_);
      since_ = st_.back().left;
      st_.pop_back();
    }
  }

  /// Insert curve c at the current position x (after advance(x)).
  void insert(u32 c, double x) {
    const Curve& cc = C_[idx(c)];
    if (st_.empty()) {
      st_.push_back({c, cc.a});
      since_ = x;
      return;
    }
    if (!(eval(cc, r_, x) < eval(C_[idx(st_.back().c)], r_, x)))
      return; // never below the envelope further left
    emit(st_.back().c, x, since_);
    while (!st_.empty()) {
      const Top& t = st_.back();
      if (eval(cc, r_, t.left) < eval(C_[idx(t.c)], r_, t.left))
        st_.pop_back(); // c is below this whole piece
      else
        break;
    }
    const double left =
        st_.empty() ? cc.a
                    : std::max(crossing(cc, C_[idx(st_.back().c)], r_),
                               st_.back().left);
    st_.push_back({c, left});
    since_ = x;
  }

  /// Curve of the envelope at the current position, or -1.
  std::int64_t top() const {
    return st_.empty() ? -1 : static_cast<std::int64_t>(st_.back().c);
  }

  /// Record the remaining envelope down to x_end.
  void finish(double x_end) {
    while (!st_.empty()) {
      const Top t = st_.back();
      emit(t.c, std::max(t.left, x_end), since_);
      if (t.left <= x_end)
        break;
      since_ = t.left;
      st_.pop_back();
    }
    st_.clear();
  }

private:
  struct Top {
    u32 c;
    double left; ///< the curve is on the envelope on (left, ...]
  };
  void emit(u32 c, double xl, double xr) {
    if (rec_ && xl < xr)
      rec_->push_back({c, xl, xr});
  }
  const std::vector<Curve>& C_;
  double r_;
  std::vector<Piece>* rec_;
  std::vector<Top> st_;
  double since_ = kInf;
};

/// Mirror image: swept from left to right; every inserted curve has a
/// smaller a than all before, so it is below the envelope (if at all) on an
/// interval starting at the current position.
class RightSweep {
public:
  RightSweep(const std::vector<Curve>& curves, double r)
      : C_(curves), r_(r) {}

  void advance(double x) {
    while (!st_.empty() && st_.back().right <= x)
      st_.pop_back();
  }

  void insert(u32 c, double x) {
    const Curve& cc = C_[idx(c)];
    if (st_.empty()) {
      st_.push_back({c, kInf});
      return;
    }
    if (!(eval(cc, r_, x) < eval(C_[idx(st_.back().c)], r_, x)))
      return;
    while (!st_.empty()) {
      const Top& t = st_.back();
      if (eval(cc, r_, t.right) < eval(C_[idx(t.c)], r_, t.right))
        st_.pop_back();
      else
        break;
    }
    const double right =
        st_.empty() ? kInf
                    : std::min(crossing(cc, C_[idx(st_.back().c)], r_),
                               st_.back().right);
    st_.push_back({c, right});
  }

  std::int64_t top() const {
    return st_.empty() ? -1 : static_cast<std::int64_t>(st_.back().c);
  }

private:
  struct Top {
    u32 c;
    double right; ///< the curve is on the envelope on [..., right)
  };
  const std::vector<Curve>& C_;
  double r_;
  std::vector<Top> st_;
};

/// Order of segment indices by (hi ascending, lo descending), by two
/// counting passes: within one node of the interval tree this lists the
/// (nested) segments from the innermost to the outermost.
std::vector<u32> nest_order(const std::vector<Seg>& segs, std::size_t N) {
  std::vector<u32> by_lo(segs.size()), out(segs.size());
  std::vector<std::size_t> cnt(N + 1, 0);
  for (const Seg& s : segs)
    ++cnt[N - 1 - idx(s.lo)]; // lo descending
  std::exclusive_scan(cnt.begin(), cnt.end(), cnt.begin(), std::size_t{0});
  for (std::size_t i = 0; i < segs.size(); ++i)
    by_lo[cnt[N - 1 - idx(segs[i].lo)]++] = u(i);
  std::fill(cnt.begin(), cnt.end(), 0);
  for (const Seg& s : segs)
    ++cnt[idx(s.hi)];
  std::exclusive_scan(cnt.begin(), cnt.end(), cnt.begin(), std::size_t{0});
  for (u32 i : by_lo)
    out[cnt[idx(segs[idx(i)].hi)]++] = i;
  return out;
}

/// Sub-instances of `in`, each given by subsets of S and T, with their
/// endpoints renumbered in sorted order without sorting: one pass over the
/// positions of `in`. O(N + total size).
struct SubSpec {
  std::vector<u32> s, t; ///< indices into in.S / in.T
};

std::vector<Instance> subdivide(const Instance& in,
                                const std::vector<SubSpec>& specs) {
  const std::size_t N = in.x.size();
  const std::size_t nS = in.S.size();
  const std::size_t nT = in.T.size();
  // Segment g: g < nS is S[g], else T[g - nS].
  auto seg = [&](std::size_t g) -> const Seg& {
    return g < nS ? in.S[g] : in.T[g - nS];
  };
  // Endpoints by position (CSR).
  std::vector<std::size_t> pstart(N + 1, 0);
  for (std::size_t g = 0; g < nS + nT; ++g) {
    ++pstart[idx(seg(g).lo) + 1];
    ++pstart[idx(seg(g).hi) + 1];
  }
  std::partial_sum(pstart.begin(), pstart.end(), pstart.begin());
  std::vector<std::size_t> pfill(pstart.begin(), pstart.end() - 1);
  std::vector<std::size_t> ends(2 * (nS + nT)); // 2g = lo, 2g + 1 = hi
  for (std::size_t g = 0; g < nS + nT; ++g) {
    ends[pfill[idx(seg(g).lo)]++] = 2 * g;
    ends[pfill[idx(seg(g).hi)]++] = 2 * g + 1;
  }
  // Memberships of each segment (CSR): (sub, local index).
  std::vector<std::size_t> mstart(nS + nT + 1, 0);
  for (const SubSpec& sp : specs) {
    for (u32 i : sp.s)
      ++mstart[idx(i) + 1];
    for (u32 i : sp.t)
      ++mstart[nS + idx(i) + 1];
  }
  std::partial_sum(mstart.begin(), mstart.end(), mstart.begin());
  std::vector<std::size_t> mfill(mstart.begin(), mstart.end() - 1);
  std::vector<std::pair<u32, u32>> mem(mstart.back());
  std::vector<Instance> out(specs.size());
  for (std::size_t k = 0; k < specs.size(); ++k) {
    const SubSpec& sp = specs[k];
    out[k].S.resize(sp.s.size());
    out[k].T.resize(sp.t.size());
    for (std::size_t l = 0; l < sp.s.size(); ++l) {
      out[k].S[l].y = in.S[idx(sp.s[l])].y;
      mem[mfill[idx(sp.s[l])]++] = {u(k), u(l)};
    }
    for (std::size_t l = 0; l < sp.t.size(); ++l) {
      out[k].T[l].y = in.T[idx(sp.t[l])].y;
      mem[mfill[nS + idx(sp.t[l])]++] = {u(k), u(sp.s.size() + l)};
    }
  }
  std::vector<std::size_t> last(specs.size(), N);
  for (std::size_t p = 0; p < N; ++p) {
    for (std::size_t e = pstart[p]; e < pstart[p + 1]; ++e) {
      const std::size_t g = ends[e] / 2;
      const bool hi = ends[e] % 2 == 1;
      for (std::size_t m = mstart[g]; m < mstart[g + 1]; ++m) {
        const auto [k, l] = mem[m];
        Instance& o = out[idx(k)];
        if (last[idx(k)] != p) {
          o.x.push_back(in.x[p]);
          last[idx(k)] = p;
        }
        const u32 pos = u(o.x.size() - 1);
        Seg& s = idx(l) < o.S.size() ? o.S[idx(l)] : o.T[idx(l) - o.S.size()];
        (hi ? s.hi : s.lo) = pos;
      }
    }
  }
  return out;
}

Pair brute_decide(const Instance& in, double r, Stats* st) {
  for (std::size_t i = 0; i < in.S.size(); ++i)
    for (std::size_t j = 0; j < in.T.size(); ++j) {
      const double v = value(in, in.S[i], in.T[j]);
      if (v > r) {
        if (st)
          st->brute_pairs += i * in.T.size() + j + 1;
        return {static_cast<std::int64_t>(i), static_cast<std::int64_t>(j), v};
      }
    }
  if (st)
    st->brute_pairs += in.S.size() * in.T.size();
  return {};
}

Pair decide_rec(const Instance& in, double r, Stats* st, std::size_t depth);

/// The interval tree of an instance: leaves are the positions 0..N-1,
/// padded to P = 2^L. A segment is stored at the lowest node whose range
/// contains both endpoints; it contains that node's dividing position mid
/// (lo < mid <= hi).
struct Tree {
  std::size_t N = 0, P = 0, L = 0;
  std::vector<std::size_t> offset; ///< first node id of each level
  std::size_t nodes = 0;

  explicit Tree(std::size_t n) : N(n) {
    P = std::bit_ceil(std::max<std::size_t>(n, 2));
    L = static_cast<std::size_t>(std::countr_zero(P));
    offset.assign(L + 2, 0);
    for (std::size_t lev = 1; lev <= L; ++lev)
      offset[lev + 1] = offset[lev] + (P >> lev);
    nodes = offset[L + 1];
  }
  std::size_t level(const Seg& s) const {
    return static_cast<std::size_t>(std::bit_width(s.lo ^ s.hi));
  }
  std::size_t node(const Seg& s) const {
    const std::size_t lev = level(s);
    return offset[lev] + (idx(s.lo) >> lev);
  }
  std::size_t node_level(std::size_t v) const {
    std::size_t lev = 1;
    while (offset[lev + 1] <= v)
      ++lev;
    return lev;
  }
  /// Position range [first, last) of node v.
  std::pair<std::size_t, std::size_t> range(std::size_t v) const {
    const std::size_t lev = node_level(v);
    const std::size_t k = v - offset[lev];
    return {k << lev, std::min((k + 1) << lev, N)};
  }
};

/// CSR lists of segments per node, each from innermost to outermost.
struct NodeLists {
  std::vector<std::size_t> start;
  std::vector<u32> items;
  std::size_t size(std::size_t v) const { return start[v + 1] - start[v]; }
  const u32* begin(std::size_t v) const { return items.data() + start[v]; }
};

NodeLists node_lists(const Tree& tr, const std::vector<Seg>& segs) {
  NodeLists nl;
  nl.start.assign(tr.nodes + 1, 0);
  for (const Seg& s : segs)
    ++nl.start[tr.node(s) + 1];
  std::partial_sum(nl.start.begin(), nl.start.end(), nl.start.begin());
  std::vector<std::size_t> fill(nl.start.begin(), nl.start.end() - 1);
  nl.items.resize(segs.size());
  for (u32 i : nest_order(segs, tr.N))
    nl.items[fill[tr.node(segs[idx(i)])]++] = i;
  return nl;
}

/// Case 1: both segments stored at the same node v (Chan's Corollary 2.2).
/// For s_i (innermost first), the partners are the t_j with
/// a(i) <= j <= c(i): t_j.lo < s_i.lo and t_j.hi < s_i.hi (s.lo < t.hi
/// holds as both contain the dividing position). a and c are
/// non-decreasing, so the ranges are pseudo-segments with monotone ends;
/// greedy stabbing splits them into groups, and each group is handled as
/// two families of pseudo-rays (Chan's Lemma 2.1(b)).
Pair case_same_node(const Instance& in, double r, const u32* Sv,
                    std::size_t p, const u32* Tv, std::size_t q) {
  std::vector<Curve> curves(p);
  std::vector<std::size_t> a(p), c(p);
  std::size_t ja = 0, jc = 0;
  for (std::size_t i = 0; i < p; ++i) {
    const Seg& s = in.S[idx(Sv[i])];
    curves[i] = {in.x[idx(s.lo)], s.y};
    while (ja < q && !(in.T[idx(Tv[ja])].lo < s.lo))
      ++ja;
    while (jc < q && in.T[idx(Tv[jc])].hi < s.hi)
      ++jc;
    a[i] = ja;
    c[i] = jc; // exclusive: partners are [a, c)
  }
  auto qx = [&](std::size_t j) { return in.x[idx(in.T[idx(Tv[j])].hi)]; };
  auto qy = [&](std::size_t j) { return in.T[idx(Tv[j])].y; };
  auto check = [&](std::int64_t ci, std::size_t j) -> Pair {
    if (ci < 0)
      return {};
    const u32 s = Sv[static_cast<std::size_t>(ci)];
    const u32 t = Tv[j];
    const double v = value(in, in.S[idx(s)], in.T[idx(t)]);
    if (v > r)
      return {static_cast<std::int64_t>(s), static_cast<std::int64_t>(t), v};
    return {};
  };
  std::size_t i = 0;
  while (i < p) {
    if (a[i] >= c[i]) {
      ++i;
      continue;
    }
    const std::size_t line = c[i] - 1; // leftmost right end (ranks)
    const std::size_t i0 = i;
    std::size_t i1 = i;
    while (i1 + 1 < p && (a[i1 + 1] >= c[i1 + 1] || a[i1 + 1] <= line))
      ++i1;
    // Members with non-empty ranges in [i0, i1] all contain `line`.
    // Family A: right parts [line, c - 1], swept right to left; activated
    // by decreasing c, i.e. decreasing i (increasing a).
    {
      LeftSweep sw(curves, r, nullptr);
      std::size_t ia = i1 + 1;
      std::size_t maxc = line + 1;
      for (std::size_t m = i0; m <= i1; ++m)
        if (a[m] < c[m])
          maxc = std::max(maxc, c[m]);
      for (std::size_t j = maxc; j-- > line;) {
        const double x = qx(j);
        sw.advance(x);
        while (ia > i0 && (a[ia - 1] >= c[ia - 1] || c[ia - 1] > j)) {
          --ia;
          if (a[ia] < c[ia])
            sw.insert(u(ia), x);
        }
        if (const Pair hit = check(sw.top(), j); hit.found())
          return hit;
      }
    }
    // Family B: left parts [a, line], swept left to right; activated by
    // increasing a, i.e. increasing i (decreasing x[s.lo]).
    {
      RightSweep sw(curves, r);
      std::size_t ib = i0;
      std::size_t mina = line;
      for (std::size_t m = i0; m <= i1; ++m)
        if (a[m] < c[m])
          mina = std::min(mina, a[m]);
      for (std::size_t j = mina; j <= line; ++j) {
        const double x = qx(j);
        sw.advance(x);
        while (ib <= i1 && (a[ib] >= c[ib] || a[ib] <= j)) {
          if (a[ib] < c[ib])
            sw.insert(u(ib), x);
          ++ib;
        }
        if (const Pair hit = check(sw.top(), j); hit.found())
          return hit;
      }
    }
    (void)qy;
    i = i1 + 1;
  }
  return {};
}

/// Case 2: s stored strictly below t in the tree (Chan's Theorem 2.3).
Pair case_lower(const Instance& in, double r, const Tree& tr,
                const NodeLists& Sl, Stats* st, std::size_t depth) {
  const std::size_t N = in.x.size();
  const std::size_t n = in.S.size() + in.T.size();
  const std::size_t b =
      std::max<std::size_t>(2, static_cast<std::size_t>(std::bit_width(n)));
  // Slabs of b right endpoints of T each, as position ranges.
  std::vector<std::size_t> hi_count(N, 0);
  for (const Seg& t : in.T)
    ++hi_count[idx(t.hi)];
  std::vector<std::size_t> sigma_of(N);
  std::vector<std::size_t> sigma_first{0};
  std::size_t count = 0;
  for (std::size_t pos = 0; pos < N; ++pos) {
    if (count >= b) {
      sigma_first.push_back(pos);
      count = 0;
    }
    sigma_of[pos] = sigma_first.size() - 1;
    count += hi_count[pos];
  }
  const std::size_t K = sigma_first.size();
  sigma_first.push_back(N);
  std::vector<std::vector<u32>> Ssig(K), Tsig(K);
  for (std::size_t j = 0; j < in.T.size(); ++j)
    Tsig[sigma_of[idx(in.T[j].hi)]].push_back(u(j));
  // Envelopes E_v and the slabs they meet.
  std::vector<std::size_t> mark(in.S.size(), K);
  std::vector<Curve> curves;
  std::vector<LeftSweep::Piece> pieces;
  for (std::size_t v = 0; v < tr.nodes; ++v) {
    const std::size_t p = Sl.size(v);
    if (p == 0)
      continue;
    const u32* Sv = Sl.begin(v);
    const auto [first, last] = tr.range(v);
    curves.resize(p);
    for (std::size_t i = 0; i < p; ++i) {
      const Seg& s = in.S[idx(Sv[i])];
      curves[i] = {in.x[idx(s.lo)], s.y};
    }
    pieces.clear();
    LeftSweep sw(curves, r, &pieces);
    // Rays: s is defined for positions lo < pos < hi, i.e. up to hi - 1.
    // Outermost first (decreasing hi, increasing x[s.lo]).
    for (std::size_t i = p; i-- > 0;) {
      const Seg& s = in.S[idx(Sv[i])];
      if (s.hi - 1 <= s.lo)
        continue;
      const double x = in.x[idx(s.hi) - 1];
      sw.advance(x);
      sw.insert(u(i), x);
    }
    sw.finish(in.x[first]);
    // Pieces come from right to left; walk the slabs alongside.
    std::size_t k = sigma_of[last - 1];
    for (const LeftSweep::Piece& pc : pieces) {
      while (k > sigma_of[first] && in.x[sigma_first[k]] > pc.xr)
        --k;
      for (std::size_t kk = k;; --kk) {
        const double sx_hi = in.x[sigma_first[kk + 1] - 1];
        const double sx_lo = in.x[sigma_first[kk]];
        if (sx_hi > pc.xl && sx_lo <= pc.xr) {
          const u32 s = Sv[idx(pc.c)];
          if (mark[idx(s)] != kk) {
            mark[idx(s)] = kk;
            Ssig[kk].push_back(s);
          }
        }
        if (kk == sigma_of[first] || sx_lo <= pc.xl)
          break;
      }
    }
  }
  // Recursive calls on (T_sigma, block of S_sigma).
  std::vector<SubSpec> specs;
  for (std::size_t k = 0; k < K; ++k) {
    if (Tsig[k].empty())
      continue;
    for (std::size_t from = 0; from < Ssig[k].size(); from += b) {
      SubSpec sp;
      sp.s.assign(Ssig[k].begin() + static_cast<std::ptrdiff_t>(from),
                  Ssig[k].begin() + static_cast<std::ptrdiff_t>(
                                        std::min(from + b, Ssig[k].size())));
      sp.t = Tsig[k];
      specs.push_back(std::move(sp));
    }
  }
  if (specs.empty())
    return {};
  const std::vector<Instance> subs = subdivide(in, specs);
  for (std::size_t k = 0; k < subs.size(); ++k) {
    const Pair p = decide_rec(subs[k], r, st, depth + 1);
    if (p.found())
      return {static_cast<std::int64_t>(
                  specs[k].s[static_cast<std::size_t>(p.s)]),
              static_cast<std::int64_t>(
                  specs[k].t[static_cast<std::size_t>(p.t)]),
              p.value};
  }
  return {};
}

/// Mirror: x -> -x on positions p -> P - 1 - p (keeps the tree levels),
/// S and T swapped, y negated. Good pairs map to good pairs with the same
/// value, and "s below t" becomes "t below s".
Instance mirror(const Instance& in, std::size_t P) {
  const std::size_t N = in.x.size();
  Instance m;
  m.x.resize(P);
  for (std::size_t q = P - N; q < P; ++q)
    m.x[q] = -in.x[P - 1 - q];
  for (std::size_t q = P - N; q-- > 0;)
    m.x[q] = m.x[q + 1] - 1.0; // unused padding, kept increasing
  auto flip = [&](const Seg& s) {
    return Seg{u(P - 1 - idx(s.hi)), u(P - 1 - idx(s.lo)), -s.y};
  };
  for (const Seg& t : in.T)
    m.S.push_back(flip(t));
  for (const Seg& s : in.S)
    m.T.push_back(flip(s));
  return m;
}

Pair decide_rec(const Instance& in, double r, Stats* st, std::size_t depth) {
  if (st) {
    ++st->decisions;
    st->max_depth = std::max(st->max_depth, depth);
  }
  if (in.S.empty() || in.T.empty())
    return {};
  // Subproblems of case 2 have at most 2b = 2 bit_width(n) segments; the
  // base case covers every n where that would not be smaller than n.
  const std::size_t n = in.S.size() + in.T.size();
  if (in.S.size() * in.T.size() <= kBrutePairs ||
      n <= std::max<std::size_t>(kBruteSegs,
                                 4 * static_cast<std::size_t>(std::bit_width(n))))
    return brute_decide(in, r, st);
  const Tree tr(in.x.size());
  const NodeLists Sl = node_lists(tr, in.S);
  const NodeLists Tl = node_lists(tr, in.T);
  // Case 1: same node.
  for (std::size_t v = 0; v < tr.nodes; ++v) {
    if (Sl.size(v) == 0 || Tl.size(v) == 0)
      continue;
    const Pair p =
        case_same_node(in, r, Sl.begin(v), Sl.size(v), Tl.begin(v), Tl.size(v));
    if (p.found())
      return p;
  }
  // Case 2: s strictly below t.
  if (const Pair p = case_lower(in, r, tr, Sl, st, depth); p.found())
    return p;
  // Case 3: t strictly below s, as case 2 of the mirror image.
  Instance m = mirror(in, tr.P);
  const Tree tm(m.x.size());
  const NodeLists Ml = node_lists(tm, m.S);
  const Pair p = case_lower(m, r, tm, Ml, st, depth);
  if (p.found())
    return {p.t, p.s, p.value}; // m.S are in.T and m.T are in.S
  return {};
}

Pair maximize_rec(const Instance& in, double r, std::mt19937_64& rng,
                  Stats* st, std::size_t depth) {
  if (in.S.empty() || in.T.empty())
    return {};
  if (in.S.size() * in.T.size() <= 4 * kBrutePairs)
    return brute_max(in, r);
  // Chan's technique: split into kS * kT subproblems (every pair lies in
  // exactly one), visit them in random order, and recurse only into those
  // that beat the best value so far; the decision procedure tests that.
  const std::size_t kS = std::min(kGroups, in.S.size());
  const std::size_t kT = std::min(kGroups, in.T.size());
  std::vector<SubSpec> specs(kS * kT);
  for (std::size_t gs = 0; gs < kS; ++gs)
    for (std::size_t gt = 0; gt < kT; ++gt) {
      SubSpec& sp = specs[gs * kT + gt];
      for (std::size_t i = gs * in.S.size() / kS;
           i < (gs + 1) * in.S.size() / kS; ++i)
        sp.s.push_back(u(i));
      for (std::size_t j = gt * in.T.size() / kT;
           j < (gt + 1) * in.T.size() / kT; ++j)
        sp.t.push_back(u(j));
    }
  // Upper bound of a group pair: widest x extent times largest height
  // difference. Skipping a group that cannot beat the best value so far
  // only removes work, so Chan's expected bound still holds.
  std::vector<double> bound(specs.size());
  for (std::size_t k = 0; k < specs.size(); ++k) {
    double xs = kInf, ys = kInf, xt = -kInf, yt = -kInf;
    for (u32 i : specs[k].s) {
      xs = std::min(xs, in.x[idx(in.S[idx(i)].lo)]);
      ys = std::min(ys, in.S[idx(i)].y);
    }
    for (u32 j : specs[k].t) {
      xt = std::max(xt, in.x[idx(in.T[idx(j)].hi)]);
      yt = std::max(yt, in.T[idx(j)].y);
    }
    bound[k] = xt > xs && yt > ys ? (xt - xs) * (yt - ys) : -kInf;
  }
  std::vector<SubSpec> live;
  std::vector<std::size_t> live_of;
  for (std::size_t k = 0; k < specs.size(); ++k)
    if (bound[k] > r) {
      live.push_back(std::move(specs[k]));
      live_of.push_back(k);
    }
  specs = std::move(live);
  const std::vector<Instance> subs = subdivide(in, specs);
  std::vector<std::size_t> order(subs.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::shuffle(order.begin(), order.end(), rng);
  Pair best;
  best.value = r;
  for (std::size_t k : order) {
    if (!(bound[live_of[k]] > best.value) ||
        !decide_rec(subs[k], best.value, st, 0).found())
      continue;
    const Pair p = maximize_rec(subs[k], best.value, rng, st, depth + 1);
    if (p.found() && p.value > best.value)
      best = {static_cast<std::int64_t>(
                  specs[k].s[static_cast<std::size_t>(p.s)]),
              static_cast<std::int64_t>(
                  specs[k].t[static_cast<std::size_t>(p.t)]),
              p.value};
  }
  return best.found() ? best : Pair{};
}

/// Cartesian-tree intervals of atoms 0..M-1 (values v): node i covers
/// [L[i], R[i]], all values there are <= v[i] (max = true) or >= v[i];
/// ties: strictly greater to the left, greater or equal to the right, so
/// the intervals are the subtrees of one Cartesian tree (laminar).
void cartesian(const std::vector<double>& v, bool max,
               std::vector<std::size_t>& L, std::vector<std::size_t>& R,
               std::vector<std::size_t>& parent) {
  const std::size_t M = v.size();
  auto beats = [&](double p, double q) { return max ? p > q : p < q; };
  L.assign(M, 0);
  R.assign(M, 0);
  parent.assign(M, M);
  std::vector<std::size_t> stk;
  for (std::size_t i = 0; i < M; ++i) { // previous strictly beating
    while (!stk.empty() && !beats(v[stk.back()], v[i]))
      stk.pop_back();
    L[i] = stk.empty() ? 0 : stk.back() + 1;
    stk.push_back(i);
  }
  stk.clear();
  for (std::size_t i = M; i-- > 0;) { // next beating or equal
    while (!stk.empty() && beats(v[i], v[stk.back()]))
      stk.pop_back();
    R[i] = stk.empty() ? M - 1 : stk.back() - 1;
    stk.push_back(i);
  }
  for (std::size_t i = 0; i < M; ++i) {
    const bool has1 = L[i] > 0;
    const bool has2 = R[i] + 1 < M;
    if (has1 && (!has2 || !beats(v[L[i] - 1], v[R[i] + 1])))
      parent[i] = L[i] - 1;
    else if (has2)
      parent[i] = R[i] + 1;
  }
}

/// For every node of the tree (L, R, parent): the min (or max) of w over
/// its interval, bottom-up in order of interval length (counting sort).
std::vector<double> subtree_extreme(const std::vector<std::size_t>& L,
                                    const std::vector<std::size_t>& R,
                                    const std::vector<std::size_t>& parent,
                                    const std::vector<double>& w, bool min) {
  const std::size_t M = w.size();
  std::vector<std::size_t> cnt(M + 1, 0), order(M);
  for (std::size_t i = 0; i < M; ++i)
    ++cnt[R[i] - L[i]];
  std::exclusive_scan(cnt.begin(), cnt.end(), cnt.begin(), std::size_t{0});
  for (std::size_t i = 0; i < M; ++i)
    order[cnt[R[i] - L[i]]++] = i;
  std::vector<double> ext(w);
  for (std::size_t i : order)
    if (parent[i] < M)
      ext[parent[i]] = min ? std::min(ext[parent[i]], ext[i])
                           : std::max(ext[parent[i]], ext[i]);
  return ext;
}


/// Copy with one endpoint per position (x then only non-decreasing).
/// Endpoints at one x are ordered S.hi, T.hi, S.lo, T.lo, each group with
/// inner segments closer to the inside (his by lo descending, los by hi
/// descending). Then every strict inequality of the crossing condition
/// between endpoints at equal x is false, as it is for the reals, the
/// families stay laminar, and the mirror image has the same pattern.
/// Chan's slabs need this: each then holds exactly b right ends of T.
/// Two stable counting sorts, O(n + N).
Instance normalize(const Instance& in) {
  const std::size_t N = in.x.size();
  const std::size_t nS = in.S.size(), nT = in.T.size();
  const std::size_t E = 2 * (nS + nT);
  // Endpoint e: segment g = e / 2 (g < nS: S), hi if e odd.
  auto seg = [&](std::size_t g) -> const Seg& {
    return g < nS ? in.S[g] : in.T[g - nS];
  };
  auto pos = [&](std::size_t e) {
    const Seg& sg = seg(e / 2);
    return idx(e % 2 ? sg.hi : sg.lo);
  };
  auto other = [&](std::size_t e) { // the opposite end, for nesting
    const Seg& sg = seg(e / 2);
    return N - 1 - idx(e % 2 ? sg.lo : sg.hi); // descending
  };
  auto cls = [&](std::size_t e) {
    const bool isT = e / 2 >= nS;
    return (e % 2 ? 0u : 2u) + (isT ? 1u : 0u);
  };
  std::vector<std::size_t> a(E), b(E), cnt;
  std::iota(a.begin(), a.end(), std::size_t{0});
  cnt.assign(N + 1, 0);
  for (std::size_t e : a)
    ++cnt[other(e)];
  std::exclusive_scan(cnt.begin(), cnt.end(), cnt.begin(), std::size_t{0});
  for (std::size_t e : a)
    b[cnt[other(e)]++] = e;
  cnt.assign(4 * N + 1, 0);
  for (std::size_t e : b)
    ++cnt[4 * pos(e) + cls(e)];
  std::exclusive_scan(cnt.begin(), cnt.end(), cnt.begin(), std::size_t{0});
  for (std::size_t e : b)
    a[cnt[4 * pos(e) + cls(e)]++] = e;
  Instance out;
  out.x.resize(E);
  out.S = in.S;
  out.T = in.T;
  for (std::size_t k = 0; k < E; ++k) {
    const std::size_t e = a[k];
    out.x[k] = in.x[pos(e)];
    Seg& sg = e / 2 < nS ? out.S[e / 2] : out.T[e / 2 - nS];
    (e % 2 ? sg.hi : sg.lo) = u(k);
  }
  return out;
}
} // namespace

double value(const Instance& in, const Seg& s, const Seg& t) {
  if (!(t.lo < s.lo && s.lo < t.hi && t.hi < s.hi))
    return -kInf;
  return (in.x[idx(t.hi)] - in.x[idx(s.lo)]) * (t.y - s.y);
}

Pair brute_max(const Instance& in, double r) {
  Pair best;
  best.value = r;
  for (std::size_t i = 0; i < in.S.size(); ++i)
    for (std::size_t j = 0; j < in.T.size(); ++j) {
      const double v = value(in, in.S[i], in.T[j]);
      if (v > best.value)
        best = {static_cast<std::int64_t>(i), static_cast<std::int64_t>(j), v};
    }
  return best.found() ? best : Pair{};
}

Pair decide(const Instance& in, double r, Stats* stats) {
  return decide_rec(normalize(in), r, stats, 0);
}

Pair maximize(const Instance& in, double r, std::mt19937_64& rng,
              Stats* stats) {
  return maximize_rec(normalize(in), r, rng, stats, 0);
}

StepResult step_chord(const std::vector<double>& y,
                      const std::vector<double>& lam,
                      const std::vector<double>& rho, double best,
                      std::mt19937_64& rng, Stats* stats) {
  StepResult out;
  if (y.size() < 2)
    return out;
  const std::size_t T = y.size() - 1;
  const std::size_t M = 2 * T - 1; // atoms 1 .. 2T - 1
  const std::vector<double> lv(lam.begin() + 1,
                               lam.begin() + static_cast<std::ptrdiff_t>(M + 1));
  const std::vector<double> rv(rho.begin() + 1,
                               rho.begin() + static_cast<std::ptrdiff_t>(M + 1));
  // Atom k (0-based here, k + 1 in the 2T + 1 numbering) spans
  // (y[start], y[end]) with start = (k + 1) / 2 and end = (k + 2) / 2.
  auto start = [](std::size_t k) { return (k + 1) / 2; };
  auto end = [](std::size_t k) { return (k + 2) / 2; };
  std::vector<std::size_t> LL, LR, LP, RL, RR, RP;
  cartesian(lv, true, LL, LR, LP);
  cartesian(rv, false, RL, RR, RP);
  const std::vector<double> min_rho = subtree_extreme(LL, LR, LP, rv, true);
  const std::vector<double> max_lam = subtree_extreme(RL, RR, RP, lv, false);
  auto offer = [&](double lo, double hi, double left, double right) {
    const double a = (hi - lo) * (right - left);
    if (a > best && a > out.area) {
      out = {a, lo, hi, left, right};
    }
  };
  Instance in, mi;
  in.x = y;
  mi.x.resize(T + 1);
  for (std::size_t p = 0; p <= T; ++p)
    mi.x[p] = -y[T - p];
  for (std::size_t k = 0; k < M; ++k) {
    // Nested pairs: the best partner of an interval inside it.
    const std::size_t a = start(LL[k]), b = end(LR[k]);
    if (a < b) {
      offer(y[a], y[b], lv[k], min_rho[k]);
      in.S.push_back({u(a), u(b), lv[k]});
      mi.S.push_back({u(T - b), u(T - a), lv[k]});
    }
    const std::size_t c = start(RL[k]), d = end(RR[k]);
    if (c < d) {
      offer(y[c], y[d], max_lam[k], rv[k]);
      in.T.push_back({u(c), u(d), rv[k]});
      mi.T.push_back({u(T - d), u(T - c), rv[k]});
    }
  }
  // Crossing pairs, both orientations: Chan's Problem 2.1.
  const double floor = std::max(best, out.area);
  if (const Pair p = maximize(in, floor, rng, stats); p.found()) {
    const Seg& s = in.S[static_cast<std::size_t>(p.s)];
    const Seg& t = in.T[static_cast<std::size_t>(p.t)];
    offer(y[idx(s.lo)], y[idx(t.hi)], s.y, t.y);
  }
  if (const Pair p = maximize(mi, std::max(floor, out.area), rng, stats);
      p.found()) {
    const Seg& s = mi.S[static_cast<std::size_t>(p.s)];
    const Seg& t = mi.T[static_cast<std::size_t>(p.t)];
    // In the original: the lambda interval (a, b) starts first and the rho
    // interval (c, d) starts inside it; the window is (c, b), i.e.
    // (T - t.hi, T - s.lo) in mirrored positions.
    offer(y[T - idx(t.hi)], y[T - idx(s.lo)], s.y, t.y);
  }
  return out;
}

StepResult step_chord_brute(const std::vector<double>& y,
                            const std::vector<double>& lam,
                            const std::vector<double>& rho) {
  StepResult out;
  const std::size_t T = y.size() - 1;
  for (std::size_t a = 0; a < T; ++a)
    for (std::size_t b = a + 1; b <= T; ++b) {
      double L = -kInf, R = kInf;
      for (std::size_t t = a; t < b; ++t) { // pieces
        L = std::max(L, lam[2 * t + 1]);
        R = std::min(R, rho[2 * t + 1]);
      }
      for (std::size_t t = a + 1; t < b; ++t) { // inner points
        L = std::max(L, lam[2 * t]);
        R = std::min(R, rho[2 * t]);
      }
      const double area = (y[b] - y[a]) * (R - L);
      if (area > out.area)
        out = {area, y[a], y[b], L, R};
    }
  return out;
}

} // namespace lers::detail::laminar
