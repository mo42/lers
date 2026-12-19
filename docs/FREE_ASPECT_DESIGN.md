# Free aspect ratio: largest-area axis-parallel rectangle

`largest_axis_parallel_rectangle_free_aspect` maximizes the area of an
axis-parallel rectangle inside a polygon with holes over all aspect ratios.
It reuses the divide and conquer of `ap` (docs/DC_DESIGN.md) with a
different objective; slabs, spanning edges, bands, dead sides, chords and
profiles are unchanged, since they do not depend on the objective.

Code: `src/axis_parallel/area_cells.hpp` (cell pair), `Window::max_area`
and the `free_` branches of `Solver` in `src/axis_parallel/divide_conquer.cpp`
(`DcOptions::free_aspect`), and `src/axis_parallel/laminar_pairs.cpp` (step
chords, see below).

## Hardness

With every hole shrunk to a tiny square the problem becomes the largest
empty rectangle among n points: O(n log² n) deterministic (Aggarwal–Suri
1987), O(n 2^{O(log* n)} log n) expected (Chan, SoCG 2021), Ω(n log n).
A deterministic O(n log n) algorithm for polygons with holes would settle
that problem, so this is a practical algorithm, not a new bound. The best
bound for polygons with holes is O(n log² n) (Daniels–Milenkovic–Roth 1997).

## Objective

Bands (vertex-free quadrilaterals between spanning edges `lower`, `upper`
over [a, b]): maximize `(x1 - x0) (min(upper(x0), upper(x1)) -
max(lower(x0), lower(x1)))`. This is one cell of the chord problem below,
with x as the variable.

Chords (c0, c1) of the split line x = m, with λ / ρ the nearest boundary
left / right (piecewise linear on breakpoints Y[0] = c0 < ... < Y[T] = c1,
point values at the breakpoints): a rectangle crossing the line on the
heights (lo, hi) is empty iff its x-range lies in
[sup λ, inf ρ] over the open interval (lo, hi). Maximize
`(hi - lo) (inf ρ - sup λ)`.

## Cell pair (exact)

With lo in cell i and hi in cell j (i < j):

    R = min(ρ_i(lo), N, ρ_j(hi)),   L = max(λ_i(lo), M, λ_j(hi)),

N = min of ρ_i(Y[i+1]), ρ_j(Y[j]), the point values at Y[i+1..j] and the
whole cells i+1..j-1 (M likewise). For i = j: R = min(ρ_i(lo), ρ_i(hi)),
lo <= hi. (At the cell ends the pair formula can only underestimate; the
neighbouring pair has the exact value there.)

The breaklines where two terms of the min or of the max are equal are lines
in the (lo, hi) plane (at most 6), plus the cell boundaries (4 or 5). On
each face of their arrangement the area is a product of two affine forms,
whose Hessian is indefinite (or semidefinite with a whole maximizing line),
so a maximum lies on a line of the arrangement. Along each line, between
crossings, the area is a quadratic: three exact evaluations fit it, the
vertex is evaluated exactly. All candidates are evaluated directly; the
result is certified with exact predicates at the end, as for `ap`.

## Which pairs (records)

For fixed i, the interior constants vR (min over ρ_i(Y[i+1]) and the atoms
up to point j) and vL only change at *records*: an atom (point value or
whole cell) below the running vR or above vL. If no record lies at cell j,
point j, cell j+1 or point j+1, the area of pair (i, j) does not depend on
the cell j part, increases with hi, and its maximum at hi = Y[j+1] equals
the value of pair (i, j+1) at its lower end. So only pairs next to records
and the last pair are solved. Records are reached by jumping along
next-smaller (ρ) / next-larger (λ) pointers, computed per chord in O(T) with
a stack. The walk for i stops when `(c1 - Y[i]) (vR - vL)` cannot beat the
best; the outer loop stops when `(c1 - Y[i]) (max ρ - min λ)` cannot.

A pair is skipped if `(Y[j+1] - Y[i]) (min(N, max ρ_i, max ρ_j) - max(M,
min λ_i, min λ_j))` cannot beat the best.

## Pruning of the D&C (area instead of size)

- Slab: skipped if its width times the y-extent of its edges cannot beat
  the best (the size test of `ap`, width <= best size, is invalid here).
- Band: no profiles are built unless some chord has
  `(c1 - c0) (b - a) > best`.

## Complexity

Profiles: O(k log k) per slab, O(n log² n) in total (as `ap` without size
pruning). Chord search: O(T + number of record steps). On random-like
profiles the records from a start are few (O(log T) expected for random
orders); a monotone profile has Θ(T) records per start, so the worst case is
Θ(T²) per chord.

**Step chords (orthogonal polygons).** When every piece of both profiles is
constant (as in polygons with only horizontal and vertical edges) and the
chord has at least 64 cells, the record walk gets a budget of about
`16 T log₂ T` record steps. If the budget runs out, the chord is finished by
the laminar pairs algorithm (`laminar_pairs.hpp`), starting from the best
area found so far. For step profiles the best crossing rectangle is the best
pair of Cartesian-tree intervals of λ and ρ. Nested pairs take linear time,
and crossing pairs are Problem 2.1 of Chan (SoCG 2021), solved with his
decision algorithm and randomized optimization in O(T 2^{O(log* T)})
expected time. The budget is a ski-rental choice: it is about the cost of
the fallback, so easy chords never pay for it. Results are deterministic
(fixed seed).

For chords with slanted pieces the Θ(T²) worst case remains. Closing it
(monotone matrix search per record case, as in Aggarwal–Suri) would give
O(n log² n) worst case; it is not done.

## Measurements (i5-1135G7, release)

| input | n | free aspect | fixed aspect D&C (one aspect) | best of 16 fixed aspects |
|---|---|---|---|---|
| 669 OSM polygons | 3–12 204 | 0.91 s | 1.06 s | 15.8 s, mean 0.94, worst 0.78 of the optimum |
| hole grid g=100 | 30 004 | 0.06 s | 0.083 s | 0.89 s, 0.39 of the optimum |
| hole grid g=800 | 1 920 004 | 5.4 s | 13.1 s | – |

Chord search at g=800: 7.5 M cells in 3364 chords, 60 M pair visits (8 per
cell), 10 pairs actually solved; 0.94 s of the 5.4 s.

## Validation

- Cell pair against dense sampling (20 000 random pairs, also in the tests).
- Laminar pairs: decision, optimization and the step-chord search against
  brute force (`tests/test_laminar_pairs.cpp`).
- Exact on 300 rectilinear polygons (skylines, boxes with many small holes)
  against brute force over all vertex-coordinate rectangles.
- Random polygons: at least the fixed-aspect optimum at 24 aspects, and equal
  to the fixed-aspect optimum at its own aspect.
- All 669 OSM polygons: at least the fixed-aspect optimum at 64 aspects,
  equal to it at its own aspect (relative 1e-9), all certified.
