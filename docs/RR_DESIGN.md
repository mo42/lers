# Exact `rr`: design

Status: **step 1 implemented** as `RotatedMethod::exact`
(`src/rotated/exact.cpp`, CLI `lers rr -m exact`). It includes:

- branch and bound with a certified bound;
- an evaluation budget, with the certified precision reported;
- threshold evaluations.

Polishing and the second-order bound (section 8) are open. The method
replaces the randomized edge-triple sampling of an earlier version of the library,
which stays available as `RotatedMethod::sampling`.

## 1. Problem

Input: a polygon `P` with holes, `n` edges in total, and an aspect ratio `a`.

> Find the largest rectangle with width / height = `a`, at any rotation, that
> lies in `P`. It is closed, so touching the boundary is allowed.

For a rotation angle `θ`, let `S(θ)` be the size of the largest such
rectangle whose sides are parallel to `u = (cos θ, sin θ)` and
`v = (−sin θ, cos θ)`. Size is the square root of the area, so all sizes
scale together. Then

    OPT = max over θ of S(θ),   θ ∈ [0, π)   (for a = 1: [0, π/2)).

`S(θ)` is exactly the `ap` problem for the polygon rotated by `−θ`, and
`ap` (sweep or D&C) solves that problem **exactly** up to its relative
precision. The design reduces `rr` to a one-dimensional optimization over
`θ`, with a bound that certifies the result.

## 2. Why the sampling `rr` cannot be fixed

The sampling `rr` (`RotatedMethod::sampling`) builds squares touching three
sampled edges in three ways:

- flush with one edge;
- through two vertices and an edge;
- inscribed in the triangle of three lines.

Since the bug fixes all its results are valid, but optimal rectangles of
other kinds are never constructed:

- In a regular hexagon the largest square has its four corners on four
  edges and lies flush with none. `rr` finds 88 % of it, with 300 rounds or
  with 100,000.
- On the 669 OSM polygons (300 rounds) it is below the exact axis-parallel
  optimum, which is just one rotation, on 15 % of the polygons, by up to
  11 %.

More rounds or more construction families would not give a guarantee. The
missing ingredient is a **bound**: evidence that no rotation does better.

## 3. Structure of `S(θ)`

In the frame of angle `θ`, the largest rectangle is held in place by contacts
of two kinds (the same as in `ap`):

- **(A)** a rectangle corner lies on a polygon edge;
- **(B)** a polygon vertex lies on a rectangle side.

For a fixed `θ`, each contact is a linear equation in the centre `c` and the
size `s`. Its coefficients are linear in `cos θ` and `sin θ`:

    (A) n_e · (c + s · k(θ)) = d_e        k(θ) = ±(a/2) u ± (1/2) v
    (B) n(θ) · (p − c) = s · h            n(θ) ∈ {±u, ±v},  h ∈ {a/2, 1/2}

Three contacts `C` determine `(c, s)`. By Cramer's rule, `s_C(θ)` is a ratio
of trigonometric polynomials of degree at most 3. On an interval where the
optimal contact set stays the same, `S = s_C`, so `S` is **piecewise
analytic**. A global maximum is therefore one of two things:

- a **sharp peak**: a breakpoint where the contact set changes. Here a fourth
  contact closes in, as in the hexagon. `S` then rises and falls linearly on
  either side.
- a **smooth peak**: a stationary point of one piece, `s_C'(θ) = 0`, with
  three contacts. Near it `S` falls off only quadratically, or even more
  slowly on plateaus.

Both occur. Sharp peaks are what we measured on OSM data. Smooth or flat
peaks occur in the L-shape, the frame and near-circular polygons.

**The fully combinatorial exact algorithm** enumerates these critical
configurations. Following Chew and Kedem (*A convex polygon among polygonal
obstacles: placement and high-clearance motion*, Computational Geometry 3,
1993), it maintains the Voronoi diagram of the polygon edges under the
rotated-rectangle distance function, kinetically, as `θ` turns. The
critical placements are vertices of that diagram at events and at
stationary points. This is exact and polynomial, but a robust kinetic
segment Voronoi diagram is a project of its own. It is not proposed here,
only kept as the reference point (section 9).

## 4. Algorithm: certified branch and bound over the angle

### 4.1 Rotation lemma

> If a rectangle `R` of size `s` and aspect `a` lies in `P` at angle `θ`,
> then for every `δ` with `|δ| < π/2` the same rectangle, rotated by `δ`
> about its centre and scaled by
>
>     g(δ) = 1 / (cos δ + ρ sin |δ|),   ρ = max(a, 1/a),
>
> lies inside `R`, and therefore in `P`.

*Proof.* A rectangle `w' × h'` rotated by `δ` fits in a rectangle `w × h`
with the same centre if and only if `w' cos δ + h' sin |δ| ≤ w` and
`w' sin |δ| + h' cos δ ≤ h`. With `w' = f w` and `h' = f h`, both conditions
hold for `f ≤ 1 / (cos δ + (h/w) sin |δ|)` and `f ≤ 1 / (cos δ + (w/h) sin |δ|)`.
The smaller of the two bounds is `g(δ)`. ∎

Hence `S(θ + δ) ≥ g(δ) · S(θ)`, and turned around:

    S(θ) ≤ S(m) / g(|θ − m|)    for all θ, m.          (★)

**Upper bound for an interval.** For `I = [m − δ, m + δ]`:
`max over I of S ≤ U(I) = S(m) / g(δ)`. Only one evaluation, at the
midpoint, is needed.

### 4.2 Search

    best = 0
    split [0, period) into N0 intervals; evaluate S at each midpoint
    queue = intervals by U(I), largest first
    while queue not empty and max U > best · (1 + ε):
        pop I = [m − δ, m + δ]
        for the halves I1, I2 (midpoints m ∓ δ/2, radius δ/2):
            evaluate S at the midpoint (exact ap, certified rectangle)
            best = max(best, S)
            push the half with U = S / g(δ/2)
    return the best rectangle and the certified bound max(U), or best if the queue is empty

**Guarantee.**

- The intervals always cover the whole period.
- Every popped interval is replaced by its two halves.
- The search stops only when every remaining interval satisfies
  `U ≤ best · (1 + ε)`.

By (★), therefore, `OPT ≤ best · (1 + ε)`: the returned rectangle is optimal
up to relative precision `ε` in size (`(1 + ε)²` in area). This is the same
standard as `ap`, whose bisection stops at `relative_precision`.

Termination: `g(δ) → 1` as `δ → 0`, so every interval is eventually pruned
or reaches `δ ≈ ε / ρ`. With an evaluation budget the search can stop
earlier; it then reports the **achieved** certified precision
`max U / best − 1` (section 8).

### 4.3 One evaluation

1. Rotate `P` by `−θ`. This is `O(n)` and rounds the coordinates.
2. Run `ap` D&C with aspect `a`. This is exact for the rotated polygon and
   costs `O(n log n · B)`.
3. Rotate the rectangle back by `θ`. Certify it with the exact
   `contains(P, R)`, shrinking it about its centre if it sticks out by
   rounding. This is the `certified()` helper of the fixed `rr`.

Both rotations perturb the polygon by about `u · extent`, where `u` is the
unit roundoff. The upper bound therefore gets a relative slack
`η ≈ 8 u · extent / S(m)`. For OSM polygons this is about `1e-14` to
`1e-12`, below any useful `ε`. The lower bound needs no slack: only
certified rectangles count.

### 4.4 Threshold evaluations

For pruning, a child interval only needs to know whether
`S(m) > best · g(δ) · (1 + ε)`. The D&C already accepts an initial
`best_size` and prunes every chord, band and slab that cannot beat it
(`divide_and_conquer_square`). Passing the threshold turns most evaluations
into quick rejections. When the answer is "no", the bound
`U = threshold / g(δ)` is used instead of the exact `S(m)`, which is still
valid. This needs an internal entry point. The public `ap` API has no threshold
parameter: `divide_and_conquer_square` takes the threshold as its initial
best size.

For a threshold to pay off, the D&C must also skip **slabs narrower than
the threshold**: every square inside a slab is at most as wide as the slab.
That check was missing. With it, the rejecting evaluations become cheap:
exact `rr` on polygon H (2,287 vertices) drops from 1.0 s to 0.27 s. The check also speeds up the
plain `ap` D&C, from 2.9 s to 1.6 s for all 669 polygons, with identical
results.

### 4.5 Polishing (optional)

The D&C knows the contacts of its optimal square: the binding profile pieces
of the window decision. From the three contacts, `s_C(θ)` is known in closed
form (section 3). Within a leaf interval one can then:

- maximize it analytically (stationary point, or the intersection with the
  neighbouring piece);
- evaluate `S` there exactly.

This makes the reported rectangle exact to machine precision whenever the
peak lies in that piece, at the cost of a few evaluations. It does **not**
tighten the certified bound.

### 4.6 Multipolygons, holes, aspect ratio

- **Holes:** handled by `ap`.
- **Multipolygons:** one search per polygon, sharing `best`, so a large
  result in one polygon prunes the others.
- **Aspect ratio:** enters only through `ρ` in `g` and through the period,
  which is `π` for `a ≠ 1` because the rectangle is symmetric under
  rotation by `π` only.

## 5. Complexity

`E` evaluations cost `O(E · n log n · B)`, with `B` the bisection steps of
`ap`. How large `E` gets depends on the peaks that come within `ε` of the
optimum.

- **Sharp peak** (slopes `±L · S` on either side):
  - At refinement level `δ`, an interval survives only if
    `ρ δ ≳ L · dist(m, θ*)`, so `O(ρ / L)` intervals survive per level.
  - That gives `E = O((ρ / L) · log(ρ / ε))` per peak.
- **Smooth peak** (`S ≈ S*(1 − c (θ − θ*)²)`):
  - The survivors at level `δ` lie within `√(ρ δ / c)` of the peak, which
    is `√(ρ / (c δ))` intervals.
  - Summed over the levels down to `ε / ρ`, `E = O(ρ / √(c ε))`.
  - This grows as `ε^-½`.
- **Flat**: `S` almost constant over a long range, e.g. near-circular
  polygons. `E` can approach `O(ρ · period / ε)`.

Plus `N0` initial evaluations, and equal peaks (symmetries) multiply.

The old `rr` costs `O(n³)` for its default of `n²` rounds and has no
guarantee. Branch and bound with `E` in the hundreds is far cheaper for
large `n`: polygon H (2,287 vertices) takes 1.2 s for precision `1e-9`.

## 6. Degeneracies

- **Equal peaks:** the regular-polygon and square symmetries make `S`
  periodic with a shorter period. Each copy is refined. This is correct,
  just a constant factor.
- **Zero-area or failing evaluations** (`ap` returns nothing): `S(m) = 0`,
  so `U = 0` and the interval is pruned. This is correct, because by (★)
  no rectangle exists anywhere in it.
- **`θ` near the period end:** intervals are taken modulo the period; the
  lemma holds across the wrap-around.
- **Huge or tiny coordinates:** `ap` is scale-invariant. The rotation slack
  `η` is relative to the polygon's extent (section 4.3).

## 7. Prototype measurements

The prototype is about 100 lines on the public API:

- `ap` D&C on the polygon rotated by `−θ`;
- the bound (★);
- `N0 = 16` initial intervals;
- no threshold evaluations;
- no polishing;
- a cap of 100,000 evaluations.

"old" is the fixed sampling `rr`, as an area ratio.

**Test shapes, aspect 1.** These are evaluations at three precisions `ε`;
"area" and "old/new" are at `ε = 1e-9`.

| shape | ε = 1e-4 | ε = 1e-6 | ε = 1e-9 | area | old/new |
|---|---:|---:|---:|---|---:|
| square rotated 30° | 34 | 46 | 66 | 100 | 1.000 |
| right triangle | 52 | 80 | 120 | 25 | 1.000 |
| nonagon | 58 | 84 | 146 | 45 | 1.000 |
| hexagon, circumradius 10 | 216 | 362 | 582 | **160.76952** | **0.880** |
| star | 320 | 1,596 | 3,636 | 51.995 | 0.999 |
| L-shape | 632 | 6,504 | **205,238** | 16 | 1.000 |
| frame | 632 | 6,504 | **205,252** | 1600 | 1.000 |
| 64-gon | 3,568 | 8,048 | 14,342 | 200 | 1.000 |

The hexagon value matches the closed form `100 (3 − √3)² = 160.769515`.

**OSM polygons, aspect 1** (old `rr` with 300 rounds):

| polygon | n | ε = 1e-4 | ε = 1e-6 | ε = 1e-9 | time (1e-9) | old/new |
|---|---:|---:|---:|---:|---:|---:|
| A | 15 | 118 | 208 | 354 | 18 ms | 1.000 |
| B | 16 | 98 | 148 | 226 | 16 ms | 0.964 |
| C | 22 | 268 | 382 | 544 | 55 ms | 0.991 |
| D | 27 | 80 | 120 | 176 | 16 ms | 0.974 |
| E | 42 | 148 | 234 | 360 | 71 ms | 0.993 |
| F | 100 | 150 | 398 | 778 | 518 ms | 0.922 |
| G | 457 | 78 | 132 | 210 | 392 ms | 0.949 |
| H | 2287 | 56 | 86 | 130 | 1.19 s | **0.892** |

**Aspect 2, ε = 1e-6:**

- 88–912 evaluations for all shapes except the 64-gon, which needs 67,440
  evaluations and 23 s.
- At aspect 2 the 64-gon is close to a disc, so almost every angle is
  nearly optimal.

**A larger sample: every 7th OSM polygon (95), ε = 1e-9, budget 2,000
evaluations (prototype)**

| | result |
|---|---|
| total | 319 s (prototype, no threshold evaluations); median 572 evaluations |
| budget exhausted | **27 of 95 (28 %)**; certified precision then median 1.0e-5, worst 2.2e-5 |
| sampling `rr` (300 rounds) / exact | median 0.979, worst **0.864**, never above 1 |

**Polygon I** (1,097 vertices) needed more than 100,000 evaluations for
`1e-9`. Around its optimum `S` falls off as
`S / S* − 1 = −0.5 Δθ²` (measured from `Δθ = 1e-6` to `1e-2`): a smooth
peak, exactly the expensive case of section 5.

**Findings**

1. Many real polygons have a **sharp peak**. There `E` grows like
   `log(1/ε)`, and `ε = 1e-9` costs a few hundred `ap` evaluations.
2. **Smooth peaks are common on real data**, not only in synthetic shapes:
   more than a quarter of the sample. With the first-order bound (★), `E`
   grows like `ε^-½`, and a budget of 2,000 certifies about `1e-5` there.
   The results are still valid and close to optimal, but not certified to
   `1e-9`.
3. The sampling `rr` is below the certified optimum on almost every
   polygon, by a median of 2 % and up to 14 %. It never exceeds it, which
   is consistent with the bound.

## 8. Handling smooth and flat peaks

The certified precision has to be decoupled from the cost:

1. **Evaluation budget and reported precision.**
   - `RotatedOptions::max_evaluations` (default e.g. 2,000) next to
     `relative_precision` (default `1e-9`).
   - The result carries the certified upper bound, so callers see the
     achieved precision. For the L-shape this is about `1e-6` within
     6,500 evaluations.
   - OSM polygons reach `1e-9` well within the budget.
2. **Polishing** (4.5): the reported rectangle is exact for its peak even
   when the certificate stops at a coarser precision.
3. **Threshold evaluations** (4.4) make the evaluations themselves cheap.
4. **Second-order bound (research).**
   - Rotating a rectangle by `δ` moves its side midpoints only by
     `O(δ²)` in the normal direction; only the corners move by `O(δ)`.
   - Every rectangle at an angle in `I` contains the *core*
     `K_I = ∩ over |φ| ≤ δ of R_m` rotated by `φ`, an octagon.
   - The largest translate of `K_I` that fits in `P` is an upper bound for
     the whole interval. It is second order when the peak is held by
     vertex-on-side contacts.
   - Computing it needs an `ap`-like solver for octagons, i.e. a D&C with a
     different window problem.
   - Worth it only if budgets turn out to be hit on real data.

Recommendation, revised after the 95-polygon measurement: 1 and 3 are
implemented, 2 is next. Item 4 is **needed** for certifying `1e-9` on
the roughly 28 % of real polygons with smooth peaks, so it is no longer
optional research.

## 9. Interface and implementation plan

Implemented:

- `RotatedMethod { sampling, exact }` in `RotatedOptions`, mirroring
  `AxisParallelMethod`. `exact` is the default; `sampling` stays for
  comparison.
- `RotatedOptions::relative_precision` (default `1e-9`) and
  `max_evaluations` (default 2,000).
- **Result:** the rectangle, plus an optional `RotatedStats*` out-parameter
  in the options with the number of evaluations, the certified precision
  and whether the budget was exhausted. The function signature is
  unchanged.
- **Internal:** a D&C entry point with an initial threshold (4.4).

Not implemented:

- a D&C entry point that reports the contacts of the optimum (4.5);
- an observer with the events `interval(m, δ, S, U)`, `prune` and
  `new_best`;
- **trace viewer:** plot `S(θ)` samples and the bound envelope `U`, the
  current interval, and the rectangle on the polygon, with a sweep or D&C
  trace of a single evaluation opened from the plot.

## 10. Validation plan

- **Closed forms:**
  - square in a regular hexagon: side `(3 − √3) ×` hexagon side;
  - square in an equilateral triangle of side `t`: `t √3 / (2 + √3)`;
  - rotated squares and rectangles: the rectangle itself.
- **Bounds:**
  - `rr ≥ ap · (1 − ε)` on every polygon, since `θ = 0` is one rotation;
  - `rr ≥ old rr · (1 − ε)` on every polygon. A violation would disprove
    the bound.
- **Exactness:** every result certified with `contains`, on all 669 OSM
  polygons, at aspect 1 and at least one other ratio; also with
  AddressSanitizer.
- **Cost:** evaluations, budget hits and running time per polygon size. The
  estimate for all 669 polygons at aspect 1, from the prototype's
  evaluation counts and the 3 s D&C total, is about 10 minutes, less with
  threshold evaluations.

## 11. Relation to the state of the art

| problem | best known bound |
|---|---|
| largest axis-parallel rectangle, any aspect, polygon with holes | `O(n log² n)`, lower bound `Ω(n log n)` (Daniels, Milenkovic, Roth 1997) |
| largest axis-parallel rectangle of fixed aspect (our `ap`) | `O(n log n)` via the L∞ Voronoi diagram; our D&C: `O(n log n)` as well (DC_DESIGN.md §10) |
| **largest similar copy of a convex k-gon among n edges, any rotation** (our `rr`: k = 4) | Chew and Kedem 1993: `O(k⁴ n λ₄(kn) log n)`, near-quadratic in `n`; a later paper (arXiv 2012.06978) claims `O(k² n² λ₄(k) log n)`, i.e. `O(n² log n)` for fixed `k` |
| max-area rectangle, any rotation **and any aspect**, polygon with holes | `O(n³ log n)` (arXiv 1910.08686) |

These bounds come from abstracts; check the theorem statements before
citing them.

**Can this approach beat it?**

- **Exact, worst case: no.**
  - The near-quadratic algorithms enumerate every combinatorial change of a
    rotating Voronoi diagram, and the number of such changes can be about
    quadratic.
  - The branch and bound is not exact in that sense: it certifies a
    precision `ε`.
  - A subquadratic exact algorithm would be a new research result. Nothing
    here points to one.
- **Certified (1 − ε)-approximation: yes, it is asymptotically better in
  `n`.**
  - Even the plain angle grid with the lemma (4.1) gives a deterministic
    `(1 − ε)` approximation with `O(ρ / ε)` evaluations, i.e.
    `O(n log n / ε)` total.
  - The branch and bound is adaptive: about `O(n log n · log(1/ε))` at
    sharp peaks, and `O(n log n / √ε)` at smooth peaks.
  - All of these are near-linear in `n` for fixed `ε`, against about `n²`
    for exact.
  - With the second-order bound (8.4), smooth peaks would also approach
    `O(n log n · log(1/ε))`.
  - Such grid approximations are a standard technique. Whether a
    near-linear `(1 − ε)` bound for this exact problem (polygons with
    holes, fixed aspect) is already published needs a literature check
    before claiming novelty.
- **In practice, yes, already.** On OSM-sized inputs the branch and bound
  evaluates `ap` a few hundred times. At `n` in the thousands that is
  well below the about `n²` events of the exact algorithms, and it is far
  simpler to make robust.

## 12. Open items

1. ~~Implement 4.2–4.4 with a budget and reported precision.~~ Done
   (`RotatedMethod::exact`). All 669 OSM polygons, budget 2,000:
   - all valid, 0 bound violations;
   - 520 s in total, median 448 evaluations;
   - `1e-9` certified on 530, budget exhausted on 139 (worst 4.6e-5);
   - sampling / exact area: median 0.977, minimum 0.840.
2. Polishing (4.5) via D&C contact reporting.
3. Second-order bound (8.4): needed for the smooth peaks of about 28 % of
   real polygons.
4. Measure at aspect ratios 2 and 5.
5. Kinetic Voronoi diagram (Chew–Kedem) as a fully combinatorial algorithm:
   out of scope unless certified precision must be reached in bounded
   time on flat inputs.
