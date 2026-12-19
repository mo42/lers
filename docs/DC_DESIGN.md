# Divide and conquer for `ap`: design and complexity

Status: **implemented** as `AxisParallelMethod::divide_and_conquer`
(`src/axis_parallel/divide_conquer.cpp`, CLI `lers ap -m dc`). It agrees
with the sweep on all test and OSM inputs and scales like `n log n`
([Validation](#7-validation)).

## 1. Problem

Input: a polygon `P` with holes, `n` edges in total, and an aspect ratio. As
in the sweep implementation, `y` is multiplied by the aspect ratio, so the
task becomes:

> find the largest `s` such that some axis-parallel square `[l, l+s] x [y0, y0+s]`
> lies in `P` (closed: touching the boundary is allowed).

Equivalently, `s* / 2` is the maximum over interior points of the L∞
distance to the boundary. Rings are oriented so the interior is to the left
of every edge (outer counterclockwise, holes clockwise).

## 2. Why the earlier D&C was not enough

The `les` routine of an earlier version solved a different problem: the *largest empty square among
the vertices* inside a bounding box, splitting at the median `x` and merging
across the split line with orthogonal "staircases". This leaves three
structural gaps, each of which needed a fix-up loop (`adapt`, "centre
outside, retry"):

| gap | consequence | fix in this design |
|-----|-------------|--------------------|
| edges are not obstacles, only vertices | squares crossed by edges | obstacles are edges clipped to slabs; spanning edges form *bands* |
| no inside/outside | squares in holes or outside `P` | bands and chords know which side is the interior |
| merge only examined staircase corners | optimum missed (≈ 6 % of random inputs) | merge reduced exactly to a 1D window problem on two profiles |

The skeleton survives: median-`x` slabs, recursion, a merge across the split
line using left/right "staircases" (here: profiles).

## 3. Algorithm

### 3.1 Subproblem

`solve(Σ, E, V)` for a vertical slab `Σ = [a, b] x R` (initially `a = -∞`,
`b = +∞`):

- `E`: the edges meeting the open slab, each with two flag bits
  (`dead_above`, `dead_below`, see 3.3);
- `V`: the vertices strictly inside (`a < x < b`).

It returns (contributes to a global maximum) the largest square contained in
`P ∩ Σ` and in the *live* part of the slab.

### 3.2 Spanning edges and bands

An edge is **spanning** if its `x` range covers `[a, b]`. Spanning edges have
no endpoint inside the slab and do not cross each other, so they are totally
ordered from bottom to top and cut the slab into **bands** `B_0, …, B_K`.

Every square in `P ∩ Σ` lies in exactly one band: its open interior is
connected and meets no edge.

Each inside vertex is assigned to its band by binary search over the
spanning edges, using exact orientation tests. Each non-spanning edge has an
inside endpoint and therefore lies in that endpoint's band.

### 3.3 Vertex-free bands and pruning

A band without inside vertices is bounded by two spanning edges and the slab
walls, with nothing in between: a convex quadrilateral that is entirely
inside or entirely outside `P`. It is inside iff its lower edge has the
interior above it, i.e. the edge points in `+x` direction. Its largest square
is solved directly (3.6), and the band is then **dropped**: its interior
edges (none) and every spanning edge not adjacent to a band with vertices
are removed from `E` for the children.

**Dead sides.** Dropping can merge several vertex-free bands into one region
for a child (example: an inside band above an outside band, both
vertex-free; the edge between them is dropped). A child would then see a
single "ghost" band whose lower edge has the interior above, and solve a
quadrilateral that crosses the dropped edge. So every kept spanning edge
records which of its sides faces a dropped band. A child skips any band
whose lower edge is `dead_above` or whose upper edge is `dead_below`. The
prototype reproduces this failure without the flags (§7).

### 3.4 Split and recursion

- Let `m` be the median `x` of `V`.
- The children are `[a, m]` and `[m, b]`, with the inside vertices
  `x < m` and `x > m`; vertices on `x = m` are on a wall for both.
- Each child gets the kept edges meeting its open slab, with their flags.

The recursion ends when `V` is empty; the slab then consists of vertex-free
bands only. Both children have fewer than `|V|` vertices (the median vertex
goes to neither), so there are at most `⌊log₂ n⌋ + 1` levels.

### 3.5 Merge: squares crossing `x = m`

A square with `l < m < l + s` is handled per band `B` that has vertices.

**Chords.** The line `x = m` meets `int P ∩ B` in open intervals, the
*chords*. They are delimited by:

- the crossings of `B`'s edges with the line;
- vertices on the line;
- vertical edges on the line.

Each interval between consecutive events is either a chord or outside.

**Profiles.** For `y` in a chord:

```
λ(y) = sup { x ∈ [a, m) : (x, y) ∈ ∂P }   (a if there is none)
ρ(y) = inf { x ∈ (m, b] : (x, y) ∈ ∂P }   (b if there is none)
```

These are the nearest boundary points to the left and right of the line, or
the walls. They are the segment version of those staircases.

**Lemma (crossing squares).** A square `[l, l+s] x [y0, y0+s]` with
`l < m < l+s` lies in `P ∩ Σ` iff `(y0, y0+s)` lies within one chord and

```
sup_{(y0, y0+s)} λ  ≤  l    and    l + s  ≤  inf_{(y0, y0+s)} ρ .
```

Hence such a square of side `s` exists iff for some window within a chord

```
W(y0, s) = inf_{(y0,y0+s)} ρ − sup_{(y0,y0+s)} λ  ≥  s.          (*)
```

*Proof.*

- The open square meets `x = m` in `{m} x (y0, y0+s)`, which must avoid
  `∂P`. Being connected, the open square is then inside `P` iff that
  segment is, i.e. iff the window is in a chord and no edge meets the open
  square.
- An edge point with `y` in the window and `l < x < m` exists iff
  `λ(y) > l` for some `y` in the window: `λ(y)` is the largest such `x`.
  The right side is symmetric with `ρ`.
- The walls are included through the clamping at `a` and `b`.
- Given (*), choose `l = max(sup λ, m − s)`. Then `l ≤ m` (because `λ < m`
  on a chord) and `l + s ≤ inf ρ` (because both `sup λ + s ≤ inf ρ` and
  `m ≤ inf ρ`), so the square is valid and crosses the line. ∎

`W` is monotone in `s` (a feasible window of size `s` contains one of every
smaller size), so the largest `s` per chord can be found by a decision
procedure plus search (3.7).

**Profile semantics.**

- `λ` is piecewise linear. It can only switch edges at `y` values of
  clipped edge endpoints, because the edges don't cross.
- It can jump at those `y` values. Horizontal edges contribute *point
  values* at a single `y`; these matter because the window is open but can
  contain that `y`.
- The implementation stores pieces on open intervals plus point values at
  breakpoints, and evaluates sup/inf over open windows accordingly.

### 3.6 Vertex-free band (quadrilateral)

Let the lower and upper edges be lines `y = f(x)` and `y = g(x)` over
`[a, b]`. A square `[l, l+s] x [y, y+s]` fits iff

```
max(f(l), f(l+s)) ≤ y   and   y + s ≤ min(g(l), g(l+s)).
```

Since `f(l+s) = f(l) + k_f s`, the slack `h(l) = min(g(l), g(l+s)) −
max(f(l), f(l+s))` is *linear* in `l`. So for each `s` it suffices to check
`l ∈ {a, b − s}`. The library searches `s` numerically (bisection); a
closed form exists (two linear inequalities in `s` per choice of `l`).

### 3.7 Solving the window problem (*)

Decision for fixed `s`, chord `[c0, c1]`, profiles with `k` breakpoints:

1. **Critical values.** The window `(y0, y0+s)` changes combinatorially
   only when `y0` or `y0+s` passes a breakpoint, i.e. at
   `y0 ∈ {yᵢ} ∪ {yᵢ − s}`. Both lists are sorted, so merging them takes
   `O(k)`.
2. **Formula between critical values.** There,
   ```
   sup λ = max(Cλ, f₁(y0), f₂(y0 + s)),
   inf ρ = min(Cρ, g₁(y0), g₂(y0 + s)).
   ```
   `f₁, f₂` (`g₁, g₂`) are the pieces containing the window ends, and `Cλ`
   (`Cρ`) are constants: the values of fully covered pieces and point values
   inside the window.
3. **Maximization per interval.** `W` is concave on each interval (concave
   minus convex). Its maximum is at an interval end or at one of at most 6
   pairwise intersections of the participating lines: `O(1)`.
4. **Constants.** As `y0` increases, breakpoints enter the window on the
   right and leave on the left. A monotone deque maintains `Cλ` and `Cρ` in
   amortized `O(1)` (sliding-window maximum).

So one decision costs `O(k)`; this is what the library implements.

**Robustness: count events instead of comparing positions.** Which pieces
the window touches between two critical positions must not be decided by
evaluating at a rounded midpoint. Two critical positions can be `1e-16`
apart, for example a piece clipped next to a vertex just beside the split
line. The midpoint then rounds onto an end and the window "skips" a piece.

The library therefore walks the merged event list and derives the pieces
from the number of start and end events passed. Since `Y[q] − s ≤ Y[q]`,
`i ≤ j` holds by construction. Values at the ends of a stretch are one-sided
limits, which contain at least what the window at that position contains, so
the decision is conservative.

The first implementation had this bug: it never produced invalid squares
(every candidate is certified), but it missed optima. The star test
(4.16 vs 7.20) and the random aspect-ratio comparison found it.

**Size search.**

- Start at the current global best (pruning, as in the sweep). The first
  decision at `best·(1+ε)` rejects most chords in a single `O(k)` call.
- Otherwise bisect to the relative precision `ε`: `B = O(log(1/ε))` decisions
  (about 40 for 1e-12).
- Bisection is now only the fallback (`DcOptions::exact_size = false`):
  the default finds the exact size per chord with a two-pointer walk in
  `O(T)` (§10).

### 3.8 Result

The answer is the maximum over all quadrilateral bands and all crossing
squares found anywhere in the recursion. The square itself is recorded with
its maximum. As in the sweep, it is mapped back (un-stretched) and certified
with the exact `contains`, shrinking about the centre on a rounding-level
violation.

## 4. Correctness

Let `OPT(Σ)` be the largest square in `P ∩ Σ` within the live bands.

1. **Bands.** Every square in `P ∩ Σ` lies in one band (3.2).
2. **Vertex-free bands** are solved exactly (3.6). Live squares in bands
   with vertices lie in a region whose edges are all kept: dropped edges
   bound only vertex-free bands. Dead-side flags keep previously solved
   regions out of the children (3.3).
3. **Decomposition.** A square in a band with vertices either has
   `l + s ≤ m` (it is in the left child's subproblem), `l ≥ m` (right), or
   `l < m < l + s` (merge).
4. **Merge** is exact by the crossing lemma (3.5).
5. By induction over the recursion, the global maximum equals `OPT` of the
   root slab, which is the largest square in `P`.

Every value contributing to the maximum is a square inside `P`, so no
fix-up loop is needed.

## 5. Complexity

**Lemma (size per level).** A slab keeps at most `4 |V_Σ|` edges.

*Proof.* Non-spanning edges have an endpoint in `V_Σ`, and each vertex is an
endpoint of two edges: `≤ 2 |V_Σ|`. At most `|V_Σ|` bands contain vertices,
each bounded by two spanning edges: `≤ 2 |V_Σ|`. ∎

Each child's edge set is a subset of its parent's kept edges, and each vertex
is inside at most one slab per level. Hence

```
Σ_{slabs at level ℓ+1} |E|  ≤  2 · Σ_{slabs at level ℓ} 4 |V_Σ|  ≤  8 n,
```

and with `O(log n)` levels the total size of all subproblems is
`O(n log n)`. Measured on the 200 smallest OSM polygons: the largest
per-level total was **2.65 n**.

Without the pruning this fails: `Θ(n)` long edges stacked over many narrow
slabs give `Θ(n²)`. Pruning is required for the bound, not an optimization.

**Work per slab** (`k = |E|`):

| step | simple | with more care |
|------|--------|----------------|
| order spanning edges | `O(k log k)` sort | `O(k)`: filter a global rank order (§9.2) |
| assign vertices to bands | `O(|V| log k)` | `O(k)`: one scan in rank order (§9.2) |
| events and chords on `x = m` | `O(k log k)` | `O(k)` from the band's rank order (§9.2) |
| profiles λ, ρ | `O(k log k)` (sweep) | `O(k α(k))`: paint in the second rank order (§9.3) |
| window problem | `O(k · B)` | `O(k)` if pruned at the first decision |

The profiles have `O(k)` pieces: the visible parts of non-crossing segments
from a line form a Davenport–Schinzel sequence of order 2 (`≤ 2k − 1`
pieces).

**Total.**

- Simple version: `O(n log² n + n log n · B)`.
- With inherited orders (§9, implemented as the ordered variant):
  `O(n log n · B)` (up to `α(n)`), and `O(n log n)` for merges that are
  rejected by the first decision, which is the common case thanks to
  pruning.
- Exact `O(n log n)` without the `B` factor: §10 (two pointers over the
  window's cells, `O(T)` per chord), together with the ordered variant of
  §9.

**Comparison with the current sweep.** The sweep has `O(n)` families, each
with up to `B` probes of `O(k log k)`, with `k` up to `n`. That gives
`O(n² log n · B)` worst case and `~n^1.7` measured on OSM. The D&C removes
the dependence of probe cost on global structure: every edge takes part in
`O(log n)` subproblems, not in `Θ(n)` probes.

## 6. Degeneracies

The prototype handles all of these, and they are covered by the integer
"skyline" tests:

- **Split line through vertices.** `m` is a vertex `x` by construction.
  Vertices on `x = m` become wall vertices for both children and events on
  the line (they split chords).
- **Vertical edges on `x = m`.** Both endpoints are events; the interval
  between them is boundary, not a chord. They never meet an open child slab.
- **Horizontal edges.** They show up as point values in the profiles (3.5).
- **Spanning edges meeting at a wall vertex.** The band between them is a
  triangle; the quadrilateral solver handles it.
- **Infinite walls.** The outermost slabs (`a = -∞` or `b = +∞`) have no
  spanning edges. Chords are bounded because `P` is bounded.

To be done for production:

- Order spanning edges with an exact comparison (two orientation tests)
  instead of comparing rounded `y` at the slab midpoint.
- Compute chord events with exact predicates.
- Decide how inputs with a vertex lying on a non-adjacent edge (touching
  rings) are treated; OSM data contains some.

## 7. Validation

### Library implementation

Results are compared with the sweep (tolerance 1e-9 relative) and checked
with the exact `contains`.

| test | result |
|------|--------|
| unit tests, both methods (`[ap]`: square, aspect ratios, L-shape, frame, reflex-pinned square, nonagon, star, hexagon, 60 random polygons vs. a grid reference) | pass |
| `[dc]`: ghost-band polygon, 300 integer skylines, 300 random polygons with random aspect ratios in [0.2, 5] | pass |
| all 669 OSM polygons (`lers_validate --no-rr --no-exact data/geojson/*.geojson`) | 669 valid each, **0 mismatches** |
| AddressSanitizer + UBSan (clang): unit tests, every 7th OSM polygon | clean |

Running time (release build, same machine, all 669 polygons: sweep
32.2 s, D&C 3.0 s):

| n (vertices) | polygons | sweep | D&C | speedup | D&C time / (n log₂ n) |
|---|---|---|---|---|---|
| 100–300 | 97 | 2.2 ms | 1.1 ms | 2.0× | 706 ns |
| 300–1000 | 262 | 23.8 ms | 3.4 ms | 6.8× | 601 ns |
| 1000–3000 | 154 | 76.8 ms | 9.4 ms | 8.5× | 560 ns |
| 3000–12204 | 13 | 1071 ms | 40.6 ms | 27× | 487 ns |

Fitted exponents: sweep `~ n^1.72`, D&C `~ n^1.06`. The constant time per
`n log n` is consistent with the analysis.

### Prototype (before the implementation)

The prototype (about 500 lines, kept outside the repository) implemented
the structure exactly as above, with naive quadratic profile and window
subroutines.

| test | result |
|------|--------|
| 1000 random star polygons (half with a hole) | 0 mismatches |
| 1000 integer "skyline" polygons (many equal `x`, vertical edges on split lines, half with holes) | 0 mismatches |
| ghost-band construction (two vertex-free bands, wide slabs) | **found a bug**: without dead-side flags the D&C reported 31 vs. optimum 30.476 (an invalid square); with flags: match |
| 200 smallest OSM polygons | 0 mismatches *(run before the dead-side fix; the fix only removes squares)* |
| all 669 OSM polygons, with the fix | not completed (the naive merge is too slow for the large polygons); superseded by the library run above |

**Mutation checks** show that the comparison has teeth:

| disabled part | mismatches on the 2000 random polygons |
|---------------|------------------------------------------|
| merge step | 1974 |
| quadrilateral bands | 3 |
| search between critical window positions | 282 |

The ghost-band bug was found by reasoning, not by the random tests. The
production test suite should include that construction explicitly, plus a
generator targeting stacked vertex-free bands.

## 8. Open items

1. ~~Implement the `O(k)` window decision (3.7).~~ Done.
2. ~~Inherit the orders and build profiles without sorting.~~ Done as a
   prototype (§9): `O(n log n · B)`, identical results, no faster in
   practice, so the default stays the sorting variant
   (`O(n log² n + n log n · B)`; measured `~ n^1.06` on OSM).
3. ~~Exact size search per chord to drop the `B` factor.~~ Done (§10):
   the two-pointer walk is exact, `O(T)` per chord, and the default. Cell
   steps (§9.7) were an intermediate step.
4. Use exact predicates for ordering and events (§6).
5. ~~Trace slabs, bands, split lines and chords for the viewer.~~ Done:
   `lers ap input.geojson -m dc -t trace.json`; the viewer compares two
   traces side by side.
6. Relation to the L∞ Voronoi diagram: the merge computes, per chord, the
   part of the medial axis crossing `x = m`. A proof that the recursion
   equals Lee-style D&C for segment Voronoi diagrams is not needed for
   correctness, but could give an exact `O(n log n)` bound.

## 9. Toward `O(n log n)`: inherited orders (prototype)

Status: steps 1 and 2 implemented as `DcOptions::ordered` (internal, off by
default) and validated. Step 3 is open.

### 9.1 Where the extra factors come from

Children cannot simply get "the segments strictly left / right of the split
line": a segment crossing `x = m` still bounds squares in both halves. The
D&C already keeps those segments without losing the size bound: a
crossing segment either spans the child (then it is a band boundary, kept
only next to bands with vertices) or has an endpoint in it (charged to that
vertex). Hence `≤ 4|V_Σ|` edges per slab and `O(n)` per level (§5). The
duplication of overlapping segments is not the problem.

The log factors come from per-slab work that is not linear:

| step | sorting variant | cost |
|---|---|---|
| spanning edges by y | sort | `O(k log k)` |
| vertices to bands | binary search per vertex | `O(|V| log k)` |
| split-line events and crossings | two sorts | `O(k log k)` |
| profiles λ, ρ | y-sweep with a balanced tree | `O(k log k)` |
| window breakpoints | sort, binary searches | `O(T log T)` per chord |
| size of the square | bisection | `× B` decisions |

### 9.2 Step 1: two global ranks instead of per-slab sorts

**Lemma (rank).** Non-crossing segments admit a total order `<_y` such that
`s <_y t` whenever `s` lies below `t` at some common `x`. Likewise `<_x`
for "left of" at a common `y`.

*Computation.* A sweep over `x` with a balanced tree records every pair of
segments that becomes adjacent in the tree (on insertion and deletion). Two
segments that overlap in `x` are joined at any common `x` by a chain of
adjacent ones, and every adjacency was recorded when it arose, so the
recorded pairs generate the relation. A topological sort gives the ranks.
`O(n log n)` once. Insertions at an `x` come before deletions there, so
segments that only meet at one `x` (an edge ending on the split line and
one starting there) are related as well. `<_x` is the same sweep with `x`
and `y` exchanged.

*Use.* The root gets its edges sorted by both ranks and its vertices sorted
by `y`. Every list is passed to the children by **filtering**, which keeps
the order. In a slab:

- **Spanning edges** come out in `y` order. They overlap each other on the
  whole slab, so `<_y` is their `y` order.
- **Bands:** an inner edge lies between the spanning edges of lower and
  higher rank. It overlaps every spanning edge on an interval inside the
  slab, so the rank decides. A single scan assigns all bands.
- **Vertices:** a vertex strictly inside lies in the band of its outgoing
  edge, so no search is needed.
- **Events on `x = m`:** edges meeting the line are pairwise related at
  `m`, so the band's list in rank order gives the events and crossings
  sorted.
- **Median:** `nth_element` on a copy of the `x` values, so the vertices
  keep their `y` order.

### 9.3 Step 2: profiles by painting

The left profile of a band seen from `x = m` is the nearest boundary piece
at each height. The prototype builds it without a sweep:

1. **Breakpoints** are the piece ends, which come in three lists that are
   already sorted:
   - ends on the wall `x = a`: edges crossing it, in `<_y` order;
   - ends on the line `x = m`: edges crossing it, in `<_y` order;
   - vertices strictly inside: the band's vertices, in `y` order.

   A 3-way merge gives all breakpoints in `O(k)`.
2. **Painting:** pieces are taken nearest first by `<_x` (largest `x`
   first for λ, smallest first for ρ). Each piece covers the intervals of
   its `y` range that are not yet covered, found with a union-find "next
   uncovered interval" pointer. `O(k α(k))`.
3. **Point values** (horizontal edges and piece ends) are maxima over the
   pieces touching a breakpoint, as in the sweep.

*Correctness.* At height `y`, the pieces whose `y` range contains `y` all
meet the horizontal line through `y`. So they are pairwise related by
`<_x`, and the first one painted is the nearest. Clipping to the half slab
keeps the relation.

An alternative was to merge the children's profiles bottom-up. That needs
post-order recursion and profiles for pruned slabs; painting is simpler
and stays top-down.

The **window** of a chord now merges the two profiles' breakpoints and
walks them with pointers that start at the chord. The sorting variant uses
this too, and its results are unchanged. Before, `slice` scanned from index
0 for every chord, which cost `O(|ys|)` per chord.

### 9.4 Complexity

- Global ranks: `O(n log n)`, once.
- Per slab: `O(k α(k))` for bands, events and profiles, plus `O(k)` per
  window decision.
- Over `O(log n)` levels of `O(n)` edges:

  ```
  O(n log n · α(n) + n log n · B)
  ```

  Without the bisection this is `O(n log n · α(n))`. Replacing the
  union-find by a linear interval-union structure (Gabow–Tarjan; the
  intervals are known in advance) would give `O(n log n)`.

**The bisection factor `B` was the only remaining obstacle (step 3).**
It is removed by the exact walk of §10.

### 9.5 Validation

Checked mode (`DcOptions::check`) compares every band, chord list and
profile with the sorting variant:

| input | result | bands / chords / profiles | fallbacks | rank cycles |
|---|---|---|---|---|
| 669 OSM polygons (12,229 slabs, 3,422 profiles) | identical | 0 / 0 / 0 mismatches | 0 | 0 |
| jittered tiny holes, `n` = 2.7k to 1.9M | identical | 0 mismatches (checked up to 30k) | 0 | 0 |
| unit test: 200 skylines (degenerate, integer), 200 random polygons with random aspect, two hole grids | bitwise identical squares | 0 | 0 | 0 |

The first version counted the band's spanning boundaries as crossings, so
the chord parity flipped and the variant searched inside holes. The OSM set
did not show this (its affected chords never held the optimum), but the
hole grids did from `n` = 30k on. The chord check and the unit test now
catch it.

### 9.6 Measurements (release build, aspect 1, precision 1e-9)

| input | n | sorting | ordered | of which ranks |
|---|---|---|---|---|
| 669 OSM polygons | ≤ 12,204 | 1.32–1.42 s | 1.67–1.77 s | — |
| jittered holes | 30,004 | 0.169 s | 0.138 s | 0.020 s |
| | 120,004 | 0.559 s | 0.572 s | 0.103 s |
| | 480,004 | 2.15 s | 2.26 s | 0.50 s |
| | 1,920,004 | 13.9 s | 14.1 s | 2.3 s |

Profile at `n` = 480k (gprof, both variants together):

| function | share |
|---|---|
| window decisions | 42% |
| sweep profiles, with their sorts | ~13% |
| painted profiles | ~6% |
| global ranks | ~11% |

There are about 7 decisions per merge, on chords with up to `~n`
breakpoints at the top levels. Coarser precision helps little: 2.16 s at
1e-9, 1.85 s at 1e-3 and 1.58 s at 1e-1. Most of the cost is the first
decision or two per chord, not the tail of the bisection.

**Conclusions:**

- **Steps 1 and 2 remove the sorting log factor in theory, but not in
  practice.** Painting halves the profile cost, and the two rank sweeps
  cost about as much again. The ordered variant stays off by default.
- **The window decisions dominate.** The decision is `O(T)`, but the top
  chords span almost the whole polygon. Step 3 (fewer decisions per chord)
  is what matters, in theory and in practice.
- **Width pruning bounds the slab count by about `(W / s*)` per level.** On
  the hole grids there are 535 slabs for 1.9M vertices, at depth
  `≈ log₂(W / s*)`. Nearly all work is in the few top merges.
- **Open:** from 480k to 1.9M vertices (×4) the time grows ×6.5 in both
  variants. That is more than `n log n`; it could be cache effects or more
  decisions per chord. To investigate.

### 9.7 Step 3: cell steps (implemented, no speedup)

Status: implemented as `DcOptions::cell_step` (internal, off by default),
validated, and measured. It is exact and saves decisions, but it does not
make the D&C faster.

**Method.** The decision at `s` stops at the first window whose width is at
least `s`. That window lies in a cell `(i, j)`: its start is in piece `i`
of the merged profiles and its end in piece `j`. Inside the cell every
bound is affine in the window position and size `(y0, s)`:

```
rho_term(y0, s) - lambda_term(y0, s) >= s      (≤ 9 term pairs)
Y[i] <= y0 <= Y[i+1],   Y[j] <= y0 + s <= Y[j+1]
```

Pieces strictly between `i` and `j` are covered completely, so they only
contribute constants (the deque extremes the decision already maintains).
The largest `s` in the cell is a 2-variable LP with at most 13
constraints, solved by enumerating vertices. Cells too short to win
(`Y[j+1] − Y[i] ≤ best`) are skipped.

The search keeps a bracket `[s_cell, H]` and alternates two tests:

- a **finishing test** at `s_cell (1 + p)`: if it fails, `s_cell` is
  within the precision of the chord's optimum, and the search ends;
- a **bisection test** at the midpoint: it halves the bracket, which
  guards progress when the optimum lies in another cell.

The certificate is the same as for bisection: a failed decision just above
the result. So the threshold guarantee and the raw size used by `rr` stay
valid. Squares are certified by `offer()` as before.

**Validation.**
- 669 OSM polygons: valid, results within 9.6e-10 relative of bisection
  (cell steps are slightly larger, since bisection stops below the
  optimum).
- Hole grids: within 2.8e-10.
- Unit test on 400 skylines and random polygons: valid, within 3e-9 of
  bisection, and fewer decisions in total.

**Two bugs found while building it:**
- A failed finishing test has to end the search explicitly. Relying on
  `H − s ≤ p·H` alone left a rounding case that looped forever.
- A first version stepped only from cell to cell. A cell's optimum is
  usually capped by the cell's own bounds, so it advanced one breakpoint
  per scan. That is why the bisection guard is needed.

**Measurements** (release build, precision 1e-9):

| input | method | time | decisions | rejected at the threshold | LPs |
|---|---|---|---|---|---|
| 669 OSM | bisection | 1.33 s | 32,443 | 862 | — |
| | cell steps | 1.39 s | 13,977 | 862 | 8,270 |
| holes, n = 480k | bisection | 2.18 s | 2,025 | 1,804 | — |
| | cell steps | 2.05 s | 1,893 | 1,804 | 44 |

Variants tried and measured:

| variant | OSM time | decisions | LPs |
|---|---|---|---|
| collecting scan: no early exit, LP in every cell feasible at `s` | 1.45 s | 9,731 | 37,000 |
| finishing test only when the LP optimum is interior to its cell | 1.40 s | 14,244 | 8,752 |

**Why it is no faster.**
- **Decisions per search drop, but the removed ones were cheap.** On OSM
  there are 1,062 improving searches. Each takes about 30 decisions with
  bisection and about 12 with cell steps. But a successful decision exits
  at the first fitting window, often early, while a failing one scans the
  whole chord. Cell steps remove mostly the cheap successes.
- **What remains is the floor.** Every chord needs one full scan to be
  rejected at the threshold (862 on OSM, 1,804 of 1,893 on the hole
  grid), and every improving search needs one failing scan to certify
  its result. That is `O(T)` per merge, `O(n log n)` in total, and no
  size search can avoid it.
- **In theory the worst case is still `~2B` scans.** The bisection guard
  gives up to two scans per halving. A provably `B`-free search needs
  either a cell walk with `O(1)` amortised constant updates (moving `j`
  up is `O(1)`; moving `i` up needs range maxima), or a selection over
  the critical values `Y[q] − Y[p]` that is linear per chord. The
  two-pointer walk of §10 settles this.

**Conclusion.** With the bisection precision at 1e-9, the D&C already
runs close to its `O(n log n)` floor of one or two full scans per merge.
The remaining gains are constant factors in the scan and in building the
profiles. The open problem is the `O(n log n)` *bound* without `B`, not
speed.

## 10. The window problem in `O(T)`: an `O(n log n)` algorithm

Status: implemented as `DcOptions::exact_size` (default), validated. With
the ordered variant (§9) the whole algorithm is `O(n log n)` up to the
union-find of the painting, which a static union-find (Gabow–Tarjan)
removes.

### 10.1 The two-pointer structure

Window problem on a chord `[c0, c1]` (§3.5): find the largest `s` with a
window `[y0, y0 + s]` such that `inf ρ − sup λ ≥ s` over the window. With
`t = y0 + s` the window's top, call `[y0, t]` *fitting* if
`inf ρ − sup λ ≥ t − y0` over it.

**Lemma W1 (sub-windows).** Every sub-window of a fitting window fits.

*Proof.* A sub-window is no taller, and its `inf ρ` is no smaller and its
`sup λ` no larger (the infimum and supremum are over fewer heights). The
ends of a window are excluded from the point values (§3.7), and the
interior of a sub-window lies in the interior of the window. ∎

**Lemma W2 (monotone bottoms).** For each top `t`, the fitting bottoms
form an interval `[b(t), t]` (the window `[t, t]` always fits inside the
chord), and `b` is non-decreasing.

*Proof.* Interval: if `[y0, t]` fits and `y0 < y0′ ≤ t`, then `[y0′, t]`
is a sub-window. Monotone: if `t′ < t`, then `[b(t), t′]` is a sub-window
of `[b(t), t]`, so `b(t′) ≤ b(t)`. ∎

The answer is `s* = max_t (t − b(t))`.

### 10.2 The staircase of cells

Breakpoints `Y[0] = c0 < … < Y[T] = c1` (both profiles merged). Cell
`(i, j)`, with `i ≤ j`, is the set of windows whose bottom lies in
`[Y[i], Y[i+1]]` and whose top lies in `[Y[j], Y[j+1]]`.

**Fitting inside a cell is a convex polygon.** Inside the cell every bound
is affine in `(y0, s)`:
- `sup λ` is the maximum of three terms: `λ_i(y0)` (piece `i` at the
  bottom), `λ_j(y0 + s)` (piece `j` at the top), and a constant `cl`
  (the pieces and point values strictly between, plus the inner ends of
  pieces `i` and `j`; §3.7);
- `inf ρ` likewise, with a constant `cr`.

So the fitting windows of a cell form a convex polygon given by at most 9
term pairs and 4 cell bounds. Its largest `s` is a 2-variable LP with
`O(1)` constraints.

**The walk:**

```
i = 0
for j = 0 .. T−1:                          # piece of the top
    repeat:
        LP on cell (i, j)
        if i == j: break
        if [Y[i+1], Y[j+1]] does not fit:  # then b(Y[j+1]) > Y[i+1]
            i += 1;  continue
        LP on cell (i+1, j)                # bottom exactly at Y[i+1]
        break
```

**Lemma W3 (coverage).** The cell holding an optimal window `(b(t*), t*)`
is visited.

*Proof.*
- Let `t*` lie in piece `j*` and `b(t*)` in piece `i*`.
- The pointer only advances past piece `i` when `b(Y[j+1]) > Y[i+1]`, for
  some `Y[j+1] ≤` the current top. By W2, `b(t*) ≥ b(Y[j+1]) > Y[i+1]`,
  so the pointer never passes `i*` before `j*` is reached.
- While `j = j*`, the pointer advances until `[Y[i+1], Y[j*+1]]` fits,
  that is, until `b(Y[j*+1]) ≤ Y[i+1]`. So it reaches at least the piece
  of `b(t*)`, or stops at the piece just below a breakpoint
  `Y[i+1] = b(t*)`.
- In both cases `(i*, j*)` is solved: during the advance, or as the extra
  cell `(i+1, j)`. ∎

**Why the extra cell is needed (found by testing).** Point values are
excluded at a window's ends. A window whose bottom is exactly a
breakpoint `Y[i+1]` therefore does not contain the point value there, but
cell `(i, j)` counts that point as inside, which is conservative. If the
left profile has a spike at `Y[i+1]` (a horizontal edge or a jump), the
optimum exists only in the closed cell `(i+1, j)`. Without the extra cell
the walk lost up to 34% on 85 OSM polygons. A brute-force check over all
cells showed the missing cell (cell `(6, 13)` of one of these polygons).

**Cost.**
- Each step either solves a cell and stops, or advances `i`. There are at
  most `T + T` steps per chord, so `O(T)` LPs of `O(1)` size.
- The constants `cl`, `cr` and the pointer test need sliding-window
  extrema over the atom ranges `[2i+2, 2j]`, `[2i+3, 2j+1]` and
  `[2i+4, 2j]`. Both ends of each range only move forward, so monotone
  deques give `O(1)` amortised per step.
- **Total: `O(T)` per chord, no dependence on the precision.**

**Pruning.** A cell is skipped without its LP if it is too short
(`Y[j+1] − Y[i] ≤ best`) or too narrow (`min ρ − max λ` over the parts
every window in it meets is `≤ best`). In practice a chord is first
tested with one decision at the threshold (§3.7). That rejects most
chords, and only the others are walked. This changes constants only.

### 10.3 Theorem

**Theorem.** The largest axis-parallel square (equivalently, largest
rectangle of a fixed aspect ratio) in a polygon with holes and `n`
vertices can be computed in `O(n log n)` time and `O(n)` space (exact
arithmetic).

*Proof outline.*

| step | where | cost |
|---|---|---|
| global ranks `<_y`, `<_x` | Lemma (rank), §9.2 | `O(n log n)` once |
| slabs: spanning edges, bands, vertices, median, children | §9.2 | `O(k)` per slab |
| quadrilateral bands | §3.6 | `O(1)` each |
| events and chords on `x = m` | §9.2 | `O(k)` |
| profiles | §9.3 | `O(k α(k))`, `O(k)` with a static union-find (the unions are known in advance) |
| windows and the walk | §10.2 | `O(T)` per chord; `Σ T = O(k)` per band |

- Per level the slabs hold `O(n)` edges (§5), and there are `O(log n)`
  levels.
- Correctness: §4 (every square either lies in a quadrilateral band or
  crosses a split line) together with Lemmas W1–W3. ∎

**Open:**
- *Lower bound.* `Ω(n log n)` for this problem with holes is plausible
  (reduction from element uniqueness or max-gap) but not checked.
- *Simple polygons (no holes).* Can `O(n)` be reached?

### 10.4 Certification in the implementation

The implementation certifies the result exactly (§3.8). Doing that for
every improvement costs `O(n)` each, and there can be `Θ(n)`
improvements: an `O(n²)` term outside the algorithm. On OSM, `contains()`
over all improvements was about half the running time.

Now (`DcOptions::lazy_certify`, default) candidates are only recorded, and
the final square is certified once (shrunk on rounding-level violations).
If it fails by more, earlier pruning may have relied on a wrong size, so
the search reruns with certification of every improvement. This never
happened on the test data. With an observer, certification stays eager,
so traces only show certified squares.

### 10.5 Validation

| check | result |
|---|---|
| per chord, two-pointer against bisection to 1e-12 on the same window, all chords of the 669 OSM polygons | 0 chords where bisection is larger |
| polygon results against bisection (precision 1e-9) | within [−7.6e-12, +9.6e-10] on OSM and [0, +4.9e-10] on hole grids; bisection stops below the optimum |
| unit test: 300 skylines, 300 random polygons with random aspect ratios, 2 hole grids (with lazy certification) | valid, ≥ bisection·(1 − 1e-9), ≤ bisection·(1 + 3e-9) |
| sweep vs D&C, all 669 OSM | 0 mismatches |
| lazy certification | 0 reruns on all data |

### 10.6 Measurements (release build, precision 1e-9)

| input | bisection | cell steps | exact walk |
|---|---|---|---|
| 669 OSM (eager certification) | 1.33 s | 1.39 s | 1.42 s |
| 669 OSM (lazy certification) | 1.07 s | 1.04 s | 1.05 s |
| hole grid, n = 30k | 0.164 s | — | 0.061 s |
| hole grid, n = 120k | 0.544 s | — | 0.301 s |
| hole grid, n = 480k | 2.20 s | 1.93 s | 1.45 s |
| hole grid, n = 1.9M | 13.3 s | — | 7.13 s |

(Hole grids: `n = 3g² + 4` for a `g × g` grid of triangles.)

| input | decisions: bisection | decisions: exact | LPs (exact) |
|---|---|---|---|
| 669 OSM | 32,440 | 2,986 | 279,154 |
| hole grid, n = 480k | 2,025 | 1,816 | 1,569 |

**Findings:**
- **The exact walk is 1.9–2.7× faster on large inputs.** There, each
  improving search used to cost about 25 full scans of huge chords. On
  OSM it is on par: the chords are short, and the LPs (about 260 per
  improving search) cost what the saved decisions did.
- **Lazy certification gains 20% on OSM** for every size search.
- **Growth on the hole grids is ×4.9 per ×4 vertices** (n log n: ×4.4),
  against ×6.0 with bisection.
