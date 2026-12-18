# Method of slices: theory notes

The formulas this solver implements, in one place. Check each against Duncan, Wright & Brandon, *Soil Strength and Slope Stability* (2nd ed., ch. 6–7) before relying on it. Sign conventions differ between sources, and that is where most bugs come from. Step numbers refer to the project plan.

## Notation (US units)

For slice *i* of a circular slip surface with radius *R*:

| Symbol | Meaning | Unit |
|---|---|---|
| b | slice width | ft |
| α | base inclination from horizontal, positive where the base rises in the direction away from the toe (the part of the slip surface under the crest) | deg |
| l = b / cos α | base length | ft |
| W = Σ γₖ hₖ b | slice weight, summed over the layers the slice passes through | lb/ft |
| Q | surcharge on top of the slice, q × loaded width; it acts on the same vertical line as W and is added to it in the equations | lb/ft |
| u | pore pressure at the middle of the base | psf |
| c′, φ′ | effective cohesion and friction angle of the soil at the base | psf, deg |
| N′ | effective normal force on the base | lb/ft |
| F | factor of safety, the same for every slice | – |

Factor of safety: the number the strength is divided by to bring the slope to limit equilibrium. The mobilized shear on each base is

  S = (c′ l + N′ tan φ′) / F

**Target values** (USACE EM 1110-2-1902): F ≥ 1.5 for long-term steady seepage, F ≥ 1.3 at the end of construction.

## Assumptions table: which equilibrium each method satisfies

| Method | Force | Moment | Interslice forces assumed | In this solver |
|---|---|---|---|---|
| Ordinary (Fellenius) | no | yes (overall) | ignored | step 7 |
| Bishop simplified | vertical only | yes (overall) | horizontal, no shear | step 8 |
| Janbu simplified | yes | no | horizontal, no shear | check only |
| Spencer | yes | yes | parallel, all at one angle θ | step 9 |

Ordinary, Bishop and Spencer take moments about the circle's centre, so they need a circular surface (Spencer also works for other shapes with a general moment point). This project uses circles.

## Your hand derivation (step 1)

Step 1 asks for Bishop's equation derived by hand once, and Checkpoint 1 asks for it here. Write it out below: the free-body diagram of one slice, vertical equilibrium to get N′, then moment equilibrium about the centre. It should land on the equation in the Bishop section.

> *To be written.*

## Ordinary method of slices (step 7)

  F = Σ [c′ l + N′ tan φ′] / Σ W sin α

Closed form, no iteration. In this solver it is the baseline and the starting guess for Bishop. It is usually conservative: Bishop's F is normally equal or higher, which makes a useful test (step 10). W here includes the surcharge Q.

It drops the interslice forces and resolves each slice's weight normal to its base. With pore pressure there are two ways to do that, and they give different answers (`ordinary_method(slices, form=...)`, `src/slope/methods/oms.py`):

- **`fellenius`** (default): N′ = W cos α − u l. The textbook form, and the one Fredlund & Krahn (1977) used.
- **`effective_weight`**: N′ = (W − u b) cos α. The pore force u b is taken off the weight before resolving, which is what Slide does. Since u l = u b / cos α, the two differ by u b (1/cos α − cos α): nothing on a flat base, more and more as the base steepens.

When dry they are identical. On the Fredlund & Krahn circle with rᵤ = 0.25 the first gives 1.605 against their 1.607, the second 1.684 against Slide's 1.687, which explains the 5% gap between the two published values. The `fellenius` form is the more conservative; with rᵤ loading it reduces to N′ = W (cos α − rᵤ / cos α), negative wherever cos² α < rᵤ. Negative N′ is kept, not set to zero, and reported as a warning.

With φ = 0 the method is exact for a circle (no interslice force can change the moment of a pure-cohesion base), F = c R L_arc / (moment of the weight about the centre); the tests check this. For a cohesionless dry slope on a very flat circle it gives the infinite-slope value tan φ′ / tan β.

**Your hand calculation (step 7).** Do it on the dry homogeneous slope in `examples/homogeneous_dry.yaml` (20 ft high, 2H:1V, γ = 120 pcf, c′ = 200 psf, φ′ = 20°), on the circle through the toe (20, 0) with centre (24, 48), so R = √(4² + 48²) = 48.17 ft, in five slices with edges at x = 20, 30, 40, 50, 60 and 63.19 ft (where the circle comes out on the crest). Work it by hand or in a spreadsheet, without the code, so that a mistake shared by both cannot hide. `ordinary_method(slice_circle(model, circle, 5)).table()` then prints the solver's numbers slice by slice for comparison (F = 1.693 with these five slices; 1.685 with 30). Weights from trapezoids with chord bases will differ slightly from the solver's exact arc areas, so agree to about 2%. Put your F in `HAND_CALCULATION_FS` in `tests/test_ordinary.py` and its test runs.

## Bishop simplified (step 8)

Vertical equilibrium of each slice, horizontal interslice forces, and overall moment equilibrium about the centre give:

  F = Σ { [c′ b + (W − u b) tan φ′] / m_α } / Σ W sin α

  m_α = cos α + (sin α tan φ′) / F

F appears on both sides. Iterate: start from the ordinary-method F, compute the right-hand side, and repeat until |F_new − F_old| < 1e-4, stopping after 100 iterations. Report how many it took; it normally converges in a few. (`bishop_simplified(slices)`, `src/slope/methods/bishop.py`; W includes the surcharge Q.)

The normal force on each base comes from the same vertical equilibrium: N′ m_α = W − u b − c′ l sin α / F. Unlike the ordinary method, there is only one form under pore pressure: u b is taken off the weight, because u l acts normal to the base and its vertical part is u l cos α = u b.

Watch m_α: where it gets small (below about 0.2, Whitman & Bailey 1967), usually at the toe where α is steeply negative, N′ blows up and F is unreliable. Warn rather than hide it. Where m_α is zero or negative, N′ has the wrong sign and F means nothing, even though the iteration can settle on a value (a two-slice example in the tests settles on F = 0.41 with m_α = −1.59). If the iteration produces a negative F it stops, and F is reported as not a number.

**What the solver gets** (30 slices; the published values are in `validation/benchmarks.yaml`):

| Circle | Ordinary | Bishop | Published Bishop |
|---|---|---|---|
| Fredlund & Krahn, dry | 1.927 | 2.076 | 2.080 (F&K), 2.079 (Slide) |
| Fredlund & Krahn, rᵤ = 0.25 | 1.605 | 1.759 | 1.766 (F&K), 1.763 (Slide) |
| ACADS 1(a), Slide's critical circle | 0.954 | 0.986 | 0.987 (Slide) |
| ACADS 1(c), Slide's critical circle | 1.263 | 1.404 | 1.405 (Slide) |

Each converges in 4 to 6 iterations, and Bishop is above the ordinary method every time. Tests also check that with φ = 0 Bishop reduces to the ordinary method exactly (m_α = cos α, so c′ b / m_α = c′ l), that F does not depend on where the iteration starts, and that every slice is in vertical equilibrium at the answer.

## Janbu simplified (check only)

Force equilibrium with horizontal interslice forces:

  F₀ = Σ { [c′ b + (W − u b) tan φ′] / (cos α · m_α) } / Σ W tan α

  F = f₀ F₀

The correction factor f₀ (about 1.0 to 1.13) depends on the depth-to-length ratio of the slip surface and the soil type, read from Janbu's chart. Not a method in this solver, but F₀ is a check on Spencer (below).

## Spencer (step 9)

The interslice resultant Q acts at one angle θ for every slice. Equilibrium of a slice, normal and parallel to its base, gives

  Q = [ c′ l / F + (W cos α − u l) tan φ′ / F − W sin α ] / [ cos(α − θ) · (1 + tan(α − θ) tan φ′ / F) ]

Q is the net interslice force on the slice (the difference between its two sides), which is why the sums below must be zero over the whole mass. It acts along the direction of sliding, tilted down by θ, through the middle of the base (where W, N and S also act). With that convention the normal equation gives N′ = W cos α − Q sin(α − θ) − u l. θ is positive when the interslice forces point down in the direction of sliding, roughly parallel to the slope face, which is the usual case.

- **Force equilibrium:** Σ Q = 0 (horizontal and vertical reduce to the same equation because θ is constant)
- **Moment equilibrium about the centre:** Σ Q cos(α − θ) = 0 (Q's line passes through the base middle, at distance R from the centre; only its part along the tangent has a moment)

Solution procedure (`spencer(slices)`, `src/slope/methods/spencer.py`):

1. For each trial θ, solve Σ Q = 0 for F, giving F_f(θ), and solve Σ Q cos(α − θ) = 0 for F, giving F_m(θ). Both rearrange to F = Σ (A w / m) / Σ (D w / m), with A = c′ l + (W cos α − u l) tan φ′, D = W sin α, m = cos(α − θ) + sin(α − θ) tan φ′ / F, and w = 1 (force) or cos(α − θ) (moment). So each is a fixed-point iteration like Bishop's, started from Bishop's F, with a bracketed root find (`scipy.optimize.brentq`) as the fallback. `force_fs(slices, θ)` and `moment_fs(slices, θ)` expose them.
2. F_m changes little with θ; F_f changes a lot. Find the θ where F_f(θ) = F_m(θ) with another `brentq`, bracketed by stepping out from θ = 0 in 2.5° steps (θ must keep every |α − θ| below 90°). That F and θ are Spencer's answer. If F_f and F_m never cross, there is no Spencer solution and the solver says so; in tests on random circles this happened only for degenerate ones (F in the thousands, or a shallow sliver with F ≈ 20).
3. Recover the interslice forces Z by adding up Q from the left end (Z = 0 at both ends, positive in compression). Every other force on a slice passes through the middle of its base, so the two interslice forces on a slice must have no moment about that point. Starting from the left end, this gives where each Z acts: the **line of thrust**.
4. Flag tension between slices, and a line of thrust outside a slice (below the base or above the ground), where |Z| is at least 5% of its largest value. Near the ends Z is close to zero and the thrust position is ill-defined, so those edges are not checked. A flagged solution is not physically acceptable there; F may still be a fair estimate, and tension near the crest of a cohesive slope usually means a tension crack.

Two checks for free, worth turning into unit tests. The algebra was checked by hand:

- F_m(θ = 0) equals Bishop simplified.
- F_f(θ = 0) equals Janbu simplified uncorrected (F₀).

Both hold to 1e-9 in the tests. On circular surfaces, Spencer and Bishop usually agree within about 2%.

**What the solver gets** (30 slices):

| Circle | Bishop | Spencer | θ | Published Spencer |
|---|---|---|---|---|
| Fredlund & Krahn, dry | 2.076 | 2.072 | 14.6° | 2.073 (F&K), 2.075 (Slide) |
| Fredlund & Krahn, rᵤ = 0.25 | 1.759 | 1.757 | 14.1° | 1.761 (F&K), 1.760 (Slide) |
| ACADS 1(a), Slide's Bishop circle | 0.986 | 0.986 | 23.2° | 0.986 (Slide, its Spencer circle) |
| ACADS 1(c), Slide's Bishop circle | 1.404 | 1.373 | 21.3° | 1.375 (Slide, its Spencer circle) |

ACADS 1(c) is the one case more than 2% from Bishop (2.2%), and Slide shows the same gap. In the middle of these masses the line of thrust sits near a third of the slice height, the classic result. On the Fredlund & Krahn circle the first edge at the crest is in slight tension (under the 5% threshold, so not flagged) and the crest slice has a small negative N′, which is reported. The cohesive homogeneous slope in `examples/` is flagged for tension near its crest (F = 1.733).

## Tests from theory (step 10)

- **Taylor's chart:** for a homogeneous slope with φ = 0, Taylor's stability number m = c / (F γ H) depends only on the slope angle (and the depth to a firm base), so F = c / (m γ H). Read m from the chart; the solver should match within 2%.
- **Linearity:** with φ = 0, every term is proportional to c, so doubling c doubles F.
- **Ordering:** Bishop ≥ ordinary method in typical cases; Spencer within about 2% of Bishop.

`tests/test_solvers.py` holds these; the θ = 0 checks on Spencer and the hand calculation are in the per-method test files.

**Taylor's values.** Taylor's table for φ = 0 gives m for the critical toe circle: 0.261 (90°), 0.219 (75°), 0.191 (60°), 0.181 (53°), 0.170 (45°), 0.156 (30°), 0.145 (15°). The online sources found only reproduce the chart as a picture, so these were checked by an independent calculation, outside the solver: for φ = 0, F = c R² Δ / (γ · moment of the mass about the centre), with the mass bounded by the exact arc from the toe to the crest, minimised over the centre. It gives 0.2610, 0.2191, 0.1906, 0.1803, 0.1704, 0.1556 and 0.1445, Taylor's numbers to rounding (and γH_c/c = 3.83 for the vertical cut, Fellenius's classic result).

**What the solver gets.** The lowest F over toe circles matches Taylor within 2% at 60°, 45°, 30° and 15° (to 0.1% in fact), and a free search over (x_c, y_c, R) on a 60° slope with a firm base at toe level finds the toe circle, 0.191. Below 53° a free search can beat the toe circle: at 45° with the base at toe level it finds 0.165, a circle tangent to the base just inside the toe. Taylor's notes say the same: his critical toe circles below 53° "are not necessarily the most critical circles that exist".

**Steep slopes.** Above about 60°, Taylor's critical toe circle has its centre in front of the toe, so the full circle runs on under the ground in front; his sliding mass stops at the toe. The solver takes the mass between the circle's two crossings of the ground, so it would include that lens of soil, which resists. Its best circles therefore just touch the ground in front of the toe, and its lowest F is higher than Taylor's: by 2.5% at 75° and 11% on a vertical cut (γH_c/c = 4.25 against 3.83). Up to 60° the two agree within 0.2%. This is unconservative on very steep slopes; an option to let the surface leave the ground at a given exit point (the toe) would fix it. Programs that take the whole mass between the two crossings have the same behaviour. Decided in step 11: kept as a known limitation of version 1.

**Typical circles.** On 120 random circles over the six example and benchmark slopes, where no method warns, Bishop is never below the ordinary method (median 3% above), and Spencer is within 2.8% of Bishop. The tests allow 3% for Spencer, since "about 2%" is a rule of thumb. One of those circles, a shallow sliver with F ≈ 7.35, has no Spencer solution: F_f and F_m only meet next to |α − θ| = 90°. Finding it fixed a bug: the root finder used to stop there with scipy's own error instead of saying so.

**Properties of every method.** With φ = 0 all three give the same F, and it doubles when c doubles. F depends only on c / (γ H), φ and the shape: doubling every length and c, or γ and c, leaves it unchanged to 1e-8. A larger φ always gives a larger F.

## Pore pressure and loads (step 5)

Each slice gets its pore pressure u at the middle of its base, from one of three options in the input file's `water` block (`SlopeModel.pore_pressure`):

- **Dry** (no `water` block): u = 0.
- **Piezometric line:** u = γ_w · h_w, where h_w is the height of the line above the point, measured vertically. Above the line u = 0: suction is ignored, which is conservative. γ_w defaults to 62.4 pcf, or 9.81 kN/m³ (62.45 pcf) in an SI file, so that SI benchmarks get the value their authors used. (A refinement multiplies by cos² β, β being the slope of the line; the simple form is slightly conservative.)
- **rᵤ:** u = rᵤ · σ_v, where σ_v = Σ γₖ hₖ is the vertical stress from the soil above the point, summed layer by layer (`SlopeModel.vertical_stress`). For a thin slice this is rᵤ · W / b. Surcharges are not included in σ_v: rᵤ is defined against the soil's own weight (u / γh). Quick, crude, and common in textbook examples, which makes it useful for validation.

The piezometric line may not rise above the ground. Ponded water outside the slope would also push on the slope face, which version 1 does not model, so the input check rejects it rather than give a wrong answer.

**Surface surcharge:** a uniform vertical pressure q (psf) between two x values. The slice under it carries an extra vertical force Q = q × (loaded width of the slice), added to W (`SlopeModel.surcharge_force`). Step 6 places slice boundaries at the load's ends (`SlopeModel.breakpoints`), so a slice is either fully loaded or not loaded at all. Q then acts on the same vertical line as W, and the moment equations take it unchanged.

No seepage analysis and no seismic loads in version 1.

## Slices (step 6)

`slice_circle(model, circle)` cuts the mass above a trial circle into slices (`src/slope/slices.py`).

**The sliding mass.** Only the lower half of the circle is a slip surface. The circle must cut the ground exactly twice, giving one mass between an entry and an exit point; the crossings are solved exactly, segment by segment (a quadratic in each), not from a polygon drawn round the circle. A circle is rejected, with a message, when it misses the ground, leaves the model through its left or right edge, cuts the ground more than twice, goes below the model base, or meets ground that rises above its centre (the mass would then not lie under the lower half of the circle).

**Slice edges.** 30 slices by default, of similar width. Edges are forced first wherever something changes: every bend in the ground, the layer boundaries and the piezometric line, the ends of each load, and where the circle crosses a layer boundary or the piezometric line. The stretches between forced edges share out the slices in proportion to their width, at least one each, so a few more than 30 are possible.

**What each slice gets.** Because of the forced edges, inside a slice the ground and every layer boundary are straight lines and the base lies in one soil. Then:

- **Weight W, exact.** A layer wholly above the base is a trapezoid: its thickness at the middle of the slice times b. The layer the base lies in runs from its top down to the arc, whose area is integrated in closed form (∫√(R² − u²) du). The sum over slices equals the area of the mass times γ to rounding, whatever the number of slices.
- **Base angle α** is the angle of the circle's tangent at the middle of the slice, not of the chord between the slice's corners. With direction d = +1 when the mass slides toward +x and −1 toward −x, sin α = d (x_c − x) / R. So the weight's lever arm about the centre is exactly R sin α, as the method equations assume, and Σ W sin α > 0. The direction comes from which way the weight turns the mass about the centre, so a slope may face either way.
- **Base length** l = b / cos α.
- **Pore pressure u** at the middle of the base, on the arc (`SlopeModel.pore_pressure`).
- **Surcharge Q**, the soil's c′ and φ′ at the base.

Using the tangent and the arc rather than chords is a choice: the difference shrinks as slices get narrower, and step 12 plots F against the number of slices to show it converging. It does: at the default 30 slices every method is within 0.1% of its value at 200, on Fredlund & Krahn's circle and on the layered ACADS 1(c) (`validation/results.md`).

## Critical surface search (step 11)

F depends on the circle (centre x, centre y, radius). The critical circle is the one with the lowest F. Search a grid of centres, and for each centre a range of radii, then refine the best few with `scipy.optimize.minimize` (Nelder–Mead copes with a surface that is not smooth).

Limit where circles may enter and exit the ground and set a minimum slip depth. Otherwise, in sandy soils (c′ = 0) the search runs to vanishingly shallow circles whose F tends to the infinite-slope value tan φ′ / tan β. That is a real answer but not a useful one.

Plot F over the grid of centres (step 13): if the minimum lies on the grid's edge, widen the grid.

**As built** (`critical_circle(model, method)`, `src/slope/search.py`):

- **Grid.** By default 12 × 12 centres over a rectangle above the slope face: x from a quarter of the slope's width before the toe to a quarter past the crest, y from just above the crest to 1.5 slope widths (or heights) higher. At each centre, 12 radii, chosen by where the circle bottoms out: evenly from the model base (or one slope height below the toe, with no base) up to the crest. Each circle is sliced and solved; a circle that cannot be sliced, breaks a limit, or has no valid answer counts as infinitely safe. For Bishop that includes not converging or m_α ≤ 0 anywhere; for Spencer, no θ. The lowest F at each centre is kept for the contour map.
- **Refinement.** Nelder–Mead on (x_c, y_c, R) from the three best grid circles whose centres are at least two grid cells apart, starting with a simplex of half a grid cell. For Spencer, the grid and these refinements use Bishop (a fifth to a tenth of the cost, and the critical circles lie next to each other); a last Nelder–Mead with Spencer starts from the best Bishop circle.
- **Limits.** `min_depth` (default 5% of the slope height): the deepest point of the mass, ground to slip surface, measured vertically. `entry` and `exit`: x ranges for the crest end and the toe end of the mass.
- **Cost.** About 2,200–2,500 circles and 3–4 s for Bishop, 4–8 s for Spencer, on the benchmarks. Slicing was made faster for this (3.2 to 1.75 ms a circle), by finding the soil and surcharge of all slices at once.

**Results:**

| Case | Method | Solver | Slide | ACADS referee |
|---|---|---|---|---|
| ACADS 1(a) | Bishop | 0.986 | 0.987 | 1.00 |
| ACADS 1(a) | Spencer | 0.985 | 0.986 | 1.00 |
| ACADS 1(c) | Bishop | 1.403 | 1.405 | 1.39 |
| ACADS 1(c) | Spencer | 1.372 | 1.375 | 1.39 |

The solver's critical circles lie close to Slide's, and none is at the edge of the default grid. The search also finds Taylor's 0.191 on a 60° φ = 0 slope, and on a sand slope with no depth limit it finds the infinite-slope value on a circle less than 1 ft deep, which the default limit prevents.

## Validation (step 12)

`python validation/run_validation.py` runs every case in `validation/benchmarks.yaml` with each method and writes `validation/results.md`. Bishop and Spencer are within 1.5% of every published value and 0.4% of Slide. The ordinary method matches Fredlund & Krahn's 1.928 and 1.607 on their circle (−0.1%), but on the ACADS searches it is 5.8% (1(a)) and 11.7% (1(c)) below the referee's single value for the critical surface.

That gap is the method's assumption, not a bug. Dropping the interslice forces leaves each slice out of force equilibrium; the normal force on the base is then taken from the slice's weight alone, which on the steep upper part of a deep circle underestimates it, and with it the frictional resistance. The error grows with the arc the circle sweeps and with φ′, so it is small on Fredlund & Krahn's shallow circle in clay, larger on 1(a) (49° of arc: 4% below Bishop on the same circle) and largest on 1(c), whose 75° arc runs partly through c′ = 0, φ′ = 38° sand (11% below Bishop on the same circle). The reasoning in full is in `validation/README.md`.
