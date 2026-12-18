# A slope stability solver, checked against the literature

![ACADS 1(c): a three-soil slope and its critical slip circle by Spencer's method](figures/cross_section_acads_1c.png)

## The problem

Every cut, embankment and dam raises one question: will the slope slide? The standard answer is the method of slices. Cut a trial slip surface into vertical slices, balance the forces on each, and compare the strength the soil has with the strength it needs. The ratio is the factor of safety F, and the slope's F is the lowest over every possible surface. Commercial programs such as Slide2 and SLOPE/W do this every day. I wanted to know exactly what they compute, so I built one.

## What I built

A Python package, about 2,600 lines plus 2,000 of tests. It reads a 2D cross-section from a YAML file (layered soils, groundwater as a piezometric line or rᵤ, surface loads), solves circular slip surfaces by the **ordinary method**, **Bishop's simplified method** and **Spencer's method**, and searches for the critical circle with a grid followed by Nelder-Mead. It prints every calculation slice by slice, warns where a result should not be trusted, and draws the figures. `slope run case.yaml` does all of it; 490 tests run on every push.

## Validation

I chose the benchmarks before writing any solver code: Fredlund & Krahn (1977) give F by each method on one circle; the ACADS problems (Giam & Donald 1989) give one referee value for the critical surface.

| Case | Ordinary | Bishop | Spencer | Published |
|---|---|---|---|---|
| Fredlund & Krahn, dry | 1.927 | 2.076 | 2.072 | 1.928 / 2.080 / 2.073 |
| Fredlund & Krahn, rᵤ = 0.25 | 1.605 | 1.759 | 1.757 | 1.607 / 1.766 / 1.761 |
| ACADS 1(a), search | 0.942 | 0.986 | 0.985 | 1.00 |
| ACADS 1(c), search | 1.227 | 1.403 | 1.372 | 1.39 |

Bishop and Spencer are within 1.5% of every published value and within 0.4% of Slide2 on the same problems. The ordinary method matches Fredlund & Krahn to 0.1% but runs 6% and 12% low on the ACADS searches. That is the method, not the code: 30 slices are within 0.1% of 200, and on Bishop's own critical circle the ordinary method is still 4% and 11% lower. A test fails if any result leaves ±3% without a written reason.

## What Bishop and Spencer taught me

- **On a circle, moment equilibrium carries most of the answer.** Bishop ignores the shear between slices and Spencer does not, yet on 120 random circles they agree within 2.8%. The ordinary method, which drops the interslice forces altogether, falls further behind the deeper the circle and the more frictional the soil. That is why Bishop is the everyday method.
- **"The same method" can differ by 5%.** For the ordinary method on the rᵤ case, Fredlund & Krahn give 1.607 and Slide 1.687. Both are right: they take off the pore pressure at different points, N′ = W cos α − u l against (W − u b) cos α. A benchmark only checks a program if you know which version it implements.
- **An iteration that converges can still be wrong.** Bishop divides by m_α = cos α + sin α tan φ′ / F. Near the toe of a deep circle m_α can reach zero or below, and the iteration still settles on a number (0.41 in one test) that means nothing. The search now rejects such circles, and a single solve warns.
- **An answer can be right and useless.** In sand with c′ = 0 the search runs to ever shallower circles, toward the infinite-slope value tan φ′ / tan β: correct, but not the failure anyone designs against. A minimum slip depth fixes it, as a stated input rather than a hidden trick.
- **Check the references too, and record what doesn't match.** One verification manual prints 1.65 as the ACADS 1(c) referee value, apparently copied from the neighbouring problem; another gives 1.39. Taylor's 1937 chart is matched within 0.2% up to 60°, but the solver comes out 11% high on a vertical cut, because its sliding mass keeps soil in front of the toe that Taylor's excludes. I recorded that as a limit rather than tuning it away.

## Limits and version 2

Version 1 handles circular surfaces in 2D, with no earthquake loading, reinforcement or tension cracks, and water given rather than computed. It is a portfolio project, not a design tool. For version 2:

1. **Non-circular slip surfaces**, for slides along a weak layer: Spencer's equations extend to them with a fixed moment point; the larger job is the search.
2. **A seismic coefficient** (pseudo-static k_h), checked against ACADS 1(d), this slope at 0.15 g.
3. **Morgenstern–Price**, whose published values the benchmarks already list.
4. **Tension cracks**, checked against ACADS 1(b).
5. **An exit point at the toe**, to match Taylor on steep slopes.
6. **Monte Carlo on c′ and φ′**, for a probability of failure as well as an F.
7. **Undrained strength increasing with depth**, for soft clays.

Code, examples and the full validation: [github.com/Piposaurio24/Stability-Slope-Solver](https://github.com/Piposaurio24/Stability-Slope-Solver).
