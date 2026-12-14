# Mixed-resolution contact flux checks

[`checkRefinementFlux`](../@engine/test/spatial-accuracy/flux/FluxChecks.cpp) uses the S09d matter view, the [refinement settlement](refinement-flux.md) and S03 publication. The prescribed rates live in the standalone spatial accuracy target. The coarse debit and each fine credit must agree with the same area-time integral. Berger and Colella establish the equal debit and credit requirement for a shared coarse/fine interface in equations 2–5 and figure 3.2. [Credits](credits.md#spatial-accuracy-and-refinement)

## Geometry and reference

The coarse tetrahedron has a face at `Z = 0 m` with vertices `(2, −1)`, `(6, −1)` and `(2, 3) m` in XY. Its opposite owners divide that triangle with lines from `(2, −1) m` to `(5, 0)` and `(3, 2) m`. The three fine tetrahedra meet along base edges of zero area. Each apex projects to its face centroid to binary64 precision. This lets the main control carry mass, heat and momentum at a shared constant velocity of `(0, 0, 2) m/s`.

The coarse interval covers 4 s. The fine intervals have durations `(2, 2)`, `(1, 1, 2)` and `(1, 1, 1, 1) s`. Their respective rate multipliers are `(1/2, 3/2)`, `(1/2, 3/2, 1)` and `(3/2, 1/2, 5/4, 3/4)`. Each independently gives 4 effective seconds. The base fluxes per m² per s are 1 and 1/2 kg of components 11 and 29, 8 J of internal energy, 3 J of kinetic energy and `(0, 0, 3) kg·m/s` of momentum. For the angular integral, the face centroid is the arithmetic mean of its three vertices. The angular reference origin is `(-3, 5, 1) m`. Multiply each position-dependent lever crossed with the momentum flux by area and effective time.

| Owner | Area, m² | Effective area-time, m²·s | Component change, kg | Internal energy, J | Kinetic energy, J | Z momentum, kg·m/s | Angular change, kg·m²/s |
| --- | ---: | ---: | --- | ---: | ---: | ---: | --- |
| Fine 1 | 2 | 8 | (+8, +4) | +64 | +24 | +24 | (−136, −176, 0) |
| Fine 2 | 4 | 16 | (+16, +8) | +128 | +48 | +48 | (−224, −304, 0) |
| Fine 3 | 2 | 8 | (+8, +4) | +64 | +24 | +24 | (−88, −128, 0) |
| Coarse | 8 | 32 | (−32, −16) | −256 | −96 | −96 | (+448, +608, 0) |

The reverse physical direction flips every sign. Reversing the endpoint representation also reverses the rates and must reproduce the same state. The partial heat control intersects `[1, 3] s` with `[0, 2] s` and `[3, 4] s` on the same 2 m² face. The first overlap transfers 20 J. The endpoint-only intersection transfers zero.

The checks read the committed component masses, internal energy and momentum of every tetrahedron. They independently integrate angular and kinetic energy terms from sampled momentum density. The angular and internal-energy first-moment integrands have degree at most two. The kinetic integrand is affine in this control because the velocity is constant while the mass density is affine. The four corners have weights `1/20` and the centroid has weight `4/5`. The rule reproduces the mean of `λᵢ²` (1/10) and `λᵢλⱼ` (1/20) in tetrahedral barycentric coordinates. These are the normalized moments from Powell and Abel, equation 3.3. [Credits](credits.md#geometry-and-numerical-methods) The whole-volume S09d query also checks angular momentum about the same origin. Per-body and whole-volume tolerances allow 512 binary64 epsilons times the initial inventory scale for each observed quantity. Shape and component identity are checked separately. Measuring each internal-energy first moment before and after the transfer also exercises the affine coefficients.

## Boundary and publication cases

The contact searches use boxes around `(3, 1, 0) m` with half-widths 3 m on the coarse side and 4 m on the fine side. They must read reciprocal equal areas despite the different reach. Raise the fine bodies by exactly 0.03125 m and run the same proposals. All three fine faces remain within search reach but the settlement must return no replacements. The S03 publication must preserve each original field across that gap. The direct cases repeat with all geometry and the angular origin translated by `(6,371,000.5, 1,250,000.125, −2,331,000.5) m`.

The thin lever case uses a 3 m by `W = 2⁻³⁰ m` right triangle. Its centroid is `W/3` from the plane through the angular origin perpendicular to X. The area is `3W/2`. The integrated impulse is 12 kg·m/s in Z. Each body's Y angular momentum must change by `±4W kg·m²/s` as read from the resulting state. At `X = 6,371,000.5 m`, the contact centroid's absolute X coordinate rounds to the origin's X coordinate. The expected local lever and angular change are identical before and after the shift. The moment tolerance is `4096 × ε × 4W kg·m²/s`.

The graph control first delivers a valid batch to a one-participant queue. A second run rejects a duplicate space-time transfer expressed from the opposite side. The confirmed view, revision and clock must survive. Retrying with a two-participant queue reverses the proposal order and pauses after one evaluation. It then publishes one revision and one 4 s advance. The resulting fields must match the clean run and the independent integral.


The within-step reversal control runs two initially stationary 1 kg bodies across a 0.5 m² face. A momentum flux of `+2 kg/(m·s²)` for one second is followed by `−2 kg/(m·s²)` for one second, with no supplied energy. Each body reaches an impulse magnitude of 1 kg·m/s at the midpoint and therefore needs at least 0.5 J of resolved kinetic energy. Both a single two-second settlement and a step split at one second must reject at flux settlement and preserve the original published sample.

The heat rounding control starts both stationary bodies at 1 J. A rate of `1/2 + 2⁻⁵² J/(m²·s)` through their shared 0.5 m² face transfers `1/4 + 2⁻⁵³ J` per second. Submit the same rate as one two-second proposal and as two adjacent one-second proposals in otherwise identical samples. Both runs must publish `1.5 + 2⁻⁵² J` at the receiver and `0.5 − 2⁻⁵² J` at the donor. Rounding the receiver to binary64 after each second loses both half-ULP increments.

## Variable-density kinetic check

Two unit tetrahedra meet at `Z = 0 m` and start at rest with density `1 + |Z| kg/m³`. An imposed surface impulse sends 1/16 kg·m/s along Y to the upper body and the opposite impulse to the lower. At height `h = |Z|` each cross-section has area `(1 − h)²/2 m²`. With constant momentum density in each cross-section, the zeroth moment of the upper Y momentum density is 1/16 kg·m/s and its height moment is zero. Solving these two linear equations gives the density `1 − 5h/2 kg/(m²·s)`. The lower density of Y momentum has the opposite sign. Integrating kinetic energy via polynomial division gives `49 ln(2)/4 − 1625/192 ≈ 0.0275112951926634 J` on each side. The transfer must fail without this conversion from internal energy. The accepted state must have the prescribed mass and momentum densities at all four corners of each tetrahedron and lose that amount of internal energy per side.

## Reproduction

Run from the repository root.

```sh
(cd @app && xmake f -m release -y && xmake build -j 2 derivean-spatial-accuracy-tests)
.out/engine/derivean-spatial-accuracy-tests
```
