# Hydrostatic initialization in enclosed mass

## Physical scope

The initial body is isolated, spherical and nonrotating. Vacuum applies no external load. The calculation neglects tides, atmospheric weight, deviatoric stress and relativistic corrections. A supported mountain, a rotating figure or a pressure-confined surface needs different boundary conditions or mechanics. This solve supplies no formation history, stability proof, differentiation law or subsequent relaxation.

[Seager et al. (2007), §2, equations 1–3 and the following boundary conditions](credits.md#hydrostatic-equilibrium) give the spherical mass and pressure equations. Use metres, kilograms and pascals. For radius r, enclosed mass m, density ρ and pressure p,

```text
dm/dr = 4πr²ρ                 m(0) = 0            m(R) = M
dp/dr = −Gmρ/r²              p(R) = 0
```

[CODATA 2022, Newtonian constant of gravitation](credits.md#physical-constants-and-blackbody-color) gives (6.67430 ± 0.00015) × 10⁻¹¹ m³ kg⁻¹ s⁻². Use the same [nominal G](../@simulation/src/gravity/constant/NewtonianGravitationalConstant.hpp) as the 3D field. Its measurement uncertainty is separate from integration errors. Use the [material law](thermodynamics.md) at the local temperature and pressure, including the phase requirements and [occupied-volume limits](thermal-limits.md).

## Mass profile and controls

[RadialInput](../@simulation/src/hydrostatic/schema/RadialInput.hpp) owns component kilograms and a sequence of layers. Each layer ends at its prescribed q = m/M. The first starts at zero and the last ends at one. Component mass fractions are piecewise constant. Each layer holds either a temperature in K or a specific entropy in J/(kg K) fixed throughout the solve. A single layer can describe a uniform mixture. Each positive component receives its fraction of M Δq in every shell. Components are ordered by key. No material is placed by density. Each layer retains its boundary when subdivided, even across a jump in density or temperature.

For the shell boundary at subdivision fraction x within a layer, choose one of three coordinate mappings.

- `uniformMass` interpolates q linearly.
- `uniformCubeRootMass` interpolates the cube root of q between the two prescribed ends, then cubes it. This gives equal radial spacing for uniform density.
- `refinedBoundaries` interpolates q with weight ∫₀ˣ 60 t² (1−t)³ dt. The integrand integrates to one. The cubic start resolves r ∝ q^(1/3) at a regular center. The quartic end resolves R−r ∝ √(1−q) when density vanishes linearly in distance from the surface. This optional numerical mesh can put the last sample outside a material law’s pressure coverage. It does not change the law or the prescribed mass.

Require distinct component keys, nonnegative amounts, positive total mass, strictly ordered layer ends, positive shell counts and representable midpoints. Each layer’s fractions must sum to one. Check total mass and each component independently with [compensated sums](credits.md#geometry-and-numerical-methods). The relative inventory budget of 16 binary64 epsilons covers differencing represented q endpoints, two products, compensated accumulation and comparison with prescribed amounts. Zero inventory permits zero assigned mass only. Enforce the smaller of this budget and the requested relative tolerance before the first material query. Pressure iterations cannot reduce a fixed mass discrepancy. No renormalization is applied.

Each midpoint request carries the actual shell kilograms, q, pressure and thermal condition. For prescribed temperature, convert any specified J/kg to joules for this shell. A supplied liquid fraction belongs to its component. Resolve coexistence and energy through the same [mixture calculation](mixture.md) as an occupied point. The returned specific volume in m³/kg and specific internal energy in J/kg multiply the shell mass. A signed internal energy follows the material reference convention.

When a phase constraint selects an equilibrium pressure different from the trial pressure, the material response must return that actual pressure together with both specific properties evaluated there. The mechanical check below still uses the gravitational weight of the entire body. An admissible phase split on its own cannot satisfy this check.

### Isentropic layers

When [RadialLayer](../@simulation/src/hydrostatic/schema/RadialLayer.hpp) specifies a finite `specificEntropyJoulesPerKilogramKelvin`, its temperature is the positive finite reference in K. The layer cannot prescribe energy or liquid fractions at the same time. For every pressure trial, the [material adapter](hydrostatic-material.md#forward-evaluation-and-branch-selection) solves the common temperature and component phase shares at the prescribed mixture entropy. This includes every replay from a competing phase. The response must return a positive finite local temperature at the trial pressure itself. The volume and energy entering the sweep come from this same state. The previous temperature never constrains a new trial.

When the mechanical residuals pass, [check the occupied range](../@simulation/src/hydrostatic/fn/ShellMaterial.cpp) at the integrated central pressure and at each interior shell face. Check both isentropic sides of a composition or thermal boundary separately. These evaluations use the adjacent shell composition and carry zero additional mass, volume and energy. Keep the vacuum load of zero at the exterior and check the outermost material at its positive midpoint pressure. The [surface approximation](thermal-limits.md) and unsampled intervals still require separate coverage checks. Passing a finite set of points cannot exclude a gap between them.

A material failure retains the original S04 error and the affected shell interval. For a failed entropy inversion report the actual evaluation q, trial pressure, prescribed entropy and shell kilograms. `RadialError.temperatureKelvin` is NaN when no local temperature was obtained. The graph reports the missing temperature explicitly. Neither the reference temperature nor a previous sweep is a measurement at that pressure.

## One sweep

[Initialization](../@simulation/src/hydrostatic/fn/InitializeRadial.cpp) seeds each midpoint pressure with the caller’s positive central estimate times 1−q^(2/3). This shape follows by integrating the mass and pressure equations at uniform density and eliminating radius. It supplies no density, length or prescribed central pressure to the eventual solution.

[Each iteration](../@simulation/src/hydrostatic/fn/Radial.cpp) evaluates matter at half shell mass, integrates volume outward and pressure inward. Fixing Δm makes both mass boundaries and all composition boundaries explicit. Integrating from the free face imposes the pressure boundary without evaluating a positive mass at zero pressure.

1. For a shell of mass D and specific volume v, set V = Dv and ρ = D/V. The outer radius b is the cube root of the cumulative volume divided by C = 4π/3, with division inside the root. The inner radius a is the previous outer radius. The representative radius is the cube root of (a³+b³)/2. Internal energy is the compensated sum of the shell values.
2. Within each finite volume treat density as constant. For enclosed mass A at a, integrate m(r) = A + Cρ(r³−a³). At a = 0, A = 0 and the inward acceleration magnitude G Cρr tends to zero. At an interface, the enclosed mass and common pressure pass through continuously.
3. Starting with p(b) = 0 at the outermost face, add the [exact pressure rise](../@simulation/src/hydrostatic/fn/ShellMechanics.hpp) of each shell. With h = V/[C(b²+ab+a²)], the factored integral avoids subtracting nearly equal radii.

```text
p(a) − p(b) = Gρ h [ A/(ab) + Cρ h (1/2 + a/b) ].
```

The first term vanishes at the center by the enclosed mass condition. The remaining term gives G Cρ² b²/2 there. Apply the same integral to each half of the shell with volume V/2. For the outer half use enclosed mass A+D/2 at its inner edge. The target pressure at the material point equals the outer face pressure plus the outer half rise.

For a separate gravitational diagnostic, assemble shells from inside out. Bringing dm from infinity into the field of the interior contributes −G m(r) dm/r. Substituting dm = 4πρ r² dr and integrating from a to b counts every interior interaction and every pair in the shell once. With y = a/b and S = 1+y+y², the contribution in joules is

```text
−3 G D/(b S) [ A(1+y)/2 + D(2+4y+6y²+3y³)/(10 S) ].
```

For a single sphere this gives −3GM²/(5R). Summing these terms never changes internal energy. The [3D field](gravity.md) subsequently computes its own energy from the actual occupied geometry.

## Convergence and failure

`initializeRadial` owns the work state. Treat it as read-only between calls to `iterateRadial`. A false result requests another sweep. During fixed-point convergence the next trial uses the newly computed target pressures. A true result makes `iteration.solution` available for 3D conversion and validation. Its representative pressures are those actually used for the returned matter. `solveRadial` runs the same sequence. Repeated calls on a terminal iteration retain its result or failure. No call advances a clock or publishes a world.

For each shell require ordered faces and representative pressure strictly between them. The diagnostics report the largest |material pressure − target| / target and the largest imbalance of either half. For each half subtract the integrated weight per area from the pressure difference, take the absolute value and divide by the local inner pressure scale (full inner face or midpoint target). This is a relative pressure residual. Using the individual pressure scale keeps the test meaningful when subtracting nearly equal stored pressures near the center. Spatial accuracy still needs an independent refinement check.

Require both maxima, total and component relative mass errors within the supplied tolerance and the surface pressure exactly zero. A stable radius alone cannot establish equilibrium. Failure preserves the reason, affected q interval, trial state when available, original material error and diagnostics. The iteration counter includes the attempted sweep. Pressure residuals describe the last completed inward pass and have no measurement before that pass. Reject unsupported states, unresolved phase splits, nonrepresentable volumes or pressure intervals, and exhausted iterations. The unpublished work state can contain a partial sweep and must be discarded on failure.

This is a fixed-point iteration. Convergence depends on compressibility, phase changes and starting pressure. Local convergence cannot certify a unique global equilibrium across disconnected branches. The accepted 3D state carries matter and energy. Later evolution and observation use that state without invoking this initializer again.

## Conditional check for a second equilibrium

A change of the starting pressure can put an unconstrained shell across a transition between solids as well as across melting. [Check the converged body](../@simulation/src/hydrostatic/fn/PhaseBranches.cpp) before returning success. At fixed composition and thermal condition the [S04 adapter](../@simulation/src/hydrostatic-material/fn/Material.cpp) compares the position of each local T against the transition temperatures at its own pressure. A change of side or number of transitions is a reason to try another start. It cannot establish nonuniqueness by itself.

For each shell with this comparison, search toward both faces separately, halfway in pressure from the material point to the face and then halfway to that probe if needed. The nearer sample can detect a change missed across several transitions. For a profile without imposed fractions or energy, including an isentrope, if the nearer comparison is unavailable, halve the distance again while a distinct interior pressure is representable. With imposed phase fractions or energy, stop after the two probes because the constraint may admit only the original pressure. The material adapter performs these comparisons separately from the midpoint calls and interior face checks. Never sample vacuum or move a pressure limit. Keep the first proposal showing a transition in each direction and shell, or the first supported pressure on the same side if the probes find no transition. A law without this comparison incurs no additional sweeps.

Only start a further solve in a direction if at least one shell showed a transition in that direction. Retain the checked solution. Move every shell with a supported proposal toward its face in that direction, including neighbours on the same material branch. Each offset thus follows the local integrated pressure drop and preserves the ordering of shell pressures. Keep shells without a supported proposal at their checked pressure. A volume change in one shell alters the radii of all overlying shells and hence their gravitational load. Perturbing only the shell at the transition can return it to the original branch before its neighbours respond.

Allow at most one additional solve per direction. All solves share the same iteration counter and limit. Each sweep still goes through `iterateRadial`. Require the same mass, material and local pressure checks for each candidate. An unsupported auxiliary trajectory supplies no second solution. Continue with any remaining direction from the retained solution. No discarded trial value reaches the result. An unsupported primary state, unresolved material ambiguity, numerical failure or exhausted iteration budget still prevents handoff.

Compare the actual material pressures of two balanced bodies, independently of phase labels. For each solution let e be its maximum relative pressure residual, t the requested tolerance and p the material pressure. Its integrated target is at most p/(1−e). Allow the last correction plus one acceptance interval, bounded by p(e+t)/(1−e). If any shell pressure difference exceeds the sum of these two allowances, reject with `ambiguousState`. Among those shells report the largest relative volume change to locate the local density response. Otherwise retain the first checked result. This comparison measures numerical separation at the requested accuracy. It gives no global bound on the error of a poorly conditioned fixed point.

This bounded search can miss a narrow transition between probes, a branch outside the sampled pressure span, combinations requiring separate changes to several shells and distinct solutions with the same detected transition pattern. It cannot certify global uniqueness.

## Radial checks

The [independent controls](credits.md#hydrostatic-controls) exercise the production interface with test-only laws. Pesch and van der Vegt (2008), §2.2.3, equation 12, explain why internal energy at fixed temperature cannot identify pressure for an ideal incompressible fluid. Chavanis, appendix D, equations D37–D39, give the mathematical solution for the index-one polytrope. No astronomical material parameters from that solution enter the calculation.

For 10²² kg, a 4 GPa starting estimate, relative iteration tolerance 10⁻¹² and a ceiling of 200 sweeps, the 4,000 kg/m³ control with four `uniformCubeRootMass` shells gives R = 841,945.15048 m and central pressure 1,585,447,697.2 Pa after two sweeps. Multiplying the mass by eight doubles R and quadruples central pressure.

For p = Kρ² and K = 100 Pa m⁶/kg², compare with R = √(πK/(2G)), ρ₀ = πM/(4R³) and ρ/ρ₀ = sin(πr/R)/(πr/R). The following absolute relative errors use `refinedBoundaries`. The profile column is the largest absolute discrepancy in enclosed mass fraction at the computed radii, using (sin z − z cos z)/π with z = πr/R.

| Shells | Sweeps | Radius | Central pressure | Mass profile |
| ---: | ---: | ---: | ---: | ---: |
| 512 | 69 | 2.992 × 10⁻⁵ | 1.803 × 10⁻⁵ | 2.057 × 10⁻⁶ |
| 1,024 | 69 | 8.627 × 10⁻⁶ | 4.507 × 10⁻⁶ | 5.142 × 10⁻⁷ |
| 2,048 | 69 | 2.444 × 10⁻⁶ | 1.127 × 10⁻⁶ | 1.286 × 10⁻⁷ |
| 4,096 | 69 | 6.829 × 10⁻⁷ | 2.817 × 10⁻⁷ | 3.214 × 10⁻⁸ |

Doubling the mass at 512 shells increases the innermost density from 2,175.2493 to 4,350.4986 kg/m³ and changes R by less than 2 × 10⁻⁸ m. Changing the starting estimate from 4 to 1 GPa at 64 shells changes R by less than 2 × 10⁻⁸ m. These numerical comparisons test the integrator independently of S04 material calibration.

## Material refinement

As a numerical comparison, keep the same 10²² kg, iteration settings and `uniformCubeRootMass` discretization for two isothermal pure iron bodies. For a third body at 2,400 K, prescribe pure iron inside q = 0.5 and 30% iron with 70% Mg₂SiO₄ by mass outside. The inventories are 6.5 × 10²¹ and 3.5 × 10²¹ kg respectively. Assign half the shell count to each layer. These inputs are checks of supported states, without a choice of game scenario.

| Composition and temperature | Shells | Sweeps | R (m) | Central pressure (GPa) | Interface at q = 0.5 (m) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fe 1,500 K | 4 | 8 | 680,475.080 | 3.758483 | |
| Fe 1,500 K | 64 | 8 | 680,443.132 | 3.763975 | |
| Fe 1,500 K | 4,096 | 8 | 680,442.996 | 3.763998 | |
| Fe 2,400 K | 4 | 9 | 708,313.950 | 3.222619 | |
| Fe 2,400 K | 64 | 10 | 708,271.305 | 3.230081 | |
| Fe 2,400 K | 4,096 | 10 | 708,271.124 | 3.230113 | |
| Two layers 2,400 K | 4 | 9 | 818,768.929 | 2.854317 | 561,104.637 |
| Two layers 2,400 K | 64 | 10 | 818,677.670 | 2.865731 | 561,022.523 |
| Two layers 2,400 K | 4,096 | 10 | 818,677.258 | 2.865785 | 561,022.100 |

These values are radial solutions before spatial conversion. At four shells the temperature change increases the pure iron radius by 27,838.87 m. At 4,096 shells the corresponding change is 27,828.13 m. Even at that refinement the last interior samples of the cold, hot and two-layer profiles are at 907,156, 772,773 and 178,644 Pa respectively. Only the free face is at zero pressure. The sign of this radius response is specific to these [iron states](iron.md). Refinement quantifies numerical sensitivity at fixed material laws and cannot bound their experimental uncertainties.
