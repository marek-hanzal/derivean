# Deep Physics, Mathematics & Integrity Audit: Earth Evolution (Post-Theia Year 0 → Tectonic Death)

- **Baseline commit:** `08534c09` (`main` HEAD — uncommitted working-tree changes in `SphereLandform*` / `SphereRiverWater*` / `RiverSection*` excluded)
- **Date:** 2026-12-01
- **Scope:** Full planetary evolution stack in `@simulation/src/sphere/` and `@simulation/src/astronomy/fn/DeepTime.*` (post-Theia molten sphere → magma ocean solidification → Hadean/Archean cratonization → mobile-lid plate tectonics & Wilson cycles → climate/carbon/oceans/erosion/impacts → stagnant-lid tectonic death → Red Giant)
- **Purpose:** Authoritative engineering backlog for follow-up repair threads. Every finding cites exact `file:line` at `08534c09`, quantitative proof, first-principles replacement, and measurable acceptance criteria.

---

## 0. Executive Diagnosis of Observed Planetary Pathologies

Three systemic failure chains explain every major symptom observed in the simulation:

### Pathology A — Continents Clump Into One Supercontinent & Ping-Pong Intact to the Opposite Hemisphere (No Seeds / No Rifting / No Wilson Cycle)
1. **Mantle 2D poloidal self-advection drives an Eikonal/Burgers $l=1$ collapse (`SphereMantle.cpp:316-320`):** `m.vel` is 100% irrotational ($\mathbf{u}_m \propto -\nabla\theta$) and `plateVel` is passed raw (never Helmholtz-decomposed into toroidal flow). Advecting $\theta$ by $+\alpha\mathbf{u}_{\text{pol}}$ solves $\partial_t\theta \approx +\alpha c|\nabla\theta|^2 \ge 0$, merging warm domes into a single hemisphere while collapsing cold downwellings into cusps erased by $l \ge 7$ damping. Exact reproduction at $T=21$ shows **$l=1$ explodes to 93.5–93.7% of global mantle power within 350 Myr** while `max(θ)` collapses to `+33..+41 K` (below the `+40 K` plume melting threshold!).
2. **Degree $l=1$ is linearly unstable and velocity is forcibly renormalized (`SphereMantle.cpp:130-146, 280-299`, `MantleStokes.cpp`):** `rate(l=1) = +0.0409 / overturn > 0` (contradicting the comment *"keeping l = 1 weak"*), `stokesGain[1] = -2.997e-3` is the **largest** of all degrees, and `scaleMantleVelocity` rescales RMS speed back to 100% full `m.rmsSpeed` even after thermal collapse — turning the mantle into a full-strength degree-1 planetary conveyor belt.
3. **Continental rifting is mathematically impossible (`LidStrength.cpp:94-106`, `SphereRheology.cpp:166, 214-215`, `MantleMelting.cpp:23`, `SphereMeltSupply.cpp:118`):**
   - Mature craton yield force is **24–32 TN/m** intact and **19 TN/m even at 100% damage** (because `effectiveDmg = dmg * (1 - 0.55 * craton)` leaves a fully damaged craton `2.08×` stronger than intact oceanic lithosphere and `20.8×` stronger than a damaged oceanic fault!).
   - Maximum available driving forces are **0.9–1.4 TN/m** basal drag (slashed another 45% by `basalTarget *= 0.55` on cratons) and **3.5 TN/m** slab pull, with zero Anderson tension/compression asymmetry (~3–4× weaker in extension).
   - `LidStrength.cpp:103` (`lerp(Ts, 1500 K)`) and `SphereLid.cpp` completely ignore local `mantleTemp` plumes; `MantleMelting.cpp:23` caps melting at `4 GPa (123.6 km)`, giving **zero plume melt** under 150–220 km cratons; `SphereMeltSupply.cpp:118` shuts off rift melting above `16 km` felsic.
   - Cold downwellings grip plates **15.5× harder** than hot upwellings (`dragTempScale = viscRatio^(2/3)`). Thus when degree-1 blanketing warms under the un-riftable clump, it simply slides intact off the hot pole into the single antipodal cold downwelling.
4. **Continental "seeds" are starved, un-cratonized, and pumped uphill into clumps (`SphereCrustMelt.cpp`, `SphereCrust.cpp`, `SphereCrustTransport.cpp`):**
   - TTG melting requires `P >= 0.72 GPa` (~24.5 km basalt = 5.5× thickening of 4.5 km primordial crust) + `buriedWater` + intrusion heat, while `SphereCrust.cpp:106` prematurely founders basalt at `1.15 GPa` (~39 km, contradicting `SphereSlabPath.cpp:112` at 1.48–2.5 GPa), `SphereCrustMelt.cpp:90` double-charges host sensible heat, and water yield is triple-attenuated to `<= 47%`.
   - No advected cratonization / depleted-keel state exists: `cratonShare` is an instantaneous ramp on `felsicM` with **5 conflicting thresholds** (`8, 14, 15, 16, 32 km`). Small juvenile seeds (`< 14 km`) stay soft putty and diffuse away; `SphereCrustTransport.cpp:237-252` (`marginBlend`) pumps felsic **uphill** from thin margins into thicker clumps with no receiver bound.

### Pathology B — No Rigid Plates, No Narrow Faults & Mountains Form by "Squishing" Continents (Not Collisions/Linear Belts)
1. **Voigt triangle viscosity mathematically forbids 1-cell faults (`LidMomentum.cpp:271, 842-843`):** Even if a 1-cell fault has **zero viscosity**, `(l[a]+l[b]+l[c])/3` prevents ANY primal triangle from dropping below **33% of intact plate viscosity** (max 3:1 drop unless fault is `>= 3` cells wide).
2. **L6 (~112 km) mechanics is completely bypassed onto L5 (~223 km) (`SphereRheology.cpp:367-516, 562-603`):** Damage is dilated via `0.85 * maxMidDmg`, solved on L5, and linearly prolongated (piecewise-constant strain over 4 child triangles), with `scatterLocalized` activating 4 fine edges per coarse trench edge. Minimum boundary width is **500–800 km**.
3. **Plate interiors turn into viscous taffy & Picard never converges (`LidStrength.cpp:23, 139-142`, `SphereRheology.cpp:108, 326-364, 535-540`):** `MaximumViscosity = 3.2e23`, intact wet `friction = 0.028`, a discontinuous `atYield` cap bug (`LidStrength.cpp:139-142`), and strain-rate damage (threshold `2.4e-17 s⁻¹`) damage gentle plate interiors (`1e-16 s⁻¹`) to **72–89%**, collapsing plate-to-fault viscosity contrast to `10¹–10²×` (vs Earth's `10⁴–10⁶×`). Only **6 damped Picard passes** (`SolveBudget = 6`) silently return unconverged velocities before faults can localize.
4. **85% of slab pull is wasted locally + fast slabs never eclogitize (`SphereRheology.cpp:219-221, 279-286`, `SphereSlabPath.cpp:81-91, 129-131`):**
   - `activeTrenchDonor` forces `damage >= 0.85` on the donor cell (dropping yield to `0.52 TN/m` vs `3.5 TN/m` pull) AND stacks `passiveDragScale ≈ 16.5× BasalDrag` onto that same softened cell, dissipating ~85% of slab pull locally instead of pulling the plate.
   - `SphereSlabPath.cpp:81-91` heats 7 km surface basalt using the full 80 km lithospheric cooling time (`τ ~ 82 Myr`), so at 100 km depth `basaltKelvin = 411.5 K < 423.15 K` → **`eclogiteShare == 0.0`**, wiping out >50% of slab pull and causing 50 km plates to stall/retract.
5. **Continents squish freely + frame-invariance trench bug + dense eclogite builds +7.5 km mountains (`SphereColumnLoad.cpp:94-100`, `SphereSubduction.cpp:503-507, 636-639`, `SphereSurface.cpp:242-263`):**
   - `keelDipole` cancels `basePotential` up to **~42–45 km felsic**, setting BOTH GPE spreading AND implicit `bulkLengthSquared` compression resistance to **ZERO** across 22–45 km continents.
   - `SphereSubduction.cpp` deducts frame-invariant `closing = (v_L - v_R)·n` from mantle-frame `edgeFlux = 0.5*(v_L + v_R)·n`, leaving overriding continental margins continually squishing whenever the overriding plate advances.
   - **`SphereSurface.cpp:242-263` puts the entire crustal column (including Moho roots, intrusions, and dense `3490 kg/m³` basal eclogite) into unflexed `height[i] = solid * load.crustM`:** adding 10 km of dense basal eclogite produces **`+7.57 km` uplift** instead of `-0.58 km` subsidence, and 1-cell continental thickening overshoots by ~6×!

### Pathology C — Broken Timeline Endpoints (Post-Theia Year 0 & Tectonic Death) + Climate/Carbon/Impact Disconnects
1. **Post-Theia Year 0 (`DeepTime.cpp:17-22, 82`):** Linearly extrapolates `1.24 cm/yr` back to `t = 0`, putting the Moon at **`50.5 R⊕` (`321,594 km`)** and Earth's day at **`16.91 h`** (vs `~3–5 R⊕`, `~4–5 h`), and makes the Sun **30 Myr younger than Earth**.
2. **Tectonic death is structurally impossible and inverted (`PlanetHeat.cpp:227-235`, `SphereLid.cpp:74`, `LidStrength.cpp:23, 103`, `SphereRheology.cpp:213, 242-244`, `CarbonWeathering.cpp:92`, `SphereHeatPipes.cpp:195`):**
   - Infinite uncoupled CMB heat (`5.67e30 J`, no core reservoir/inner core/dynamo) + crustal radiogenics kept in mantle hold `Tp >= 1440 K` (`u = 0.96 cm/yr`) even at 12 Gyr.
   - `PrimordialSolidusK = 1500 K` hardcoded as lid base causes runaway Stefan freezing below `Tp = 1500 K` even in an isothermal planet, while `LidStrength` still heats the base to `1500 K`; below `Tp = 1250 K`, mantle viscosity (`6.13e23`) exceeds the oceanic lid cap (`3.2e23`) — inverting plate mechanics! `basalDragScale * u_mantle` cancels viscosity identically; `SphereHeatPipes` floors plumes at `40.8 TW`; `CarbonWeathering` floors seafloor carbonation at `20%` (`1.6 Tmol/yr`) forever.
3. **Climate, Carbon, Hydrosphere & Impacts:** Frozen `bondAlbedo = 0.30` (zero ice-albedo / Snowball Earth feedback); `-141.9 W/m²` OLR cliff at 500–550 K; sea ice capped at `91.7%`; inverted runoff–temperature feedback (`-52%` runoff from 10→35 °C); `7–40×` step-size-dependent continental weathering inflation; `100%` water trapping bug on final magma-ocean freeze; `evaluateImpactRelief` 100% dead code + Chicxulub impacts `3,000×` too rare; live volcanic deposits inventing mass outside `planet.ledger`.

---

## Workstream Execution Order & Dependencies

Fix in this order so each layer rests on physically consistent foundations:
1. **W1 — Mantle Convection, Spectral Harmonics & Stokes Coupling** (eliminates $l=1$ collapse & restores physical buoyancy-driven multi-cell convection + plumes)
2. **W2 — Plate Mechanics, Fault Localization, Viscoplastic Rheology & Native L6 Solver** (enables rigid plates, narrow faults, slab-pull transmission, and continental rifting)
3. **W3 — Crustal Differentiation, Continental Seeds/Cratonization, Subduction & Transport** (fixes slab eclogitization, trench kinematics, seed nucleation, craton state, and transport conservation)
4. **W4 — Isostasy, Flexure, Orogeny, Erosion, Impacts & Volcanism** (fixes upside-down eclogite uplift, realistic linear mountain/trench flexure, mesh-independent erosion, real impacts, and conservative volcanism)
5. **W5 — Thermal Evolution, Core/Mantle Cooling, Magma Ocean, Radiation & Tectonic Death** (fixes Year 0 astronomy, magma-ocean lock-up & volatile energy, OLR cliffs, explicit core thermal model, and true stagnant-lid tectonic death)
6. **W6 — Carbon Cycle, Climate, Oceans, Glaciation & Hydrosphere** (fixes dynamic Bond albedo / Snowball Earth, sea-ice 100% closure, Clausius-Clapeyron runoff, supply-rate weathering, conserved salinity, and `SpectralAir` baroclinic physics)
7. **W7 — Documentation, Contract & Credits Sync**

---

## Workstream W1 — Mantle Convection, Spectral Harmonics & Stokes Coupling

**Primary files:** `@simulation/src/sphere/fn/SphereMantle.cpp`, `MantleStokes.cpp`, `SpectralBasis.cpp`, `MantleMelting.cpp`, `MantleWater.cpp`, `SphereTectonics.cpp`, `@simulation/src/sphere/constant/Mantle.hpp`

### Findings to Fix
- **[W1-C1 | CRITICAL] Remove 2D poloidal self-advection of $\theta$; advect only by Helmholtz toroidal plate flow (`SphereMantle.cpp:312-322`):**
  - Remove `0.25 * m.velEast/North` from mantle temperature advection (causes $\partial_t\theta \approx +0.25 c|\nabla\theta|^2 \ge 0$ Burgers/Eikonal $l=1$ collapse & thermal death to `+33 K`).
  - Perform spectral Helmholtz decomposition of `plateVel` ($\mathbf{v}_p = \nabla\chi + \hat{r}\times\nabla\psi$) and advect $\theta$ strictly by the divergence-free toroidal component $\hat{r}\times\nabla\psi$ with analytical Couette depth-average factor ($\frac{1}{2}$), using cubic/spectral advection instead of diffusive 1st-order bilinear interpolation ($D_{\text{num}} \approx 280\times\kappa$).
- **[W1-C2 | CRITICAL] Fix $l=1$ instability and derive modal spectrum from $Ra(t)$ & viscosity stratification (`SphereMantle.cpp:272-299`, `MantleStokes.cpp:17-120`):**
  - `rate(1) = +0.0409 > 0` contradicts comment *"keeping l = 1 weak"* and amplifies hemispheric blanketing into a global dipole.
  - Replace isoviscous constant-`Ra/Ra_c = 2.8` model with a 2-layer radial viscosity Stokes kernel ($\eta_{\text{lower}}/\eta_{\text{upper}} \sim 10\text{–}30$, Hager 1984; Bunge et al. 1996) + shallow/deep buoyancy weighting and $Ra(t)$-dependent modal growth that keeps $l=1$ damped/subcritical while sustaining broadband $l=2\text{–}8$ plumes and cells.
  - Fix cubic saturation (`SphereMantle.cpp:300, 321`) to exact Bernoulli integration per mode (or energy-conserving spectral saturation) with `CharacteristicAnomalyK` scaling dynamically with $\Delta T_{\text{BL}}(t) \propto T_p(t) - T_s(t)$ instead of fixed `180 K` / `320 K`.
- **[W1-C3 | CRITICAL] Stop RMS velocity renormalization that decouples flow from buoyancy (`SphereMantle.cpp:130-146`):**
  - Derive mantle velocity amplitude physically from Stokes buoyancy scaling $U \propto \frac{\alpha \rho g D^2 \theta}{\eta(T_p)}$ (or boundary-layer scaling coupled to $\theta_{\text{rms}} / \Delta T_{\text{BL}}$) so strong plumes drive faster local flow and weak/dying anomalies decay cleanly.
- **[W1-C4 | CRITICAL] Fix 100% water trapping bug on final magma-ocean freeze (`MantleWater.cpp:75-101`):**
  - Line 75 `if (melt == 0.0 && planet.state.magmaOceanClosed)` omits `&& previous == 0.0`: when `previous > 0` freezes to `melt == 0` in one step, it traps 100% of remaining `dissolvedWater` instead of degassing ~99% and retaining ~1.01%.
  - Replace 1st-order Euler retention with exact Rayleigh fractionation $1 - f^{D_{\text{eff}}}$, guard `previousSolid > 0` on line 88, and enforce closed-lid solubility instead of teleporting 99% of crystallizing water through a sealed lid.
- **[W1-H1 | HIGH] Balance continental thermal blanketing vs slab cooling (`SphereMantle.cpp:156-180, 301, 323-327, 335`, `SphereTectonics.cpp:41-56`):**
  - Derive `slabCooling` physically from subducted cold lid enthalpy flux ($\rho c_p \Delta T_{\text{lid}} \dot{V}_{\text{slab}}$) deposited **down-dip** under the overriding plate (not hardcoded `-120 K / 85 Myr` clamped at `12 km` at the trench). Account for its global mean heat sink in `PlanetHeat.cpp` instead of silently warming the rest of the planet via `tRe[0] = 0`.
  - Include continental felsic thermal conductivity (~2.3 vs 3.14 W/(m·K)) and crustal radiogenic heat (~30–50 mW/m²) in lid heat-flux contrast so blanketing can realistically warm sub-continental mantle in both Archean and Phanerozoic regimes.
  - Unify vertical thermal layer depths (`MantleAnomalyLayerM = 60 km` vs `MantleBlanketingDepthM = 660 km` vs `MantleShellDepthM = 2900 km`) and silicate properties ($\alpha, \rho, T_{\text{sol}}, L$).
- **[W1-H2 | HIGH] Extend `MantleMelting` above 4 GPa (`MantleMelting.cpp:23-25, 127-143, 189, 201-206`):**
  - `MaximumPressure = 4.0 GPa (123.6 km)` returns `0` melt beneath 150–220 km cratons, preventing supercontinent plumes/LIPs and Archean deep melting. Extend peridotite solidus/liquidus to `>= 8–10 GPa` (~250–300 km), couple hydrous/depletion effects, and fix the blended-`q` interpolation error near `t=0` and the 4 GPa kink.
- **[W1-H3 | HIGH] Fix 4× zonal/non-zonal seeding anisotropy & polar vector interpolation (`SphereMantle.cpp:27-43, 234-241, 331, 365-374`):**
  - Scale seeded `m > 0` real/imag coefficients by `1/2` (variance balance vs `m = 0`), replace hand-tuned `AmpByL[19]` with a physical power spectrum, and decay lateral anomalies during the low-viscosity liquid magma ocean instead of freezing `±320 K` RNG seeds.
  - Interpolate mantle velocity in 3D ECEF $\mathbb{R}^3$ (not geographic `(uE, vN)`) and handle polar cap crossing cleanly. Fix sign typo in `SpectralBasis.cpp:156` comment, drop redundant `updateDeepTimeState` (`SphereMantle.cpp:263`), guard negative speed in `setMantleConvectionSpeed`.

### W1 Acceptance Criteria
- Under a 25%-area supercontinent for 500 Myr, $l=1$ stays `< 35%` of mantle spectral power while $l=2\text{–}6$ sustain `>= 50%` power and `max(θ)` remains `>= +120 K` (plumes remain active).
- Hot plumes (`+150–250 K`) beneath a 180 km craton generate nonzero decompression melt (LIP volcanism).
- Magma-ocean final freeze step conserves water continuously across timestep halving (`dt` vs `dt/4`, `< 1%` difference in `trappedWater`).

---

## Workstream W2 — Plate Mechanics, Fault Localization, Viscoplastic Rheology & Native L6 Solver

**Primary files:** `@simulation/src/sphere/fn/SphereRheology.cpp`, `LidMomentum.cpp`, `LidStrength.cpp`, `LidMultigrid.cpp`, `SphereLid.cpp`, `SpherePlanet.cpp`

### Findings to Fix
- **[W2-C1 | CRITICAL] Eliminate the Voigt 3:1 triangle averaging barrier (`LidMomentum.cpp:271, 842-843, 906-907, 969`):**
  - Replace arithmetic-mean nodal viscosity `(l[a]+l[b]+l[c])/3` on P1 triangles with **edge/triangle-localized compliance** or Reuss harmonic/minimum averaging + explicit inter-plate weak interface compliance, so a 1-cell fault achieves full `10³–10⁵×` effective viscosity drop across the boundary.
- **[W2-C2 | CRITICAL] Solve viscoplastic mechanics on the native grid (L6) using existing GMG-PCG (`SphereRheology.cpp:367-516, 562-603`, `LidMomentum.cpp:540-547`):**
  - Remove the L5-only `coarseGeo` mechanical bypass (and its `0.85 * maxMidDmg` dilation + 4-edge `scatterLocalized`). Run the nonlinear solve directly on L6 using `LidMultigrid` V-cycle PCG (which is already mathematically exact and $O(N)$!).
  - Cap mechanical geological step CFL (`SpherePlanet.cpp:42, 267`) to `<= 0.5–1.0` cell spacing (`~0.5–1.0 Myr` on L6) instead of `455 km / 3.5 Myr` (2–4 cells frozen velocity).
- **[W2-C3 | CRITICAL] Restore true rigid-plate / narrow-fault rheology & fix discontinuous `atYield` bug (`LidStrength.cpp:18-28, 94-107, 112-146, 168-176`, `SphereRheology.cpp:102-108, 535-540`):**
  - Raise intact `MaximumViscosity` from `3.2e23` to `>= 10²⁴–10²⁵ Pa·s` (and dynamically `>= 100 × η_mantle(Tp)` so lithosphere never becomes softer than mantle on cooling!).
  - Raise intact wet oceanic Byerlee friction from `0.028` to physically realistic hydrostatic-pore values (`~0.15–0.30`) with **Anderson faulting tension/compression asymmetry** (~3–4× weaker in extension than compression, enabling rifting!).
  - Replace `BrittleDepthCapM = 50 km` with Peierls plasticity $\sigma_P(T, \dot{\varepsilon})$ (Kohlstedt et al. 1995), and include **crustal quartz/feldspar rheology** ("jelly sandwich" lower-crustal ductile weakness for thick hot felsic crust instead of treating 60 km granite as pure olivine!).
  - Fix `lidPlasticStrainForStrain` (`LidStrength.cpp:139-143`): use capped effective viscosity when computing `atYield` so `plasticStrain` is continuous instead of jumping discontinuously at `1.5e-17 s⁻¹`.
  - Drive damage evolution by **plastic work rate** $\Psi = \sigma_{II}\dot{\varepsilon}_p / \gamma_{\text{eff}}$ (Bercovici & Ricard 2014) above a stress threshold (zero damage from gentle `< 20 MPa` plate-interior creep), allowing `10³–10⁴×` weakening at mature boundaries.
  - Use **local** hydration/water presence rather than global `surfaceWater / (0.40 * waterInventory)` (`SphereRheology.cpp:102-108`) so dry continental interiors don't get wet oceanic friction.
- **[W2-C4 | CRITICAL] Unlock continental rifting & plume-driven lithospheric weakening (`LidStrength.cpp:94-106`, `SphereLid.cpp:67-105`):**
  - Remove the hard `effectiveDmg = dmg * (1 - 0.55 * craton)` 45% weakening cap so mature continental sutures/rifts can weaken to fault-level strength (`damage → 1`). Express cratonic resilience via higher intact yield / dry olivine creep / depleted keel, NOT an unbreakable damage floor.
  - Couple local `mantlePotentialKelvin + mantleTemp[i]` into both `LidStrength.cpp:103` (lid geotherm — NOT fixed `PrimordialSolidusK = 1500 K`!) and `SphereLid.cpp` (thermal erosion/thinning of cratons above `+150–300 K` plumes!).
  - Stop erasing ridge damage via `damage *= thickness / solidDepth` (`SphereLid.cpp:104`).
- **[W2-C5 | CRITICAL] Replace 6-step damped Picard with convergent nonlinear solver (`SphereRheology.cpp:326-364`):**
  - Replace `SolveBudget = 6` geometric-mean Picard with **Anderson-accelerated Picard** or **inexact Newton-Krylov** (Rudi et al. 2020; Spiegelman et al. 2016) converging to `error <= 1.0`.
- **[W2-C6 | CRITICAL] Fix slab-pull self-decoupling & 15.5× downwelling drag trap (`SphereRheology.cpp:206-226, 242-286`):**
  - Remove `activeTrenchDonor` softening (`damage >= 0.85`) and massive `passiveDragScale` (`16.5× BasalDrag`) from the subducting donor cell itself; instead, weaken the **inter-plate megathrust interface** between subducting and overriding plates so the slab acts as an intact stress guide transmitting pull across its plate.
  - Remove the unphysical `basalTarget *= lerp(1.0, 0.55, craton)` absolute-frame brake (`SphereRheology.cpp:215`).
  - Derive basal drag from asthenosphere channel thickness $\beta = \eta_{\text{asth}}(T) / \max(h_{\min}, h_{\text{base}} - H_{\text{lid}})$ with physically bounded thermal contrast (eliminating the `15.5×` cold-downwelling glue trap), and fix the `sqrt(area)` vs Voronoi edge length (`1.61×`) error on `MaxNetSlabPullNPerM` (`SphereRheology.cpp:279, 470`).
  - Scale slab resistance & terminal speed with actual mantle viscosity $\eta_m(T_p)$ (`Buffett & Rowley 2006`) instead of constant `0.12 m/yr` / `3.5 TN/m` / `0.14 g`.

### W2 Acceptance Criteria
- Emergent **plateness** $P_1 \ge 0.80$ (80%+ of global deformation concentrated in `< 15%` of surface area; plate-interior strain rate `< 10⁻¹⁶ s⁻¹`, boundary strain rate `10⁻¹⁴–10⁻¹³ s⁻¹`, boundary width `1–2` L6 cells).
- Viscoplastic residual converges (`error <= 1.0`) every step without hitting silent budget fallback.
- A `+200 K` sub-continental plume + ambient extensional pull cleanly initiates a **linear continental rift** that splits a mature craton into two diverging continents with a new oceanic basin in between.
- Slab pull accelerates the attached oceanic plate coherently (not localized stretching of 1 trench cell).

---

## Workstream W3 — Crustal Differentiation, Continental Seeds/Cratons, Subduction & Transport

**Primary files:** `@simulation/src/sphere/fn/SphereSlabPath.cpp`, `SphereSubduction.cpp`, `SphereCrustTransport.cpp`, `SphereCrust.cpp`, `SphereCrustMelt.cpp`, `SphereMeltSupply.cpp`, `SphereHeatPipes.cpp`, `SphereColumnLoad.cpp`, `DikeAscent.cpp`, `ArcPetrology.cpp`, `CrustPetrology.cpp`, `MagmaComposition.cpp`, `MagmaticWater.cpp`, `SphereCrustWater.cpp`

### Findings to Fix
- **[W3-C1 | CRITICAL] Fix slab basalt heating so mature slabs actually eclogitize (`SphereSlabPath.cpp:81-91, 129-131`, `SphereSubduction.cpp:563-564`):**
  - Separate upper-crustal basalt heating (diffusive + shear heating across the **~7 km basalt–mantle-wedge interface**) from conductive warming of the full `~80 km` lithospheric mantle root (`thermalThicknessM`), so subducting oceanic basalt reaches `> 550–700 K` by 70–100 km depth and transforms to eclogite instead of remaining `411.5 K` (`eclogiteShare == 0.0`).
- **[W3-C2 | CRITICAL] Fix frame-invariance bug in subduction edge-flux deduction & close subduction bypasses (`SphereSubduction.cpp:431-507, 636-639`):**
  - Reformulate trench consumption/advection in a frame-invariant kinematic form: consume subducting-plate area at rate `closing * L_e` from the downgoing plate while preventing overriding-plate flux from crossing into the trench or piling up artificially on the overriding continental margin.
  - Close the continental-subduction leak (`line 431` bypassing `if (rock.continental) continue` on existing `SlabPath` slots; include felsic buoyancy in `rock.excessKgM2` in `SphereColumnLoad.cpp:40`).
  - Remove the shallow buoyancy bypass (`lines 481-483` substituting `0.5 * eclogiteExcessKgM2` and `max(0, attached)`) and the instantaneous teleportation bypass (`line 476`) so all subduction respects consistent slab transit & buoyancy mechanics.
  - Allow curved trenches touching 2 faces of a cell to sustain both established edges (`line 497`), advect/track moving trench attachments during rollback/advance, and aggregate megathrust quake slip across the full geological step rather than per CFL substep (`lines 799-834`).
- **[W3-C3 | CRITICAL] Fix GPE keel-dipole cancellation & separate crustal restoring stiffness (`SphereColumnLoad.cpp:60-64, 94-100`, `SphereRheology.cpp:28-35`):**
  - Compute `bulkLengthSquared` from actual positive crustal thickening stiffness $\partial G/\partial \ln h_c = g \Delta\rho_c h_c^2 (1 - \Delta\rho_c/\rho_m)$ — NOT from the keel-cancelled net `potential` (which is clamped to `0` up to 45 km!), and remove the $\Delta t$ dependence that inflates `bulkLengthSquared` to `1150 km` above 45 km.
  - Fix the double-counted craton depletion buoyancy (`SphereColumnLoad.cpp:60-64` vs `94-100`) and wrong centroid (`R/3` used for uniform depletion instead of `R/2`), use local `planet.temperature[cell]` and `mantlePotentialKelvin + mantleTemp[cell]` instead of global surface / fixed `1500 K`, and use melt densities (~10% lighter) for molten stocks.
- **[W3-C4 | CRITICAL] Enable genuine continental "seed" nucleation & advected cratonization state (`SphereCrust.cpp`, `SphereCrustMelt.cpp`, `SphereHeatPipes.cpp`, `SpherePlanet.hpp`):**
  - Add an advected **cratonic depletion / lithospheric keel state** (generated by melt extraction + conductive cooling) instead of 5 conflicting instantaneous `felsicM` ramps (`8, 14, 15, 16, 32 km`). This lets Archean island-arc & TTG protocontinent seeds stabilize as discrete buoyant nuclei that drift, accrete along weaker mobile sutures, form linear collisional belts, and retain suture memory for future rifting!
  - Fix TTG basal melting (`SphereCrustMelt.cpp:41, 61-64, 90`, `SphereCrust.cpp:138`, `CrustPetrology.cpp:52`): charge only `(heatedK - hostK)` (not `heatedK - surfaceK`), extend the Carslaw-Jaeger `erfc` integration beyond `1 * diffusionM`, harmonize amphibolite H₂O fraction across all 3 files (removing triple attenuation to `<= 47%`), and fix `intrusionKelvin` reconstruction (`SphereCrustMelt.cpp:57-58`) to use stored enthalpy consistently.
  - Harmonize eclogite foundering pressure in `SphereCrust.cpp:106-119` (`1.15 GPa` full `3490 kg/m³` with no RT `0.15` prefactor!) with `SphereSlabPath.cpp:112-116` (`1.48–2.5 GPa` ramp) and `SphereLid.cpp` RT scaling, so Archean basaltic plateaus don't founder at 39 km before differentiating TTG seeds.
  - Allow decompression melting during continental rifting (`SphereMeltSupply.cpp:118-119`, remove hard cutoff at `felsicM = 16 km`) and stop forcing `1584 K` mantle wedge inside 200 km cratons (`SphereMeltSupply.cpp:63`).
  - Add felsic lower-crustal ductile lateral flow / delamination for overthickened hot orogens (`> 60–70 km`) instead of unbounded monotonic pileup.
- **[W3-C5 | CRITICAL] Fix water conservation leak, uphill felsic clumping & 1st-order `Lid`/`damage` diffusion (`SphereCrustTransport.cpp:176-184, 237-252, 455-463`):**
  - Replace the receiver-unbounded `marginBlend` downwind hack (`3500 / 5000 / 6000 / 0.45`, which pumps felsic uphill into clumps while letting `< 5 km` seeds smear) with a receiver-bounded compressive limiter (e.g. CICSAM/Superbee) or Lagrangian terrane tracking.
  - Upgrade `Lid` and `damage` advection from 1st-order donor-cell upwind (`lim = 0`) to a monotonic 2nd-order limited scheme so sharp faults and craton edges don't diffuse away every step.
  - Fix silent `shallowWater`/`buriedWater` drop when `stock[Basalt] == 0` and enforce exact remainder conservation on `remaining[idx]` for `boundWater`, `magmaticWater`, and `meltEnthalpy`.
- **[W3-H1 | HIGH] Fix mesh-resolution (`256×`) & timestep (`dt⁴`) bugs in `DikeAscent` / `SphereHeatPipes` / `SphereMeltSupply` (`SphereHeatPipes.cpp:193-241, 314-338, 405-412, 463, 471, 568`, `DikeAscent.cpp:21, 130, 160-162`, `SphereMeltSupply.cpp:121, 160-167`, `SphereSubduction.cpp:787-790`):**
  - Remove cell-area dependence from plume `dikeExtrusiveShare` (`SphereHeatPipes.cpp:337` — `reachScale ~ (1/area)^4` gives a `256×` L5→L6 jump!) and remove `dt⁴` cutoff below `3169 yr` in `DikeAscent.cpp:160` (use steady flux-rate Lister 1994 propagation + Giordano et al. 2008 T–H₂O melt viscosity + actual `magmaKelvin`).
  - Remove `arcDikeRoofM = min(arcColumnM, 2000 m)` cap (`SphereHeatPipes.cpp:326`) that caps arc extrusives at `3.6%` and kills arcs under 2 km sediment; route slab-released arc water into arc magmas instead of dumping 100% directly to `surfaceWater` before `stepSphereHeatPipes` (`SphereSubduction.cpp:787-790`).
  - Fix `SphereHeatPipes.cpp:195` (`max(0.08, mantleHeatFlux)` 40.8 TW plume floor!), fix mixed-cell plume/arc/ridge volume-vs-enthalpy scaling (`lines 206-215`), stop subtracting crustal `basalMelt` from `solidLid` (`line 471`), use silicic H₂O solubility for `hot.felsic` (`line 463`), fix `globalPeak.volume >= 1.5e12` resolution dependence (`line 568`), and connect `MagmaComposition.cpp` to solved `MantleMelting` `F` and `hot.felsic`.
  - Fix `SphereCrustWater.cpp:209-217` (`buryCrustWater` when `basaltM < 2 km`) and separate mantle bend-fault serpentinite water from basalt `buriedWater`.

### W3 Acceptance Criteria
- Mature 50–80 km oceanic slabs reach `>= 60–90%` eclogitization by 100 km depth along `SlabPath`.
- Starting from post-Theia `felsic = 0`, multiple discrete continental seeds nucleate during the Hadean/Archean, accrete into 3–6 distinct continents, rift apart, and re-collide over 4.6 Gyr without all clumping permanently into one blob.
- Zero `boundWater` / `magmaticWater` ledger drift across 1,000+ transport steps; L5 vs L6 plume extrusive fraction agrees within `< 15%` (not `256×`).

---

## Workstream W4 — Isostasy, Flexure, Orogeny, Erosion, Impacts & Volcanism

**Primary files:** `@simulation/src/sphere/fn/SphereSurface.cpp`, `SphereTerrain.cpp`, `SphereRivers.cpp`, `SphereCoast.cpp`, `Fluvial.hpp`, `Impacts.cpp`, `ImpactHistory.cpp`, `ImpactTransport.cpp`, `VolcanicTerrain.cpp`, `VolcanicSource.cpp`, `VolcanicDeposit.cpp`, `VolcanicFlow.cpp`, `GeoSites.cpp`

### Findings to Fix
- **[W4-C1 | CRITICAL] Fix inverted subsurface flexure — dense eclogite currently builds +7.57 km mountains (`SphereSurface.cpp:242-263`):**
  - Separate **internal/subsurface buoyancy loads** (Moho crustal root, intrusions, dense basal eclogite, thermal root, slab load) — which satisfy $(I + L R L) z_{\text{int}} = h_{\text{Airy,int}}$ — from true **external surface loads** (volcanic cones, sediment piles, ice sheets added onto an unbroken elastic plate). Remove unphysical `solid = 1 - magmaShare` external multiplier on `load.crustM`.
  - Use submarine restoring buoyancy $(\rho_m - \rho_{w,\text{sea}}) g w$ under oceans (`SphereSurface.cpp:41, 247-249`, with `Gravity`, not hardcoded `9.81` / `1000`).
  - Derive effective elastic thickness $T_e$ from local yield-strength envelope / isotherm depth + crustal quartz/olivine decoupling (`Burov & Diament 1995`) + `tectonics.damage` instead of `min(30 km, 0.26 * localLid)` (`line 259`), allowing cratons `60–100 km` and hot orogens `5–15 km`, and introduce **free-edge / broken-plate weakening at subduction trenches** so trenches form asymmetric outer-rise + deep trench + elevated forearc/arc instead of symmetrically sinking the arc.
  - Replace magic `slabFootprint = 200 km`, `420 kg/m³`, `5500 m tanh` (`lines 236-240`) with local flexural width $\pi\alpha$ and physical slab density excess; check CG residual convergence beyond `128` iterations (`line 147`).
  - Clamp negative detail layer deltas in `SphereTerrain.cpp:133-146` and update `column.slope` after `applyVolcanicDeposit` (`lines 58-63`).
- **[W4-C2 | CRITICAL] Fix lake-outlet sediment teleportation & mesh-dependent fluvial/coastal/turbidity erosion (`SphereRivers.cpp:245-260, 291-331, 362-519`, `SphereCoast.cpp:147, 181, 198-202, 231-274`, `Fluvial.hpp`):**
  - Stop lake outlet cells (`SphereRivers.cpp:362-388`) from passing `80–99%` of upstream river sediment straight through the lake via `sphereSedimentPassage`.
  - Replace cell-width unit discharge (`Q * L / A`) and cell-area settling (`v_s * A / Q`) with hydraulic channel width $W_c(Q) = k_w Q^{0.5}$ (Leopold & Maddock 1953) + slope-dependent sediment transport capacity + Manning depth rating curve (`lines 269-270`), eliminating the `L5 ↔ L7` mesh-resolution bias.
  - Reallocate remaining step time to bedrock when cover strips mid-step (matching `SphereCoast.cpp:250`), couple incoming sediment cover implicitly, and include `alteredCrust.residue` in `landformExchange->removedM3`.
  - Replace turbidity hop-count/per-step magic numbers (`hop < 12`, `0.14 * area * drop`, `0.004`, cutting bedrock at mud rate; `SphereRivers.cpp:401-508`) with distance-integrated Parker et al. (1986) runout + rock strength resistance.
  - Fix coastal leeward wind blind spot (`SphereCoast.cpp:198-202` — add storm/swell wave climate), derive platform shelter dynamically using `BedFriction` (`Waves.hpp:25`), fix `planet.ledger.eroded` to log actual `cut.volume` (`line 273`), respect molten lava cap (`line 234`), and use `planet.temperature[i]` (`line 181`).
- **[W4-C3 | CRITICAL] Wire up physical impact craters, fix `3,000×` flux error & add thermal/ocean/crustal coupling (`Impacts.cpp`, `ImpactHistory.cpp`, `ImpactTransport.cpp`):**
  - Remove dead `evaluateImpactRelief` / unused `impactHeatK` OR back crater relief, ejecta, melt sheets, and damage directly in authoritative planetary state (`planet.felsic/basalt/sediment/magmaticCrust/tectonics.damage/surfaceKelvin/surfaceWater`).
  - Fix impactor flux & SFD (`ImpactHistory.cpp:48-83`): use Neukum & Ivanov (1994) chronology ($e^{6.93 t_{\text{age}}}$) with direct Poisson sampling from $N(>D, t)$ (no `sqrt(flux)` compression, no `6.8 / 10 Myr` cap, no `26 km` diameter cap) so Hadean Late Veneer mass and present-day Chicxulub (~1 per 100 Myr) rates match observations; fix `25×` over-frequent live bolides (`ImpactTransport.cpp:61-83`) via Brown et al. (2002).
  - Fix giant-basin excavation (`Impacts.cpp:266`: excavate transient cavity depth so post-Airy-rebound basin depth matches `depthM` instead of `451 m`), add ocean vaporization + melt sheet emplacement + lithospheric damage from major impacts, use local rock density & actual atmospheric scale height $H = RT/(Mg)$ (`Impacts.cpp:71-81`), fix Collins Eq. 17 velocity & airburst $4\pi R^2$ / Mach-stem blast scaling, and couple crater erasure (`ImpactHistory.cpp:99-105`) to actual erosion, sedimentation, `strainRate`, and viscous relaxation.
- **[W4-C4 | CRITICAL] Make volcanic deposits strictly mass-conserving & fix plume thermodynamics (`VolcanicFlow.cpp:142-168`, `VolcanicDeposit.cpp:68-79`, `VolcanicSource.cpp:21, 68-69, 158, 210`, `VolcanicTerrain.cpp:19-20`, `GeoSites.cpp`):**
  - Debit all live volcanic lava/pyroclast/cone volumes from `planet.magmaticCrust` (and track geological volcanic edifices conservatively rather than inventing free mass on top of `column.ground` or flattening 10 km³ cones over 12,500 km² cells). Derive `GeoSite::chamberM3` from actual local `magmaticCrust`.
  - Fix `VolcanicSource.cpp:68-69` to compute explosive `heatWatts` / `vapourKgS` from `eruptionRateKgS` (not total effusive+explosive `denseRate` × magic `0.15`), sample $\rho_{\text{air}}, N, q_{\text{sat}}(T,P)$ from `SpectralAir` (fixing the `360×` stratospheric humidity error on `line 210`), and fix contact metamorphism `heat*heat` time inflation + hardcoded `288 K` / `0.76` / `8e-7` in `VolcanicDeposit.cpp:68-79`.

### W4 Acceptance Criteria
- Adding 10 km of dense basal eclogite (`3490 kg/m³`) produces net **subsidence** (~`-0.58 km` long-wavelength, flexed smoothly), NEVER uplift.
- Subduction zones show asymmetric outer-rise bulge + deep trench + elevated forearc/arc; mountain belts have physically bounded elevation without `+20 km` 1-cell overshoots.
- Lake outlets trap incoming fluvial sediment; fluvial erosion rates match within `< 10%` between L5, L6, and L7.
- Impactor statistics reproduce ~1 Chicxulub-class (`>= 10 km`) impact per ~100 Myr at 4.6 Gyr and realistic Hadean basin-forming bombardment; volcanic deposits conserve global rock/magma ledger identically.

---

## Workstream W5 — Thermal Evolution, Core Cooling, Magma Ocean, Radiation & Tectonic Death

**Primary files:** `@simulation/src/sphere/fn/PlanetHeat.cpp`, `PlanetEvolution.cpp`, `PlanetRadiation.cpp`, `TemperateRadiation.cpp`, `WaterPhase.cpp`, `SphereSurfacePhase.cpp`, `MeltHeat.cpp`, `SphereLid.cpp`, `@simulation/src/astronomy/fn/DeepTime.cpp`

### Findings to Fix
- **[W5-C1 | CRITICAL] Build real core energy balance & fix stagnant-lid tectonic death (`PlanetHeat.cpp:104, 130, 227-235`, `SphereLid.cpp:74`, `LidStrength.cpp:23, 103, 172`):**
  - Replace the infinite uncoupled CMB exponential (`0.020 * exp((4.6e9 - age)/12e9)`, injecting `5.67e30 J` forever!) with an explicit **core thermal reservoir** (`coreKelvin`, `innerCoreRadiusM`, `C_core dT_c/dt = -Q_CMB + L_ic dM_ic/dt`, `Q_CMB` from CMB thermal boundary layer, feeding magnetic dynamo state). Separate crustal radiogenic heat (`~7–8 TW` sequestered in felsic crust) from depleted mantle radiogenics (`~12–13 TW`).
  - Add a physical **mobile-lid → stagnant-lid heat-flow transition** (Solomatov 1995 / Korenaga 2013) so when plates lock up, heat loss transitions cleanly without overheating the mantle back to `2700 K`.
  - Replace hardcoded `PrimordialSolidusK = 1500 K` as the lid base (`SphereLid.cpp:74`, `LidStrength.cpp:103, 172`, `SphereColumnLoad.cpp:53`) with `std::min(PrimordialSolidusK, localMantleKelvin)` so lid conduction stays in equilibrium below `Tp = 1500 K` and lid viscosity stiffens properly as the mantle cools (combined with W2's `η_lid_max >= 100 η_mantle(Tp)`).
- **[W5-C2 | CRITICAL] Eliminate `-141.9 W/m²` OLR cliff, cloud OLR inversion & `surfaceThermalResponse = 1.0` spike (`PlanetHeat.cpp:199-220, 308-313`, `PlanetRadiation.cpp:71-80`, `TemperateRadiation.cpp:14, 44`):**
  - Replace the uncoupled `-16.6 W/m²` cloud LW subtraction (which breaks OLR monotonicity at 250–265 K for `CO₂ >= 1 bar` while keeping `bondAlbedo = 0.30`) with a **coupled SW+LW cloud radiative model**.
  - Unify `temperateLongwave` and `steamLongwave` smoothly across `500–550 K` (including consistent `N₂` background pressure!) so dry `40 bar CO₂` and `400 ppm` atmospheres have **strictly monotonic, continuous OLR** (no `-142 W/m²` or `+1129 W/m²` cliffs).
  - Embed all 10 KT21 stratospheric temperature knots (`TemperateRadiation.cpp:14`) so `T_strat` doesn't clamp at `236.67 K` past `~8.5 Gyr`.
  - Fix `surfaceThermalResponse` (`PlanetHeat.cpp:313`): include atmospheric horizontal heat transport conductance $g_{\text{atm}} \propto \rho c_p u H / R$ in the denominator so a 270-bar steam plateau never produces `±200 K` surface temperature swings (`surfaceThermalResponse = 1.0`).
- **[W5-C3 | CRITICAL] Fix Post-Theia Year 0 Moon distance (`50.5 R⊕` → `~4 R⊕`), day length (`16.9 h` → `~5 h`) & Sun age (`DeepTime.cpp:17-60, 82`, `DeepTime.hpp:8, 23`):**
  - Integrate tidal recession `da/dt ∝ a^(-11/2) / Q(t)` back to the post-Theia near-Roche origin (`~3–5 R⊕`, `~4–5 h` sidereal day) without slope jumps at `0` and `620 Ma`.
  - Fix `PresentAge = 4.60e9 > SunAgeToday = 4.57e9` so the Sun predates the Moon-forming impact (~60–100 Myr older than Earth's post-Theia Year 0), use a smooth stellar evolution track from ZAMS through RGB tip without the 40% slope jump at `9.5 Gyr`, and include RGB orbital expansion $a(t) = a_0 M_{\odot,0} / M_\odot(t)$ in `PlanetHeat.cpp:224`.
- **[W5-H1 | HIGH] Fix magma-ocean lock-up rheology, reversible `magmaOceanClosed` & volatile enthalpy accounting (`PlanetHeat.cpp:82, 107-123, 154-185, 321-346`, `WaterPhase.cpp:63-66, 103-116, 199-231, 278-286`):**
  - Replace the 8th-power `liquidEase` + laminar `Nu = 0.2 Ra^(1/3)` at `1 Pa·s` (6-order-of-magnitude `δ` jump across `1850→1820 K`!) with Costa/Roscoe suspension rheology ($\phi_c = 0.35\text{–}0.40$) + turbulent magma-ocean convection (`Nu ~ 0.089 Ra^(1/3)` or `Ra^(2/7)`).
  - Make `magmaOceanClosed` reversible (so Red Giant remelting reopens volatile partitioning and stops moist H escape), unify threshold at `0.35` (not `0.40`), and allow closure when `planet.mantle.temp.empty()`.
  - Include dissolved mantle H₂O/CO₂ enthalpy in `EnthalpyCurve` (eliminating the `~1.1e28 J` phantom surface heat sink on outgassing), debit mantle reheating/remelting enthalpy when cold crust recycles (`SphereCrust.cpp`, `SphereSubduction.cpp`), separate liquid (`4184`), vapor (`~2000`), and ice (`2100` + `L_f = 334 kJ/kg`) heat capacities, and fix supercritical steam enthalpy above `P_crit`.
  - Add ice sublimation vapor pressure below `273.16 K` (`WaterPhase.cpp:64` currently has a `4,000×` error at `200 K`!) and handle `P < 611.66 Pa` properly in `boilingPointK`.
- **[W5-H2 | HIGH] Fix moist/runaway H escape O₂ mass conservation & cold-trap physics (`PlanetHeat.cpp:458-474`):**
  - Compute escape from Hunten diffusion-limited + solar-XUV energy-limited flux driven by actual tropopause mixing ratio $f_{\text{H}_2\text{O}}(T_{\text{strat}}, P_{\text{total}})$ (not surface `T > 335 K`!), allow hydrodynamic H escape during the XUV-intense Hadean, and **produce stoichiometric `O₂`** (`8/9` of escaped H₂O mass, balanced by magma-ocean/crustal FeO oxidation sinks!).
- **[W5-H3 | HIGH] Fix `MeltHeat.cpp` 2.64× rain-cooling bug, `SphereSurfacePhase.cpp` climate gradient & `SphereRheology.cpp` substep `boundaryM` (`MeltHeat.cpp:41, 91-95, 103-109`, `SphereSurfacePhase.cpp:38-41, 104-106, 204-210`, `PlanetEvolution.cpp:60-61`):**
  - Cap rain liquid heating at `T_boil` (`373.15 K`) before vaporization in `MeltHeat.cpp:95`, use implicit/substepped nonlinear Stefan-Boltzmann radiation instead of frozen `h_rad`, use `exact::log1p` (`line 41`), and fix sub-freezing ice conduction (`lines 103-109`).
  - Use local `planet.temperature[i]` in `SphereSurfacePhase.cpp:204-210`, handle supercritical steam condensation (`line 39`), and evaporate overlying freshwater before denser marine water (`line 104`).

### W5 Acceptance Criteria
- `DeepTime(0)`: Moon at `~3–5 R⊕`, Earth sidereal day `~4–6 h`, Sun age `> 0` (`~0.06–0.10 Gyr`), smooth $C^1$ derivatives across `0..12.17 Gyr`.
- `outgoingLongwave(T)` is continuous and strictly monotonic across `100–2500 K` for `CO₂ ∈ [10⁻⁶, 100 bar]` and `H₂O ∈ [0, 300 bar]`.
- Planet evolves smoothly from post-Theia `~4000 K` magma ocean → `~1600 K` mobile-lid Earth at `4.6 Gyr` → core cooling + inner-core growth → **true stagnant-lid tectonic death** (`u_plate → 0`, `Tp < 1300 K`, rigid thick lid) around `7–10 Gyr` without viscosity inversion or artificial overheating, and cleanly re-melts at the Red Giant tip (`~12 Gyr`).

---

## Workstream W6 — Carbon Cycle, Climate, Oceans, Glaciation & Hydrosphere

**Primary files:** `@simulation/src/sphere/fn/PlanetCarbon.cpp`, `CarbonChemistry.cpp`, `CarbonWeathering.cpp`, `SphereClimate.cpp`, `SphereOcean.cpp`, `SphereMarine.cpp`, `SphereSea.cpp`, `SphereWaterBasins.cpp`, `SphereLake.cpp`, `SpectralAir.cpp`, `WeatherWater.cpp`, `PlanetEvolution.cpp`, `@simulation/src/sphere/constant/Weather.hpp`, `@simulation/src/landscape/fn/Forcing.hpp`

### Findings to Fix
- **[W6-C1 | CRITICAL] Dynamic Bond Albedo, Ice-Albedo Feedback, 100% Sea-Ice Closure & Land Ice Sheets (`PlanetEvolution.cpp:26`, `PlanetHeat.cpp:222-225`, `SphereOcean.cpp:131-148, 381`, `SpherePlanet.hpp`):**
  - Compute `planet.state.bondAlbedo` physically every step from area-weighted magma fraction (`~0.10`), ocean/land surface, sea-ice & snow cover (`~0.62–0.75`), and cloud fraction — restoring CHILI magma-ocean albedo AND Budyko-Sellers **Snowball Earth bistability**!
  - Fix `SphereOcean.cpp:134, 381`: `oceanIceCover` must reach **`1.0` (100%)** when `sst <= tFreeze` (and `0.0` above `tFreeze`, not freezing at `+2.2 °C`!), derived from surface heat deficit.
  - Add a conserved `iceSheetWater` reservoir in `SphereLedger` (continental snowpack accumulation/ablation + glacial-eustatic sea-level coupling + snow albedo in `SpectralAir.cpp:302`).
- **[W6-C2 | CRITICAL] Fix inverted runoff–temperature feedback (`SphereClimate.cpp:263-290`, `Forcing.hpp:51-63`):**
  - Scale `planet.precipitation[i]` physically with Clausius–Clapeyron moisture availability (`~+2–3%/K` global energy-budget scaling + local SST/humidity) and replace the hardcoded `clamp(0.25 + 0.035*T_C, 0.05, 1.6)` PET with energy-limited Priestley-Taylor/Penman scaling, restoring positive Walker-Hays-Kasting runoff feedback!
  - Scale Hadley cell width with rotation rate $\phi_H \propto \Omega^{-1/2}$ (Held & Hou 1980, shrinking during Earth's 5–12 h early day), align zonal/meridional belt latitudes, use `siderealDay` consistently for Coriolis (`SpherePlanet.cpp:285`), harmonize land vs ocean meridional temperature spans, and use salinity-dependent `tFreeze(S)` (`SphereClimate.cpp:337, 384`).
- **[W6-C3 | CRITICAL] Fix 7–40× step-size continental weathering bug, immortal seafloor sink & carbonate chemistry (`CarbonWeathering.cpp:48-68, 92-93, 143-167`, `PlanetCarbon.cpp:40-73, 91-110, 155-240`, `CarbonChemistry.cpp:38-62, 115-147`, `SphereSubduction.cpp:224-226, 792-797`):**
  - Bound continental weathering supply by **actual erosion/exhumation rate** $\dot{E}\chi_{\text{Ca}}$ (Foley 2015 Eq. 11) instead of resetting a static 20 m column every substep (`7–40×` dt-dependent inflation!).
  - Drive seafloor weathering from actual `planet.state.ridgeMagmaKm3Yr` with lower bound **`0.0`** (dies cleanly at tectonic death, not floored at `0.20` / `1.6 Tmol/yr`!), and remove the unphysical `-85%` sea-ice damping on abyssal hydrothermal circulation (`CarbonWeathering.cpp:143`).
  - Replace instantaneous global $\Omega = 1$ dissolution of all crustal `carbonateMol` with kinetic precipitation $P = k_p(\Omega - 1)^n$ (separating reactive marine surface carbonate from buried continental shelf limestones), gate air-sea gas exchange by `(1 - seaIceCover)`, include `Mg²⁺` & charge-balanced alkalinity, update climate temperature across carbon substeps, fix retrograde calcite $K_{sp}$ above `90 °C`, use seawater-scale $pK_w^*$ consistent with Millero (2006), and add high-T thermal decarbonation (`> 900 K`).
  - Add real-gas $\text{CO}_2$ fugacity $\phi_{\text{CO}_2}(P,T)$ to basalt solubility (`PlanetCarbon.cpp:155-162`, fixing turnover/drop above `0.53 GPa`), align magma-ocean equilibrating rock mass with the oxidized `0.166` upper-mantle share (`PlanetCarbon.cpp:32, 91-110`), and eliminate the silent `max(0.0, ...)` conservation clamp in `SphereSubduction.cpp:794`.
- **[W6-C4 | CRITICAL] Replace procedural-noise `SpectralAir` & 45 °C moisture clamp with real atmospheric physics (`SpectralAir.cpp:180-184, 273-355, 403-478`, `Weather.hpp:13-22`):**
  - Replace linearized `radEq` (`236 + 0.115*absorbed`, clamped `210..325 K`) with Stefan-Boltzmann / `planetLongwave` balance and pressure-dependent thermal inertia $\tau = c_p P / (g \cdot 4\sigma T^3)$.
  - Replace hardcoded `sin(3 lon)` jet + `5.6e-5` 3D procedural noise (`35×` stronger than baroclinic $\nabla T$) with actual baroclinic instability driven by resolved $\nabla T$ and $\Omega$.
  - Derive scale height $H = R T / (M g)$, moist adiabatic lapse rate $\Gamma_m$, and IAPWS column vapor capacity without the `45 °C` ceiling (`Weather.hpp:19-22`).
  - Fix `SpectralAir` water ledger: deduct `planet.ledger.escapedWater`, stop teleporting endorheic / ocean-free land runoff into `oceanMassKg`, and remove the `54%` RH land evapotranspiration ceiling (`line 415`).
- **[W6-H1 | HIGH] Fix ocean circulation, conserved salinity & basin water conservation (`PlanetEvolution.cpp:28-33, 65-70`, `SphereOcean.cpp:20-30, 169, 266, 301-366`, `SphereSea.cpp:429`, `SphereMarine.cpp:119-136`, `SphereWaterBasins.cpp:341`, `SphereLake.cpp:407`):**
  - Replace non-conservative exponential `salinity` (and dead `felsicMaturity = 0`) with a conserved dissolved salt mass inventory (`salinity = saltMass / marineVolume`, concentrating properly when oceans evaporate!). Either evolve `oxygenBar`/`marineBio`/`landFlora`/`pelagicChalk` physically or remove dead stubs and update docs.
  - Fix `SphereOcean.cpp`: use actual $\rho_{\text{air}}(P,T)$, $\rho_w(T,S)$, realistic thermocline depth (`500–800 m`, not `100 m`), basin-relative thermohaline overturning (not hardcoded `285 K` threshold!), real ice-albedo radiative SST cooling (not `-3.5 * ice`), salt-conserving `E - P` salinity, global mean SST conservation when poles freeze, and residual-checked gyre convergence.
  - Fix discarded `rem` volume in `SphereSea.cpp:429`, validate before mutating `marineCellM3` in `SphereMarine.cpp:119-136`, track lake salinity mass instead of binary `seawater |=` (`SphereWaterBasins.cpp:341`), and allow receding lakes to split at saddles whenever `inflow < evaporation` (`SphereLake.cpp:407`).

### W6 Acceptance Criteria
- Decreasing solar luminosity or $\text{CO}_2$ triggers genuine Budyko-Sellers **Snowball Earth** with `seaIce == 1.0`, `bondAlbedo ~ 0.60–0.65`, and volcanic $\text{CO}_2$ buildup deglaciates cleanly (without buried limestone instantaneously neutralizing atmospheric $\text{CO}_2$).
- Continental weathering rates agree within `< 5%` across `dt = 0.025 Myr`, `0.5 Myr`, and `3.5 Myr`; warming `10 → 35 °C` **increases** global runoff & weathering.
- At tectonic death (`ridgeMagmaKm3Yr == 0`), seafloor basalt carbonation drops to `0.0`.
- Evaporating 90% of ocean volume concentrates `planet.salinity` by `~10×`; zero silent water loss across `SphereSea` / `SphereMarine` / `SpectralAir`.

---

## Workstream W7 — Documentation, Cross-Owner Contracts & Credits Sync

- Fix `docs/simulation/sphere-surface.md:7` (164–176 bar actual seeded CO₂ vs documented 80–105 bar; 3.5 Myr single pass vs documented 1.25 Myr substeps; `oceanIceCover <= 0.9167` vs documented 100% fetch cutoff).
- Fix `docs/credits/planet.md:388, 414, 642, 647` (CHILI `0.10` magma-ocean albedo; Hunten vs Watson XUV escape citation; remove or implement Kenrick & Crane / Morris / Bown credits claimed for permanently-zero `landFlora`/`pelagicChalk`).
- Add missing citations in `docs/credits/atmosphere.md` for Bolton (1980) Magnus formula & U.S. Standard Atmosphere constants (or once replaced by IAPWS / gas-law derivations, credit those).
- Clean stale *"Electron"* and TypeScript `@game/src/...` paths in `docs/simulation.md:5` and `docs/credits.md:67-81`.
- Move crustal `geotherm` & `digFloor` computation out of `SphereClimate.cpp:295-302` into the crustal/thermal owner.
- Credit every newly adopted physical model (Solomatov 1995, Hager 1984, Rudi et al. 2020, Leopold & Maddock 1953, Parker et al. 1986, Giordano et al. 2008, Kerrick & Connolly 2001, Held & Hou 1980, Brown et al. 2002, etc.) in `docs/credits.md` in the same PR that uses it.

---

## Consolidated Register of Hardcoded / Magic Constants to Replace with Physics

| Subsystem | File : Line | Magic Constant / Expression | First-Principles Replacement |
|---|---|---|---|
| **Astronomy** | `DeepTime.cpp:17-22, 36-45` | Linear `1.24 cm/yr` to `t=0`; Gough past `4.57 Gyr`; fixed `1 AU` | Tidal ODE `da/dt ∝ a^(-11/2)/Q(t)` to `~4 R⊕`; continuous ZAMS→RGB stellar track + `a ∝ 1/M☉` |
| **Thermal / Core** | `PlanetHeat.cpp:227-235` | `cmb = 0.020 * exp((4.6e9 - age)/12e9)` | Explicit core reservoir `C_core dT_c/dt = -Q_CMB + L_ic dM_ic/dt` + separate crustal vs mantle U/Th/K |
| **Thermal / Magma** | `PlanetHeat.cpp:122, 340-344, 325` | `(melt-0.35)/0.15`, `1-(1-t)^8`, `logVisc→0`, `stiff=0.4` | Costa/Roscoe suspension viscosity (`φ_c = 0.35`) + turbulent magma-ocean `Nu(Ra)` |
| **Thermal / Phase** | `PlanetHeat.cpp:154-155, 210-218, 458-465` | `c_p=3000/1000`, `CloudLW=16.6`, `T>335/45`, `1.8e-9` | Separate liquid/vapor/ice `c_p` + `L_f`; coupled SW+LW clouds; Hunten + XUV escape from tropopause `f_H2O` + O₂ |
| **Thermal / Lid** | `SphereLid.cpp:74`, `LidStrength.cpp:103, 172` | Hardcoded `PrimordialSolidusK = 1500 K` | `std::min(PrimordialSolidusK, localMantleKelvin)` |
| **Mantle** | `SphereMantle.cpp:25, 227-230, 280-301, 316-317` | `320 K`, `AmpByL[19]`, `1.18`, `Ra/Ra_c=2.8`, `0.14`, `180 K`, `120 K/85 Myr`, `0.25*u_m + 0.35*u_p` | 2-layer viscosity Stokes + `Ra(t)` spectrum; `ΔT_BL(t)` scaling; slab enthalpy deficit deposited down-dip; Helmholtz toroidal plate advection only |
| **Mantle** | `Mantle.hpp:6`, `MantleMelting.cpp:23`, `SphereTectonics.cpp:56` | `0.04 m/yr`, `4 GPa (123.6 km)`, `area * 12 km` | Stokes velocity from buoyancy; `>= 8–10 GPa` solidus/liquidus; physical slab enthalpy deficit |
| **Plates / Faults** | `LidStrength.cpp:23, 27, 94-98, 164-173` | `MaxVisc=3.2e23`, `BrittleCap=50 km`, `0.55` craton damage shield, `20x/2.5x/99x/0.90`, `1350 K`, `160 Myr` | `η_max >= 100 η_mantle(Tp)`; Peierls plasticity + crustal quartz/feldspar rheology; Bercovici-Ricard grain-size/plastic-work damage (`10³–10⁵×`) with no craton floor |
| **Plates / Forces** | `SphereRheology.cpp:103, 108, 214-215, 220, 242-244, 326, 535` | `0.40`, `0.18/0.028`, `0.55..1.35`, `*0.55` brake, `0.85` donor dmg, `0.12 m/yr`, `3.5e12`, `0.14 g`, `SolveBudget=6`, `0.12` | Local hydration friction (`~0.15–0.30` intact + Anderson extensional factor); asthenosphere channel drag; inter-plate megathrust weakening; `η_m`-scaled slab resistance; Anderson/Newton solver |
| **Crust / Cratons** | `SphereRheology.cpp:166`, `SphereCrust.cpp:106, 138, 168-169`, `SphereColumnLoad.cpp:60-64, 94-100` | 5 inconsistent `felsicM` ramps (`8, 14, 15, 16, 32 km`), `1.15 GPa`, `0.008`, `205 km`, `7.5`, `1212 K` | Single advected depleted-keel/craton state; unified eclogite P–T ramp & amphibolite H₂O curve; exact `∂G/∂ln h_c` restoring stiffness |
| **Crust / Magma** | `SphereCrustTransport.cpp:237-241`, `SphereHeatPipes.cpp:194-195, 326, 380-405, 568`, `DikeAscent.cpp:21, 25`, `SphereMeltSupply.cpp:58-67, 92, 118` | `3500/5000/6000/0.45`, `max(0.08, q)`, `arcRoof=2 km`, MASH ramps, `270 Pa·s`, `1e11 s`, `0.99*adiabat`, `contCover 4–16 km` | Receiver-bounded limiter; buoyancy-driven plume flux (no `0.08` floor); full-column Giordano (2008) / Lister (1994) dike ascent; real wedge geotherm & rift melting |
| **Subduction** | `SphereSubduction.cpp:117-119, 207-208, 219, 282, 415, 531`, `Crust.hpp:16` | `20 MPa`, `0.25`, `0.97`, `0.96/0.92`, `24 Myr`, `220 km`, `22 km`, `0.80`, fixed `23.7°` dip | Elastic bending moment from `Te`; P–T dehydration; `660 km/v_sub` + `η_m` transit; flexural `α`; dynamic dip (Lallemand et al. 2005) |
| **Surface / Flexure** | `SphereSurface.cpp:21, 41, 236-240, 259` | `-5800 m`, `9.81`, `200 km`, `420 kg/m³`, `5500 m`, `min(30 km, 0.26*lid)` | Hydrostatic datum; submarine `(ρ_m - ρ_w)g`; flexural `π α` & real slab excess; Burov-Diament `Te(T, H_crust, dmg)` |
| **Erosion** | `SphereRivers.cpp:269-270, 291-312, 407-493`, `Fluvial.hpp:5, 9`, `SphereCoast.cpp:147`, `Waves.hpp:44-45` | Cell-width `Q*L/A`, `FluvialSettling=1.85`, turbidity `hop<12` / `0.14` / `0.004`, `PlatformShelter=0.25`, `Quarry=0.02` | Hydraulic width `W_c ∝ Q^0.5` + Manning depth + material erodibility; Parker (1986) turbidity runout; `BedFriction` platform damping + Sunamura force ratio |
| **Impacts / Volc.** | `ImpactHistory.cpp:51-70, 101-103`, `Impacts.cpp:75, 143, 266`, `ImpactTransport.cpp:61-77`, `VolcanicSource.cpp:21, 68, 158, 210`, `VolcanicDeposit.cpp:15, 72-77` | `420/4.6/110`, `26 km` cap, `3200 m` exc, `1.8e9*rKm`, `0.15` heat, `0.018` humidity, `0.76` effusivity | Neukum-Ivanov (1994) & Brown (2002) Poisson rates; transient-cavity depth; physical erasure; `SpectralAir` `ρ, N, q_sat`; analytical thermal effusivity |
| **Climate / Carbon** | `PlanetEvolution.cpp:26, 66-69`, `CarbonWeathering.cpp:23, 49, 92-93, 143`, `PlanetCarbon.cpp:158, 181`, `SphereClimate.cpp:53-62, 258-290`, `SphereOcean.cpp:20-23, 134, 301-366`, `SpectralAir.cpp:275-321`, `Weather.hpp:13-22`, `Forcing.hpp:52` | Fixed `albedo=0.30`, non-conservative `salinity`, static `20 m` rock, `spreadScale>=0.20`, `iceDamp`, ideal-gas `P`, fixed 3-cell wind, `GyreDepth=100 m`, `285 K` AMOC, `91.7%` ice cap, `5.6e-5` cyclone noise, `45 °C` vapor cap | Dynamic Bond albedo; conserved salt mass; Foley (2015) erosion supply; `ridgeMagmaKm3Yr` (floor `0`); CO₂ fugacity `φ(P,T)`; Held-Hou `φ_H(Ω)`; Clausius-Clapeyron precip + Priestley-Taylor PET; `500–800 m` thermocline; `100%` sea ice; baroclinic instability + IAPWS column capacity |
