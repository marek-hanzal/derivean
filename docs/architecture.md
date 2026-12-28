# DeRivean architecture

DeRivean is a standalone C++23 desktop voxel physics sandbox shipping as a single self-contained native binary (`DeRivean.app` on macOS arm64, `DeRivean.exe` on Windows x64) with zero non-system runtime dependencies and zero Boost dependencies.

## Module ownership

DeRivean uses a strict 6-module linear dependency stack with zero cycles:

`@core` ← `@world` ← `@simulation` ← `@engine` ← `@render` ← `@app`

| Module | Ownership and active responsibilities |
| --- | --- |
| [@core](../@core) | **Frozen bedrock.** Zero-dependency C++23 infrastructure: reusable multi-threaded `WorkQueue` (`work-queue`), OS thread quality-of-service hints (`threading`), 3D double vectors & spherical geometry (`vector`), and Knuth TwoSum compensated arithmetic (`arithmetic`). Zero includes from upward modules and zero third-party packages. |
| [@world](../@world) | **Frozen bedrock.** Authoritative spherical planetary geometry and scalar matter utilities: Lloyd-relaxed Spherical Centroidal Voronoi Tessellation (`voronoi-sphere`) with Delaunay walk location, and Neumaier compensated accumulation, component mass records, and planetary surface references (`matter`). Zero named geological entities and zero third-party packages. |
| [@simulation](../@simulation) | Authoritative CPU physical laws on the 2D spherical Voronoi `PlanetColumns` state (`planet-columns`, `planet-evolution`): authoritative layered crustal stratigraphy & conserved pore fluid (`column-stratigraphy`), column thermal & core evolution (`column-thermal`), 2D spherical upper-mantle poloidal convection (`column-mantle`), visco-plastic lithospheric plate tectonics & damage (`column-tectonics`, `column-fracture`), spherical elastic flexure (`column-flexure`), coupled volatile/atmosphere & escape (`atmosphere-state`, `column-atmosphere`), global Eulerian climate heat/moisture transport (`column-climate`), disconnected-basin hydrosphere, sea ice & ocean wind waves (`column-hydrosphere`), biogeochemistry, pedogenic soil, terrestrial flora & biogenic reefs (`column-biosphere`), fluvial/glacial/coastal surface erosion & aeolian transport (`column-erosion`, `column-aeolian`), deterministic bolide bombardment & crater catalogs (`crustal-impacts`, `column-impacts`), universal data-driven equations of state (`thermodynamics`), melt/creep rheology (`rheology`), spherical geometric multigrid solvers (`spherical-multigrid`), shallow-water surface flow (`surface-flow`), causal history ledger (`history`), blackbody radiance (`material`), exact rational `ExactSeconds` / `SampleTime` (`sample-time`, `time`), double-double & math utilities (`double-double`, `math`), gravitational constant (`gravity`), and reference Earth–Sun–Moon astronomy, tidal spin, eclipses, and calendars (`astronomy`, `solar-orbit`, `lunar-orbit`, `tidal-orbit`, `kepler-orbit`, `solar-corona`, `solar-eclipse`, `lunar-eclipse`, `lunar-observation`, `geography`, `chronology`, `planet-chronology`, `planet-horizon`, `planet-calendar`, `solar-calendar`). |
| [@engine](../@engine) | Simulation runtime, views, diagnostics, and 3D surface exploration: background `PlanetRun` / `RunController` (`planet-run`), bounded interactive & shared utility worker pools (`worker-pool`), interval balance tracking (`planet-interval`, `planet-diagnostics`), CPU inspection views (`planet-view`), points of interest (`planet-poi`), orbital/surface cameras (`camera`), real-time local surface time (`live-surface-time`), live surface-session hazard coupling, sky/ground readings & time transitions (`surface-session`), persistent regional shallow-water tiles (`surface-flow-patch`), live bolide entry & seismic mechanics (`surface-bolides`, `seismic-mechanics`), ballistic ejecta & deposited voxels (`ballistic-voxels`, `deposited-voxel-grid`), regional landscape & multiscale `SurfaceRelief` synthesis (`regional-landscape`, `surface-relief`), volumetric 3D layered terrain with Dual Contouring (`surface-volumetric-terrain`, `dual-contouring`), adaptive `SurfaceChunkStream` (`surface-chart`, `surface-chunk-stream`, `surface-destination`), Jolt double-precision collision tiles, and player ground/flight physics (`surface-collision-tile`, `surface-player-collision`, `surface-explorer`, `surface-flight-speed`, `jolt`). |
| [@render](../@render) | Pure C++23 SDL_GPU + Slang hardware renderer (compile-time Metal/DXIL compilation embedded via C23 `#embed`): GPU device & swapchain lifecycle (`device`, `resource`), orbital thermal/daylight globe, tile streaming & 2:1 flat equirectangular map (`thermal-globe`, `globe-tiles`, `planet-surface-map`, `globe-axis`, `surface-location-marker`), procedural `space-sky` with optical Sun, coronal volume, starfield, eclipses, and atmospheric optics (`space-sky`, `coronal-density-texture`, `eclipse-light`, `lighting`, `world`), and reversed-Z 3D local terrain & volumetric rendering with cascaded shadows, screen-space occlusion, HDR bloom, clipmaps, micro-detail textures, and parallel `core::WorkQueue` chunk packing (`planet-surface`, `regional-surface-geometry`, `surface-chunk-cache`, `surface-clipmap`, `surface-detail-textures`, `surface-volumetric-terrain`, `cascade-shadows`, `screen-space-occlusion`, `hdr-bloom`). |
| [@app](../@app) | Desktop entry point (`main.cpp`), SDL3 window/event loop (`desktop`), shared `PlanetControl` coordinator (`planet`), RmlUi HUD & keyboard/pointer controls (`ui`, `input`), asynchronous PNG frame capture (`frame-capture`), local Unix/Winsock MCP socket server & stdio bridges (`mcp`, `mcp-socket`), and embedded application resources (`resource`). |

## Frozen bedrock and v6 simulation contracts

1. **Frozen Bedrock (`@core` and `@world`):** `@core` and `@world` are frozen foundation libraries. Do not modify them during physics, rendering, or gameplay tasks unless explicitly approved with concrete justification.
2. **100% Data-Driven Materials:** Conserved chemical and mineralogical constituent mass fields in data schemas (e.g., `maficSilicate`, `felsicSilicate`, `carbonateCarbonDioxide`, `evaporite`, `surfaceIron`) and uniform data-driven solid/pore-fluid property rows are permitted. Never write hardcoded per-material C++ or Slang physics branches (no `if (isBasalt)`, `if (isIron)`, `if (isLava)`, `if (isWater)`, no bespoke per-chemical EOS or shader paths). Materials are data rows of physical and optical properties evaluated by uniform general laws.
3. **Zero Named Geological Entities in Physics:** Never introduce named geological entity structs, enums, filenames, helper functions, or simulation branches (`SandstoneCity`, `Canyon`, `Volcano`/`Volcanic`, `FaultScarp`, `RockBridge`, `TectonicPlate`, `Lava`, `Ocean`, `River`, `Mountain`, `Biome`) in physics or continuum solvers. Every macroscopic feature is an emergent projection of conserved matter state and derived continuous physical properties.
4. **Isolated Worktree Workflow:** Execute implementation work in an isolated git worktree under `.out/worktrees/<task>` branched from local `main`, verify all checks there, fast-forward merge into local `main`, and delete the temporary worktree and branch so local `main` stays clean, buildable, and playable at all times.

## Desktop lifecycle

[`main.cpp`](../@app/src/main.cpp) validates command-line arguments before starting local control or opening a window. The game starts cleanly on the Home screen without an active planet. **Play** or **Enter** initializes the [default configuration](../@engine/src/planet-run/schema/Configuration.hpp) (seed `42`, subdivision level `6` with 40,962 spherical Voronoi columns, 4,568 Deep Time steps of 1 Myr each) paused at step zero with solar daylight enabled by default and displays the free 360-degree trackball globe at a 32-degree orbital telephoto field of view.

**Custom planet** opens the setup form for `seed`, compositional `mixingAmplitude`, Deep Time `stepCount`, and `targetStep`; programmatic callers and local MCP additionally configure `surfaceRefinements`, `massKilograms`, `ironMassFraction`, `potentialTemperatureKelvin`, `enableAtmosphere`, and `enableBiosphere` on [`Configuration`](../@engine/src/planet-run/schema/Configuration.hpp). From orbital view, clicking or double-clicking the planet selects or lands on a site, **Tab** toggles the cover-fit 2:1 equirectangular flat map, **I** toggles the inspector, **F1** toggles controls help, and **Esc** closes overlays or opens the Home menu.

### Run and view ownership

[`runDesktop`](../@app/src/desktop/fn/RunDesktop.cpp) serializes player input and local MCP commands on the desktop thread through one [`PlanetControl`](../@app/src/planet/service/PlanetControl.hpp). Its engine run ([`RunController`](../@engine/src/planet-run/service/RunController.hpp), [`PlanetModel`](../@engine/src/planet-run/fn/PlanetModel.cpp)) initializes the SCVT Voronoi grid and 2D Structure-of-Arrays [`PlanetColumns`](../@simulation/src/planet-columns/schema/PlanetColumns.hpp) state and advances toward the requested target on a background worker using `core::WorkQueue`. No camera, query, redraw, or wait advances physical time. The game keeps showing the last committed snapshot while a calculation runs.

An invalid start preserves the existing run, camera, and selection. Until a new run publishes its first complete snapshot, `worldAvailable` is false and no measurements or clock are exposed. A step failure retains the last complete snapshot. Relative jumps require a paused boundary; local MCP commands supply the run identity and revision they observed.

### Frame ownership

- The CPU view (`@engine/src/planet-view`) borrows the committed [`PlanetColumns`](../@simulation/src/planet-columns/schema/PlanetColumns.hpp), column balance, and surface reference from one retained [`Snapshot`](../@engine/src/planet-run/schema/Snapshot.hpp). A [`PlanetFrame`](../@app/src/planet/schema/PlanetFrame.hpp) binds camera state, view mode (orbital globe, 2:1 flat map, or 3D local surface), selection reading, and inspector visibility to that exact snapshot.
- [`drawDesktop`](../@app/src/desktop/fn/DrawDesktop.cpp) reuses the prepared frame until snapshot, run status, view, surface state, or drawable layout changes. The globe, 2:1 flat map, or 3D surface and RmlUi overlay render into the same offscreen texture before presentation and optional PNG capture. Only a complete submission publishes the submitted handle.

### Local terrain view

Landing on a planetary site opens the 3D local surface view anchored at the chosen surface direction. `SurfaceExplorer` manages first-person grounded walking (with Jolt double-precision collision tiles via `SurfacePlayerCollision`), flight mode with altitude-scaled cruise speed (`SurfaceFlightSpeed`), flashlight lighting (`F`), and continuous surface coordinates across regional `SurfaceRelief` and 3D volumetric layered terrain (`surface-volumetric-terrain`, `dual-contouring`). `SurfaceChunkStream` maintains a quadtree of surface chunks around the player and `PlanetSurfaceRenderer` packs chunk GPU buffers in parallel using `core::WorkQueue` with bit-for-bit deterministic output order. Returning to orbit or replacing the run discards local surface state cleanly without mutating committed simulation matter.

## MCP control

Run `mise run play` for the regular game or `mise run inspect` for the desktop inspector. Both enable local [MCP](credits.md#third-party-libraries--fonts). The binary itself requires `--mcp` to listen. The client can connect, disconnect, and reconnect without owning the window.

In a trusted checkout, `mise run mcp` runs the local stdio bridge (`@app/tools/derivean_mcp.py`). Call `game_instances` to discover live process IDs and unique instance names, then pass the chosen `instance` to `game_call`. For other stdio hosts, use `python3 @app/tools/mcp_bridge.py --list` or `--pid <pid>`. All connections use newline-delimited UTF-8 JSON-RPC over a private local socket (macOS `/tmp/derivean-<uid>-<pid>-<random>/mcp.sock` with peer identity verification; Windows AF_UNIX under `%LOCALAPPDATA%\derivean-<pid>-<random>`). There is no network listener.

`derivean --mcp --headless` opens no window and initializes video/GPU lazily on the first screenshot request. Discover supported calls with `tools/list`. `game_screenshot` returns an absolute local PNG path; open it before reading state. Pair queries, state, and screenshots by `runIdentity`, `revision`, `step`, `mode`, and exact elapsed seconds.

## HUD GPU uploads

RmlUi geometry and textures retain their source bytes until the command buffer containing their copy pass is submitted. If staging fails, the HUD draws resident resources and retries pending uploads on a later frame; failed allocations invalidate capture and rebuild font resources cleanly on retry. Deferred releases keep resources referenced by an in-flight frame alive through submission or cancellation.

## CPU simulation contract

Physical state belongs to C++ on the CPU. Derive observations, collisions, and rendered surfaces from the same committed state. Verify replay, independent analytic expectations, controlled perturbations, and physical balances. Measure the actual workload before optimizing.

### Causality and time

Derive each change from valid physical state, boundary conditions, or an explicit physical input with an effective simulation time. Use randomness only to initialize physical conditions. Fix seed, planetary parameters, Voronoi subdivision level, main step count, and accuracy rules at run creation. Keep frame duration and machine speed out of physical decisions.

Require bitwise reproducible physical state and continuation on the same supported platform with the same simulation version, run configuration, timed physical inputs, and ordered sequence of physical root intervals. Preserve bitwise equality across worker count or work order, machine speed, camera and UI use, passive MCP reads, and pauses. In Deep Time, `+5` and five `+1` steps traverse the same five physical root intervals and must produce bitwise-identical state. In Day Time, each `game_advance_day_time` supplies one exact rational physical root interval (`ExactSeconds` in [`ExactSeconds.hpp`](../@simulation/src/sample-time/schema/ExactSeconds.hpp)) scheduled via [`SampleTimeOperations.hpp`](../@simulation/src/sample-time/fn/SampleTimeOperations.hpp) and [`computeBoundary`](../@engine/src/planet-run/fn/ComputeBoundary.hpp).

### Physical balances

Declare the system boundary, reference frame, and origin for angular momentum. Account for mass by conserved constituent, total energy including kinetic and internal energy, linear momentum, and angular momentum, including external fluxes, sources, and work. Check both physically distinct subintervals and the complete interval. Derive tolerances from numerical error and physical scales in SI units; reject the entire candidate and retain the last valid committed state when any required balance fails.

### Numerical findings

Aim for physically credible planetary and terrain evolution at reasonable cost. Assess errors in physical units at the local scale of the process. Measure or bound drift over the relevant duration using the actual frequency, sign, and persistence of contributions. Separate model uncertainty from numerical error and weigh the physical benefit of refinement against time and memory costs. The 0.125 m local voxel grid is a projection only and sets no physical tolerance.

A numerical blocker requires a reproduction or proof that the error causes instability, significant cumulative drift, violation of a justified balance, physically incorrect motion, creation or loss of matter, failure to advance within the supported regime, or a material change to terrain in a supported run. Document representation error alone as an advisory limit. Never relax tolerances across the board or discard small contributions. Causality, bitwise replay on the same platform, and rejection of unbalanced steps remain mandatory.

### Authoritative 2D spherical Voronoi column state

Planetary matter and energy live in the flat Structure-of-Arrays [`PlanetColumns`](../@simulation/src/planet-columns/schema/PlanetColumns.hpp) carried over a shared [`VoronoiSphereGrid`](../@world/src/voronoi-sphere/schema/VoronoiSphereGrid.hpp) plus the central [`PlanetCoreReservoir`](../@simulation/src/planet-columns/schema/PlanetCoreReservoir.hpp) and global volatile reservoir [`PlanetAtmosphereState`](../@simulation/src/atmosphere-state/schema/PlanetAtmosphereState.hpp). Per-column fields track:

- **Thermal & magma state:** mantle mass, temperature, internal energy, surface temperature, surface/basal heat fluxes, lithosphere thickness, and surface melt fraction.
- **Conserved crustal stratigraphy & rock-cycle sub-partitions:** authoritative SoA [`ColumnStratigraphyState`](../@simulation/src/column-stratigraphy/schema/ColumnStratigraphyState.hpp) (up to 16 Moho-to-surface conserved horizons storing mafic/felsic silicates, coarse/fine clastics, carbonate CO₂, evaporite, surface iron, conserved crustal pore fluid, dissolved reactive solutes, porosity, cementation, brittle damage, fabric, and basal unconformities) synchronized into hot derived 2D aggregates (basalt, felsic, surface iron, crustal pore fluid, total thickness, Airy elevation, layered hydrostatic GPE moment, serial crustal thermal resistance, and exposed-surface masks), plus surface water/ice masses, cratonic keel thickness, crust temperature/internal energy/age, soil regolith, biogenic carbonate sub-partition, volcanic edifice thicknesses, glacial erosion depth, and terrestrial vegetation carbon.
- **Derived elevation & flexural mechanics:** Airy + Pratt isostatic elevation (`ColumnIsostasy`), elastic flexural deflection (`column-flexure`), mantle buoyancy/velocity, lithospheric plate velocity, strain rate, brittle damage, fabric, and slab-pull loads.
- **Impact catalog & cumulative conservation ledgers:** deterministic sub-resolution macro crater catalog and mesoscale fluence (`ImpactCraterCatalog`), plus compensated cumulative radiated, solar, radiogenic, and bolide ledgers.
- **Data-driven material equations of state (`@simulation/src/thermodynamics`):** uniform Simon–Glatzel melting curves, Anderson–Grüneisen Murnaghan compressible density, specific internal energy, and Katz et al. hydrous solidus depression tables. See [thermodynamics](thermodynamics.md).

### CPU sample execution

The game and whole-planet experiments initialize step zero via [`initializePlanetColumns`](../@simulation/src/planet-evolution/fn/InitializePlanetEvolution.cpp) and advance each physical interval via [`advancePlanetColumns`](../@simulation/src/planet-evolution/fn/AdvancePlanetColumns.cpp). The simulation owns the operator order and physical continuation; the engine owns scheduling and atomic publication.

#### Operator pipeline and publication

1. [`computeBoundary`](../@engine/src/planet-run/fn/ComputeBoundary.hpp) prepares one exact `SampleTime` transition. Changing between Deep Time and Day Time preserves physical state. For a physical step, [`PlanetModel`](../@engine/src/planet-run/fn/PlanetModel.cpp) validates the transition against the retained snapshot and passes the `PhysicalInterval` to `advancePlanetColumns`.
2. `advancePlanetColumns` validates the committed `PlanetColumns` state and partitions the interval into cooling-regime substeps (`EvaluatePlanetCoolingRegime`). Within each substep:
   - **Pre-generated deterministic bolide stream & first thermal half:** [`advanceSubstepThermalAndBolides`](../@simulation/src/planet-evolution/fn/AdvanceSubstepThermalAndBolides.cpp) advances thermal cooling, radiative exchange, and bolide impacts across the first half of the substep (with exact arrival-time ordering).
   - **Upper-mantle convection (`column-mantle`):** 2D spherical poloidal convection, basal traction, and conservative horizontal mantle heat transport.
   - **Isostasy & visco-plastic plate tectonics (`planet-columns`, `column-tectonics`, `column-fracture`):** refreshes Airy + Pratt elevation (with asthenospheric relaxation retention on short substeps) and evolves lithospheric velocity, damage, subduction, differentiation, and resurfacing.
   - **Surface evolution ([`advanceSubstepSurfaceEvolution`](../@simulation/src/planet-evolution/fn/AdvanceSubstepSurfaceEvolution.cpp)):** runs coupled atmosphere & weathering (`column-atmosphere`), hydrologic precipitation–evaporation, disconnected-basin Fill-Spill-Merge, and sea ice (`column-hydrosphere`, `column-climate`), biogeochemistry, soil, flora & biogenic reefs (`column-biosphere`), conservative fluvial/glacial/coastal erosion (`column-erosion`), and aeolian wind transport & crater abrasion (`column-aeolian`).
   - **Impact catalog advection & second thermal half:** RK2 semi-Lagrangian crater advection and relaxation (`column-impacts`), followed by the second thermal half and parity synchronization.
   - **Final isostasy, elastic flexure & post-flexure basin leveling:** recomputes isostatic elevation, solves spherical elastic lithospheric flexure (`column-flexure` via `spherical-multigrid`), and re-levels basins over newly flexed topography (`column-hydrosphere`).
3. [`verifyPlanetColumnStepFromBalance`](../@simulation/src/planet-columns/fn/VerifyPlanetColumnStep.cpp) checks each physically distinct subinterval and the complete interval for exact constituent mass conservation, bolide kinetic-energy/momentum partition, and internal energy closure. Any violation rejects the candidate step and retains the last valid committed snapshot.
4. `recordPlanetStepHistoryEvents` stages causal events into [`CausalHistoryLedger`](../@simulation/src/history/service/CausalHistoryLedger.hpp). [`RunController`](../@engine/src/planet-run/service/RunController.hpp) commits the snapshot, surface reference, interval summary, and candidate history atomically under the run lock. Cancellation, rejected balances, failure, or supersession leave no partial publication.

#### Work queue

[`WorkQueue`](../@core/src/work-queue/service/WorkQueue.hpp) in `@core` owns reusable worker threads (`std::jthread`). The thread count includes the caller and defaults to one (zero throws `std::invalid_argument`). Synchronous `runBatch(count, evaluate)` invokes every index in `[0, count)` exactly once on success with dynamic chunk claims (`targetClaimsPerThread = 4`, bounded by `maximumClaim = 16`). Callbacks share read-only inputs and write distinct output slots; callers collect outputs in deterministic index order after return. Nested or concurrent submissions throw `std::logic_error`. On exception, new claims stop, active calls finish, and the lowest failing index's exception propagates cleanly. See [C++ synchronization references](credits.md#sample-execution-and-transfers).

## Standalone reference calculations

Reference Earth–Sun–Moon orbits, split clocks, and calendar dates supply astronomical boundary conditions for insolation, illumination, and sky rendering without prescribing planetary evolution.

### Earth–Sun motion

The reference orbit supplies Sun position in metres, Earth–Sun distance, axial tilt, solar irradiance, and lunar geometry aligned to December solstice at the La2004 epoch (`earthSolarOrbit`, `EvaluateLunarOrbit`, `EvaluateLunarTidalTrajectory`, `TidalSpin`). IMCCE La2004 tables are interpolated with an eight-sample stencil over −40 Myr to +20 Myr (clamping elements continuously outside that range), Kepler's equation gives apparent solar longitude and radius, and Gough's secular luminosity model scales 1 AU irradiance. See [astronomy credits](credits.md#planetary-astronomy-tidal-spin-evolution--insolation).

### Dry silicate at local pressure

For local silicate enthalpy conversions across planetary pressures, specific internal energy $u$ in J/kg relates temperature $T$ in K and liquid mass fraction $f$ by

$$u = c T + L f, \qquad f = \operatorname{clamp}\left((T - T_s)/(T_l - T_s), 0, 1\right),$$

evaluated uniformly from the data-driven [`MaterialEquationOfState`](../@simulation/src/thermodynamics/schema/MaterialEquationOfState.hpp) parameters and Simon–Glatzel solidus/liquidus curves (see [thermodynamics](thermodynamics.md) and [silicate thermodynamics credits](credits.md#silicate-thermodynamics)).

## Microdomains and zero-abbreviation naming

Two structural rules apply across every module without exception:

- **One responsibility per microdomain:** Place every unit of code under `src/<microdomain>/{schema,constant,fn,service}` (and matching domain directories under `@render/shader/`). Keep data in plain structs under `schema/` (one primary struct per header, one owner), physical/geometric constants with explicit units under `constant/`, pure free functions under `fn/`, and classes under `service/` exclusively for real RAII/lifecycle/resource invariants. Never create catch-all `util`/`common`/`helpers` buckets. Examine any handwritten C++ or Slang file above 250 lines and split mixed responsibilities or document cohesion and line count at its top.
- **Zero abbreviations in code:** Always write full, explicit English words — with physical units where applicable — for every C++ type, struct, field, function, parameter, local variable, Slang symbol, and UI identifier (e.g., `temperatureKelvin`, `stepDeltaSeconds`, `minimumCoordinateZ`, `cellIndex`, `velocityMetersPerSecond`, `configuration`, `buffer`, `performanceBadge` — never `temp`, `dt`, `minZ`, `idx`, `pos`, `vel`, `cfg`, `buf`, `perf`).
